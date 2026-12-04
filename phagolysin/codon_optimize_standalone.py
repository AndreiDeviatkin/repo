#!/usr/bin/env python3
"""
Standalone codon optimization candidate generator with adaptive metric selection.

Takes an amino acid sequence, codon usage table, and codon pair usage table.
Generates N synonymous CDS candidates passing hard filters, then ranks them
using the metric best suited to the target domain:

  - Prokaryotes: TISigner accessibility (translation initiation is rate-limiting)
  - Eukaryotes:  MFE / mRNA stability (codon-mediated stability is rate-limiting)

This adaptive selection is empirically grounded in a cross-species benchmark
of published datasets (E. coli, S. cerevisiae, D. rerio) showing that the
rate-limiting step shifts from translation initiation accessibility in
prokaryotes to codon-mediated mRNA stability in eukaryotes.

Feature columns (local_mfe_5prime, CAI, TIS, CPB, MFE_global) are included
in the output for reference.

Fully self-contained — no imports from other project modules.

Usage:
    # Prokaryotic mode (default with --species ecoli)
    python codon_optimize_standalone.py \
        --protein "MKTV..." \
        --codon-usage ecoli_codon_usage.txt \
        --codon-pair-usage ecoli_codon_pair_usage.txt \
        --n-candidates 1000 \
        --utr pET \
        --output codon_candidates_scored.csv \
        --workers 4

    # Eukaryotic mode (auto-selected with --species yeast or human)
    python codon_optimize_standalone.py \
        --protein "MKTV..." \
        --codon-usage yeast_codon_usage.txt \
        --codon-pair-usage yeast_codon_pair_usage.txt \
        --species yeast \
        --n-candidates 1000 \
        --output codon_candidates_scored.csv

Dependencies:
    pip install viennarna dnachisel numpy pandas
    (ViennaRNA provides both the RNAplfold binary and Python bindings)
"""

from __future__ import annotations

import argparse
import contextlib
import math
import multiprocessing as mp
import os
import random
import secrets
import string
import subprocess
import sys
import tempfile
import time
import zlib
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    import RNA  # ViennaRNA
except ImportError:
    raise SystemExit("ERROR: ViennaRNA not installed. pip install viennarna")

try:
    from dnachisel import DnaOptimizationProblem, EnforceTranslation
    from dnachisel.builtin_specifications import MatchTargetCodonUsage
except ImportError:
    raise SystemExit("ERROR: DNA Chisel not installed. pip install dnachisel")


# ===========================================================================
# Constants
# ===========================================================================

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY*")

# Bacterial / plastid code (NCBI table 11)
CODON_TO_AA = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Restriction sites to avoid (v5 default)
RESTRICTION_SITES = [
    "GAATTC", "GGATCC", "AAGCTT", "CTGCAG", "GTCGAC",
    "TCTAGA", "GAGCTC", "CATATG", "ACTAGT", "CGCGATCGCG",
]

# pET UTR (71nt) — can be passed via --utr pET
PET_UTR = (
    "GGGGAATTGTGAGCGGATAACAATTCCCCTCTAGAAATAATTTTGTTTAACTTT"
    "AAGAAGGAGATATACAT"
)

# TISigner accessibility parameters (Ding et al. 2018)
# RNAplfold local partition function for opening energy
RNAPLFOLD_WINDOW = 210
RNAPLFOLD_MAX_UNPAIRED = 50
# Position in combined UTR+CDS to check accessibility (0-indexed in CDS)
TISIGNER_NT_POS = 24
# Subsegment length (column in openen file)
TISIGNER_SUBSEG_LENGTH = 48

# v5 filter defaults (hardcoded)
FILTER_PARAMS = {
    "homopolymer_max": 8,
    "gc_total_min": 0.40,
    "gc_total_max": 0.60,
    "gc_window": 50,
    "gc_step": 10,
    "gc_local_min": 0.20,
    "gc_local_max": 0.80,
    "cai_min": 0.50,
    "cai_max": 1.00,
    "cai_max_attempts": 200,
    "dna_chisel_boost": 0.1,
    "dna_chisel_max_random_iters": 1000,
    "min_synonymous_frequency": 0.10,
    "aug_paired_threshold": 3,
    "five_prime_window": 40,
    "start_codons": ("ATG", "GTG", "TTG"),
    "sd_min_length": 4,
    "sd_window": 15,
}

# local_mfe window parameters
UTR_WINDOW = 30
CDS_WINDOW = 30

# ===========================================================================
# Adaptive metric selection — species → domain → ranking metric
# ===========================================================================

# Species aliases → domain
SPECIES_DOMAIN = {
    # Prokaryotes
    "ecoli": "prokaryote",
    "e_coli": "prokaryote",
    "bacteria": "prokaryote",
    "bsubtilis": "prokaryote",
    "b_subtilis": "prokaryote",
    # Eukaryotes
    "yeast": "eukaryote",
    "s_cerevisiae": "eukaryote",
    "cerevisiae": "eukaryote",
    "human": "eukaryote",
    "h_sapiens": "eukaryote",
    "sapiens": "eukaryote",
    "zebrafish": "eukaryote",
    "d_rerio": "eukaryote",
    "rerio": "eukaryote",
    "mouse": "eukaryote",
    "m_musculus": "eukaryote",
    "drosophila": "eukaryote",
    "dmelanogaster": "eukaryote",
    "insect": "eukaryote",
    "plant": "eukaryote",
    "mammal": "eukaryote",
}

# Domain → default ranking metric
# Prokaryote default = ml_robust5: winner of the pre-registered head-to-head
# against TISigner on 1,740 identical synonymous variants (4 proteins, nested
# leave-one-protein-out): macro Spearman 0.413 vs 0.345, NDCG@10% 0.767 vs 0.656.
# TISigner remains required when the 5'UTR/RBS varies across the panel
# (ml_robust5 is UTR-blind by design).
DOMAIN_RANK_METRIC = {
    "prokaryote": "ml_robust5",  # Ridge on robust5 features (UTR-free, zero-shot)
    "eukaryote": "mfe",           # MFE / mRNA stability (stability-limited)
}

# Ranking metric descriptions
RANK_METRIC_INFO = {
    "tisigner": "TISigner accessibility (-opening energy; higher = more accessible start codon)",
    "mfe": "Global MFE (minimum free energy; more negative = more stable mRNA)",
    "cai": "Codon Adaptation Index (higher = more adapted to host codon usage)",
    "ml_robust5": "ML ranker: Ridge on robust5 features (CpG/kb + GC at codon positions 2,3,5,7); "
                  "nested-LOPO macro Spearman 0.413, UTR-free, prokaryote only",
    "ensemble": "Rank average of TISigner + ml_robust5 (post-hoc; best macro Spearman 0.437 "
                "on dev, 0.505 on clean external Kudla; requires UTR)",
    "auto": "Auto-selected based on species/domain",
}

# ML ranker default artifact (shipped alongside this script)
DEFAULT_ML_MODEL = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "models", "transferable_ranker_v2.joblib"
)

# robust5 feature definitions (from ecoli_codon_ranker/sequence_metrics.py):
#   cpg_per_kb      = 1000 * count(CG dinucleotides) / len(CDS)
#   codon_gc_pos_NN = GC fraction of the codon at 1-based position NN
ROBUST5_FEATURES = ["cpg_per_kb", "codon_gc_pos_02", "codon_gc_pos_03",
                    "codon_gc_pos_05", "codon_gc_pos_07"]

# Shine-Dalgarno motifs for TIS counting
_SD_MOTIFS: Dict[int, List[str]] = {
    4: ["AGGA", "GGAG", "GAGG"],
    5: ["AGGAG", "GGAGG"],
    6: ["AGGAGG"],
}


# ===========================================================================
# Utility functions
# ===========================================================================

def reverse_complement(dna: str) -> str:
    return dna.translate(COMPLEMENT)[::-1]


def gc_content(dna: str) -> float:
    if not dna:
        return 0.0
    return sum(base in "GCgc" for base in dna) / len(dna)


def gc_sliding_check(
    dna: str, window: int, step: int, gc_min: float, gc_max: float,
) -> bool:
    if window <= 0 or step <= 0:
        raise ValueError("GC window and step must be positive.")
    if len(dna) < window:
        gc = gc_content(dna)
        return gc_min <= gc <= gc_max
    starts = list(range(0, len(dna) - window + 1, step))
    last_start = len(dna) - window
    if starts and starts[-1] != last_start:
        starts.append(last_start)
    for start in starts:
        value = gc_content(dna[start:start + window])
        if value < gc_min or value > gc_max:
            return False
    return True


def max_homopolymer_run(dna: str) -> int:
    if not dna:
        return 0
    best = current = 1
    for i in range(1, len(dna)):
        if dna[i].upper() == dna[i - 1].upper():
            current += 1
            best = max(best, current)
        else:
            current = 1
    return best


def has_restriction_site(dna: str, sites: Sequence[str]) -> bool:
    dna_u = dna.upper()
    for site in sites:
        site_u = site.upper()
        if site_u in dna_u:
            return True
        rc = reverse_complement(site_u)
        if rc in dna_u:
            return True
    return False


def first_restriction_site(dna: str, sites: Sequence[str]) -> Optional[str]:
    dna_u = dna.upper()
    for site in sites:
        site_u = site.upper()
        if site_u in dna_u:
            return site_u
        rc = reverse_complement(site_u)
        if rc in dna_u:
            return f"{site_u} (RC: {rc})"
    return None


def normalize_protein(protein: str) -> str:
    protein = "".join(protein.split()).upper()
    if not protein:
        raise ValueError("Protein sequence is empty.")
    invalid = sorted(set(protein) - VALID_AA)
    if invalid:
        raise ValueError(f"Invalid amino-acid symbols: {', '.join(invalid)}")
    if "*" in protein:
        raise ValueError("Protein must not contain stop symbol '*'.")
    if protein[0] != "M":
        raise ValueError("Protein must start with methionine (M).")
    return protein


def translate_dna(dna: str) -> str:
    if len(dna) % 3 != 0:
        raise ValueError("CDS length not divisible by 3.")
    aa = []
    for i in range(0, len(dna), 3):
        codon = dna[i:i + 3].upper()
        symbol = CODON_TO_AA.get(codon)
        if symbol is None:
            raise ValueError(f"Unknown codon: {codon}")
        if symbol == "*":
            raise ValueError(f"Unexpected stop codon at nt {i + 1}: {codon}")
        aa.append(symbol)
    return "".join(aa)


def read_fasta(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    name = None
    seq_parts: List[str] = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq_parts)))
                name = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
    if name is not None:
        records.append((name, "".join(seq_parts)))
    return records


# ===========================================================================
# Codon usage table parsing (CoCoPuts format)
# ===========================================================================

def parse_cocoputs_codon_usage(
    path: str,
) -> Tuple[Dict[str, Dict[str, float]], Dict[str, float]]:
    """Parse CoCoPuts codon usage file.

    Returns (per_aa_freqs, overall_freqs):
      per_aa_freqs: {aa: {codon: freq}} normalised per amino acid (sum=1)
      overall_freqs: {codon: freq} overall genomic codon frequency
    """
    raw_counts: Dict[str, int] = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            i = 0
            while i + 2 < len(parts):
                codon = parts[i].strip().upper()
                if len(codon) != 3:
                    i += 1
                    continue
                raw_str = parts[i + 2].strip().strip("()")
                try:
                    raw_count = int(raw_str)
                except ValueError:
                    i += 3
                    continue
                if codon in CODON_TO_AA:
                    raw_counts[codon] = raw_count
                i += 3

    if not raw_counts:
        raise ValueError(f"No codon counts parsed from {path}")

    total_codons = sum(raw_counts.values())
    overall_freqs = {c: rc / total_codons for c, rc in raw_counts.items()}

    per_aa: Dict[str, Dict[str, float]] = {}
    for codon, aa in CODON_TO_AA.items():
        if aa == "*" or codon not in raw_counts:
            continue
        if aa not in per_aa:
            per_aa[aa] = {}
        per_aa[aa][codon] = raw_counts[codon]

    for aa, codons in per_aa.items():
        total = sum(codons.values())
        if total > 0:
            per_aa[aa] = {c: v / total for c, v in codons.items()}

    return per_aa, overall_freqs


def parse_cocoputs_codon_pairs(path: str) -> Dict[str, int]:
    """Parse CoCoPuts codon pair usage file. Returns {6mer: raw_count}."""
    with open(path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    if len(lines) < 2:
        raise ValueError(f"Codon pair file {path} has fewer than 2 lines.")

    header_fields = lines[0].strip().rstrip("\r").split("\t")
    data_fields = lines[1].strip().rstrip("\r").split("\t")

    pair_names = header_fields[10:]
    pair_counts = data_fields[10:]

    if len(pair_names) != len(pair_counts):
        raise ValueError(
            f"Header/data mismatch in {path}: "
            f"{len(pair_names)} names vs {len(pair_counts)} counts"
        )

    counts: Dict[str, int] = {}
    for name, count_str in zip(pair_names, pair_counts):
        name = name.strip().upper()
        try:
            count = int(count_str)
        except ValueError:
            continue
        if len(name) == 6:
            counts[name] = count

    if not counts:
        raise ValueError(f"No codon pair counts parsed from {path}")
    return counts


def build_cps_table(
    pair_counts: Dict[str, int],
    overall_freqs: Dict[str, float],
    pseudocount: float = 0.0,
) -> Dict[str, float]:
    """Build Codon Pair Score (CPS) lookup table (Coleman et al. 2008)."""
    sense_mers: Dict[str, int] = {}
    for mer, cnt in pair_counts.items():
        if len(mer) != 6:
            continue
        aa1 = CODON_TO_AA.get(mer[:3])
        aa2 = CODON_TO_AA.get(mer[3:])
        if aa1 in (None, "*") or aa2 in (None, "*"):
            continue
        sense_mers[mer] = cnt

    if not sense_mers:
        raise ValueError("No sense-codon pairs found.")

    total_pairs = sum(sense_mers.values())

    sense_codon_freq: Dict[str, float] = {}
    for codon, f in overall_freqs.items():
        if CODON_TO_AA.get(codon) not in (None, "*"):
            sense_codon_freq[codon] = f
    freq_sum = sum(sense_codon_freq.values())
    sense_codon_freq = {c: f / freq_sum for c, f in sense_codon_freq.items()}

    aa_freq: Dict[str, float] = {}
    for codon, f in sense_codon_freq.items():
        aa = CODON_TO_AA[codon]
        aa_freq[aa] = aa_freq.get(aa, 0.0) + f

    aa_pair_count: Dict[Tuple[str, str], int] = {}
    for mer, cnt in sense_mers.items():
        key = (CODON_TO_AA[mer[:3]], CODON_TO_AA[mer[3:]])
        aa_pair_count[key] = aa_pair_count.get(key, 0) + cnt

    cps: Dict[str, float] = {}
    for mer, obs_cp in sense_mers.items():
        c1, c2 = mer[:3], mer[3:]
        aa1, aa2 = CODON_TO_AA[c1], CODON_TO_AA[c2]
        f1 = sense_codon_freq.get(c1, 0.0)
        f2 = sense_codon_freq.get(c2, 0.0)
        exp_cp = total_pairs * f1 * f2
        fa1 = aa_freq.get(aa1, 0.0)
        fa2 = aa_freq.get(aa2, 0.0)
        exp_aap = total_pairs * fa1 * fa2
        obs_aap = aa_pair_count.get((aa1, aa2), 0)
        term_codon = math.log((obs_cp + pseudocount) / (exp_cp + pseudocount))
        term_aa = math.log((obs_aap + pseudocount) / (exp_aap + pseudocount))
        cps[mer] = term_codon - term_aa

    return cps


def build_aa_to_codons(table: Dict[str, Dict[str, float]]) -> Dict[str, List[str]]:
    return {aa: sorted(codons) for aa, codons in table.items()}


# ===========================================================================
# Feature computation
# ===========================================================================

def calculate_cai(dna: str, table: Dict[str, Dict[str, float]]) -> float:
    """Classical CAI: geometric mean of relative adaptiveness.

    Stop codons are skipped (not counted in the denominator), matching
    standard CAI definition. Methionine is included with w=1.0.
    """
    if len(dna) == 0 or len(dna) % 3 != 0:
        return 0.0
    log_sum = 0.0
    n = 0
    for i in range(0, len(dna), 3):
        codon = dna[i:i + 3].upper()
        aa = CODON_TO_AA.get(codon)
        if aa is None:
            return 0.0
        if aa == "*":
            continue  # skip stop codons
        if aa == "M":
            n += 1
            continue
        if aa not in table or codon not in table[aa]:
            return 0.0
        frequencies = table[aa]
        fmax = max(frequencies.values())
        if fmax <= 0:
            return 0.0
        w = frequencies[codon] / fmax
        if w <= 0:
            return 0.0
        log_sum += math.log(w)
        n += 1
    if n == 0:
        return 0.0
    return math.exp(log_sum / n)


def calculate_cpb(dna: str, cps_table: Dict[str, float]) -> float:
    """Codon Pair Bias: arithmetic mean of CPS across adjacent codon pairs."""
    dna_u = dna.upper()
    n_codons = len(dna_u) // 3
    if n_codons < 2:
        return 0.0
    scores: List[float] = []
    for i in range(n_codons - 1):
        c1 = dna_u[i * 3:(i + 1) * 3]
        c2 = dna_u[(i + 1) * 3:(i + 2) * 3]
        mer = c1 + c2
        score = cps_table.get(mer)
        if score is not None:
            scores.append(score)
    if not scores:
        return 0.0
    return sum(scores) / len(scores)


def _find_sd_like(seq: str, min_length: int = 4) -> bool:
    for length in range(min_length, 7):
        for motif in _SD_MOTIFS.get(length, []):
            if motif in seq:
                return True
    return False


def count_sd_aware_internal_starts(
    dna: str,
    start_codons: Sequence[str] = ("ATG", "GTG", "TTG"),
    sd_min_length: int = 4,
    sd_window: int = 15,
) -> int:
    """Count internal start codons with nearby Shine-Dalgarno-like sequence."""
    if len(dna) < 6:
        return 0
    dna_u = dna.upper()
    count = 0
    for codon_seq in start_codons:
        codon_seq = codon_seq.upper()
        start = 3  # skip the actual start codon
        while True:
            idx = dna_u.find(codon_seq, start)
            if idx < 0:
                break
            window_start = max(0, idx - sd_window)
            upstream = dna_u[window_start:idx]
            if _find_sd_like(upstream, sd_min_length):
                count += 1
            start = idx + 1
    return count


# ===========================================================================
# TISigner accessibility (RNAplfold)
# ===========================================================================

def _find_rnaplfold() -> str:
    """Locate the RNAplfold binary."""
    import shutil
    path = shutil.which("RNAplfold")
    if path is None:
        candidates = [
            "/workspace/.conda/envs/persist/bin/RNAplfold",
            os.path.expanduser("~/.conda/envs/persist/bin/RNAplfold"),
        ]
        for c in candidates:
            if os.path.isfile(c) and os.access(c, os.X_OK):
                return c
        raise SystemExit(
            "ERROR: RNAplfold binary not found. "
            "Install ViennaRNA: conda install -c bioconda viennarna"
        )
    return path


def _random_prefix(length: int = 10) -> str:
    """Generate a random alphanumeric string for unique temp file naming."""
    alphabet = string.ascii_uppercase + string.digits
    return "".join(secrets.choice(alphabet) for _ in range(length))


def compute_tisigner_accessibility(
    cds: str,
    utr: str,
    rnaplfold_bin: str,
    tmp_dir: str,
) -> Tuple[Optional[float], Optional[str]]:
    """Compute TISigner accessibility (opening energy) for a single CDS.

    Returns (opening_energy, error_message).
    opening_energy is the raw value from RNAplfold (higher = less accessible).
    The caller should negate it to get the accessibility score
    (tisigner_acc = -opening_energy).
    """
    combined = utr + cds
    if len(utr) > 0:
        target_row = len(utr) + TISIGNER_NT_POS - 1  # 0-indexed
    else:
        target_row = TISIGNER_SUBSEG_LENGTH - 1       # 0-indexed: position 48

    min_cds_len = (TISIGNER_NT_POS + TISIGNER_SUBSEG_LENGTH) if len(utr) > 0 else TISIGNER_SUBSEG_LENGTH
    if len(cds) < min_cds_len:
        return None, f"sequence too short ({len(cds)}nt CDS, need >= {min_cds_len}nt)"

    rand_str = _random_prefix()
    fasta_input = f">{rand_str}\n{combined}\n"

    openen_file = os.path.join(tmp_dir, f"{rand_str}_openen")
    dp_file = os.path.join(tmp_dir, f"{rand_str}_dp.ps")

    try:
        result = subprocess.run(
            [rnaplfold_bin, "-W", str(RNAPLFOLD_WINDOW),
             "-u", str(RNAPLFOLD_MAX_UNPAIRED), "-O"],
            input=fasta_input,
            capture_output=True,
            text=True,
            cwd=tmp_dir,
            timeout=60,
        )
        if result.returncode != 0:
            return None, f"RNAplfold failed: {result.stderr.strip()[:200]}"

        if not os.path.exists(openen_file):
            return None, "RNAplfold did not produce openen output file"

        df = pd.read_csv(
            openen_file,
            sep="\t",
            skiprows=2,
            header=None,
            dtype=str,
        )

        if target_row >= len(df):
            return None, f"target row {target_row} out of range (file has {len(df)} rows)"

        val_str = df.iloc[target_row, TISIGNER_SUBSEG_LENGTH]
        if val_str == "NA" or val_str is None or str(val_str).strip() == "NA":
            return None, "NA at target position"

        opening_energy = float(val_str)
        return opening_energy, None

    except subprocess.TimeoutExpired:
        return None, "RNAplfold timed out (60s)"
    except Exception as e:
        return None, f"error: {str(e)[:200]}"
    finally:
        for f in (openen_file, dp_file):
            try:
                if os.path.exists(f):
                    os.remove(f)
            except OSError:
                pass


# Worker state for parallel TISigner computation
_tis_tmp_base = None
_tis_rnaplfold_bin = None
_tis_utr = None

def _tis_worker_init(tmp_base, rnaplfold_bin, utr):
    global _tis_tmp_base, _tis_rnaplfold_bin, _tis_utr
    _tis_tmp_base = tmp_base
    _tis_rnaplfold_bin = rnaplfold_bin
    _tis_utr = utr

def _tis_worker_compute(args):
    """Worker: compute TISigner accessibility for one candidate."""
    idx, cds = args
    oe, err = compute_tisigner_accessibility(
        cds, _tis_utr, _tis_rnaplfold_bin, _tis_tmp_base,
    )
    return {"idx": idx, "opening_energy": oe, "tisigner_error": err}


# ===========================================================================
# Candidate generation
# ===========================================================================

def back_translate_equal(
    protein: str,
    table: Dict[str, Dict[str, float]],
    seed: int,
) -> str:
    """Equal-probability synonymous codon selection."""
    rng = random.Random(seed)
    aa_to_codons = build_aa_to_codons(table)
    codons: List[str] = []
    for pos, aa in enumerate(protein):
        if pos == 0 and aa == "M":
            codons.append("ATG")
            continue
        if aa not in aa_to_codons:
            raise ValueError(f"No codons for amino acid {aa}")
        codons.append(rng.choice(aa_to_codons[aa]))
    return "".join(codons)


def optimize_with_dna_chisel(
    dna: str,
    codon_table: Dict[str, Dict[str, float]],
    boost: float,
    max_random_iters: int,
) -> str:
    """Moderate codon-usage optimization with MatchTargetCodonUsage."""
    constraints = [EnforceTranslation()]
    objectives = [
        MatchTargetCodonUsage(codon_usage_table=codon_table, boost=boost)
    ]
    problem = DnaOptimizationProblem(
        sequence=dna, constraints=constraints, objectives=objectives,
    )
    problem.max_random_iters = max_random_iters
    problem.resolve_constraints()
    problem.optimize()
    return problem.sequence


def weighted_choice(
    items: Sequence[str], weights: Sequence[float], rng: random.Random,
) -> str:
    total = sum(max(0.0, float(w)) for w in weights)
    if total <= 0:
        return rng.choice(list(items))
    return rng.choices(list(items), weights=list(weights), k=1)[0]


def _violating_codon_indices(
    dna: str,
    restriction_sites: Sequence[str],
    homopolymer_max: Optional[int],
    gc_window: Optional[int],
    gc_step: Optional[int],
    gc_local_min: Optional[float],
    gc_local_max: Optional[float],
) -> List[int]:
    """Return codon indices overlapping any filter violation."""
    dna_u = dna.upper()
    n = len(dna_u)
    bad_positions: set = set()

    for site in restriction_sites:
        site_u = site.upper()
        for pat in (site_u, reverse_complement(site_u)):
            if not pat:
                continue
            start = 0
            while True:
                idx = dna_u.find(pat, start)
                if idx < 0:
                    break
                for p in range(idx, min(idx + len(pat), n)):
                    bad_positions.add(p)
                start = idx + 1

    if homopolymer_max is not None and n > 0:
        run_start = 0
        for i in range(1, n + 1):
            if i < n and dna_u[i] == dna_u[i - 1]:
                continue
            run_len = i - run_start
            if run_len >= homopolymer_max:
                for p in range(run_start, i):
                    bad_positions.add(p)
            run_start = i

    if gc_window is not None and gc_window > 0 and n >= gc_window:
        step = gc_step or 1
        starts = list(range(0, n - gc_window + 1, step))
        last_start = n - gc_window
        if starts and starts[-1] != last_start:
            starts.append(last_start)
        lo = gc_local_min if gc_local_min is not None else 0.0
        hi = gc_local_max if gc_local_max is not None else 1.0
        for s in starts:
            gc = gc_content(dna_u[s:s + gc_window])
            if gc < lo or gc > hi:
                for p in range(s, s + gc_window):
                    bad_positions.add(p)

    return sorted({p // 3 for p in bad_positions if 0 <= p < n})


def adjust_cai(
    dna: str,
    table: Dict[str, Dict[str, float]],
    seed: int,
    cai_min: float,
    cai_max: float,
    max_attempts: int,
    min_synonymous_frequency: float,
    restriction_sites: Sequence[str] = (),
    homopolymer_max: Optional[int] = None,
    gc_total_min: Optional[float] = None,
    gc_total_max: Optional[float] = None,
    gc_window: Optional[int] = None,
    gc_step: Optional[int] = None,
    gc_local_min: Optional[float] = None,
    gc_local_max: Optional[float] = None,
) -> Optional[str]:
    """Move CAI into [cai_min, cai_max] by synonymous swaps, ensuring
    all downstream filters pass."""
    rng = random.Random(seed)
    seq = list(dna)

    def current_cai() -> float:
        return calculate_cai("".join(seq), table)

    def count_violations(seq_str: str) -> int:
        v = 0
        if restriction_sites:
            dna_u = seq_str.upper()
            for site in restriction_sites:
                site_u = site.upper()
                for pat in (site_u, reverse_complement(site_u)):
                    if pat and pat in dna_u:
                        v += 1
                        break
        if homopolymer_max is not None:
            hpr = max_homopolymer_run(seq_str)
            if hpr >= homopolymer_max:
                v += hpr - homopolymer_max + 1
        if gc_total_min is not None or gc_total_max is not None:
            gc = gc_content(seq_str)
            lo = gc_total_min if gc_total_min is not None else 0.0
            hi = gc_total_max if gc_total_max is not None else 1.0
            if not (lo <= gc <= hi):
                v += 1
        if gc_window is not None and gc_window > 0:
            n = len(seq_str)
            step = gc_step or 1
            lo = gc_local_min if gc_local_min is not None else 0.0
            hi = gc_local_max if gc_local_max is not None else 1.0
            if n >= gc_window:
                starts = list(range(0, n - gc_window + 1, step))
                last_start = n - gc_window
                if starts and starts[-1] != last_start:
                    starts.append(last_start)
                for s in starts:
                    gc = gc_content(seq_str[s:s + gc_window])
                    if gc < lo or gc > hi:
                        v += 1
            elif n > 0:
                gc = gc_content(seq_str)
                if not (lo <= gc <= hi):
                    v += 1
        return v

    def codon_at(idx: int) -> str:
        s = idx * 3
        return "".join(seq[s:s + 3]).upper()

    def revert_swap(idx: int, old_codon: str) -> None:
        s = idx * 3
        seq[s:s + 3] = list(old_codon)

    def swaps_for_codon(
        codon: str, aa: str, freqs: Dict[str, float],
        direction: Optional[str],
    ) -> List[Tuple[str, float]]:
        f_now = freqs.get(codon, 0.0)
        out: List[Tuple[str, float]] = []
        for c, f in freqs.items():
            if c == codon or f < min_synonymous_frequency:
                continue
            if direction == "up" and not (f > f_now):
                continue
            if direction == "down" and not (0.0 < f < f_now):
                continue
            out.append((c, f))
        return out

    SWAP_SAMPLES = 20

    for _ in range(max_attempts):
        cai = current_cai()
        seq_str = "".join(seq)
        cai_ok = cai_min <= cai <= cai_max
        cur_violations = count_violations(seq_str)

        if cai_ok and cur_violations == 0:
            return seq_str

        if not cai_ok:
            direction = "up" if cai < cai_min else "down"
        else:
            direction = None

        if not cai_ok:
            target_indices = list(range(len(seq) // 3))
        else:
            target_indices = _violating_codon_indices(
                seq_str, restriction_sites, homopolymer_max,
                gc_window, gc_step, gc_local_min, gc_local_max,
            )
            if not target_indices:
                target_indices = list(range(len(seq) // 3))

        eligible: List[Tuple[int, str, List[str], List[float]]] = []
        for codon_index in target_indices:
            codon = codon_at(codon_index)
            aa = CODON_TO_AA.get(codon)
            if aa is None or aa == "*" or aa == "M":
                continue
            if aa not in table or codon not in table[aa]:
                continue
            swaps = swaps_for_codon(codon, aa, table[aa], direction)
            if swaps:
                codons_list = [c for c, _ in swaps]
                weights = [w for _, w in swaps]
                eligible.append((codon_index, codon, codons_list, weights))

        if not eligible:
            return None

        best_swap: Optional[Tuple[int, str, str]] = None
        best_violations = cur_violations
        for _ in range(min(SWAP_SAMPLES, len(eligible))):
            idx, old_codon, options, weights = rng.choice(eligible)
            new_codon = weighted_choice(options, weights, rng)
            start = idx * 3
            seq[start:start + 3] = list(new_codon)
            candidate_dna = "".join(seq)

            if translate_dna(candidate_dna) != translate_dna(dna):
                revert_swap(idx, old_codon)
                continue
            if direction is None:
                if not (cai_min <= calculate_cai(candidate_dna, table) <= cai_max):
                    revert_swap(idx, old_codon)
                    continue
            new_violations = count_violations(candidate_dna)
            if new_violations <= best_violations:
                best_violations = new_violations
                best_swap = (idx, old_codon, new_codon)
            revert_swap(idx, old_codon)

        if best_swap is not None:
            idx, old_codon, new_codon = best_swap
            seq[idx * 3:idx * 3 + 3] = list(new_codon)
            if best_violations == 0 and cai_min <= current_cai() <= cai_max:
                return "".join(seq)

    final = "".join(seq)
    final_cai = calculate_cai(final, table)
    if cai_min <= final_cai <= cai_max and count_violations(final) == 0:
        return final
    return None


def optimize_candidate_worker(payload: Tuple) -> Optional[dict]:
    """Worker for parallel candidate generation (spawn-safe)."""
    (
        candidate_id, seed, protein, codon_table,
        cai_min, cai_max, cai_max_attempts,
        dna_chisel_boost, dna_chisel_max_random_iters,
        min_synonymous_frequency, filter_params,
    ) = payload

    try:
        # Deterministic per-candidate RNG state. DNA Chisel 3.x draws from
        # the GLOBAL numpy RNG (MutationSpace/MatchTargetCodonUsage), and
        # spawn workers start from OS entropy — without explicit seeding the
        # same --seed produces different candidates across runs.
        np.random.seed(seed % (2 ** 32))
        random.seed(seed)
        initial = back_translate_equal(protein, codon_table, seed)
        optimized = optimize_with_dna_chisel(
            initial, codon_table,
            boost=dna_chisel_boost,
            max_random_iters=dna_chisel_max_random_iters,
        )
        adjusted = adjust_cai(
            optimized, codon_table, seed=seed,
            cai_min=cai_min, cai_max=cai_max,
            max_attempts=cai_max_attempts,
            min_synonymous_frequency=min_synonymous_frequency,
            restriction_sites=filter_params.get("restriction_sites", ()),
            homopolymer_max=filter_params.get("homopolymer_max"),
            gc_total_min=filter_params.get("gc_total_min"),
            gc_total_max=filter_params.get("gc_total_max"),
            gc_window=filter_params.get("gc_window"),
            gc_step=filter_params.get("gc_step"),
            gc_local_min=filter_params.get("gc_local_min"),
            gc_local_max=filter_params.get("gc_local_max"),
        )
        if adjusted is None:
            return None
        if translate_dna(adjusted) != protein:
            return None
        cai = calculate_cai(adjusted, codon_table)
        return {
            "candidate_id": candidate_id,
            "seed": seed,
            "dna": adjusted,
            "CAI": cai,
        }
    except Exception as exc:
        return {
            "candidate_id": candidate_id,
            "seed": seed,
            "dna": None,
            "CAI": None,
            "error": repr(exc),
        }


def make_payloads(
    protein: str,
    codon_table: Dict[str, Dict[str, float]],
    n_candidates: int,
    base_seed: int,
    restriction_sites: Sequence[str],
) -> List[Tuple]:
    filter_params = {
        "restriction_sites": list(restriction_sites),
        "homopolymer_max": FILTER_PARAMS["homopolymer_max"],
        "gc_total_min": FILTER_PARAMS["gc_total_min"],
        "gc_total_max": FILTER_PARAMS["gc_total_max"],
        "gc_window": FILTER_PARAMS["gc_window"],
        "gc_step": FILTER_PARAMS["gc_step"],
        "gc_local_min": FILTER_PARAMS["gc_local_min"],
        "gc_local_max": FILTER_PARAMS["gc_local_max"],
    }
    payloads = []
    for i in range(n_candidates):
        seed = base_seed + i
        payloads.append((
            i + 1, seed, protein, codon_table,
            FILTER_PARAMS["cai_min"], FILTER_PARAMS["cai_max"],
            FILTER_PARAMS["cai_max_attempts"],
            FILTER_PARAMS["dna_chisel_boost"],
            FILTER_PARAMS["dna_chisel_max_random_iters"],
            FILTER_PARAMS["min_synonymous_frequency"],
            filter_params,
        ))
    return payloads


def run_generation(
    protein: str,
    codon_table: Dict[str, Dict[str, float]],
    n_candidates: int,
    base_seed: int,
    restriction_sites: Sequence[str],
    workers: int,
) -> Tuple[List[dict], List[dict]]:
    payloads = make_payloads(
        protein, codon_table, n_candidates, base_seed, restriction_sites,
    )
    if workers <= 1:
        results = [optimize_candidate_worker(p) for p in payloads]
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=workers) as pool:
            results = pool.map(optimize_candidate_worker, payloads)

    successes: List[dict] = []
    failures: List[dict] = []
    for result in results:
        if result and result.get("dna"):
            successes.append(result)
        else:
            failures.append(result or {"error": "unknown failure"})
    return successes, failures


# ===========================================================================
# ViennaRNA
# ===========================================================================

def compute_mfe_structure(dna: str) -> Tuple[str, float]:
    """Compute MFE structure of full CDS. Returns (structure, mfe)."""
    rna = dna.upper().replace("T", "U")
    fc = RNA.fold_compound(rna)
    structure, mfe = fc.mfe()
    return structure, float(mfe)


def count_aug_paired(structure: str) -> int:
    """Count paired nucleotides in first 3 positions (start codon)."""
    return sum(ch in "()" for ch in structure[:3])


def compute_local_mfe_5prime(cds: str, utr: Optional[str] = None) -> float:
    """Compute local MFE around start codon.

    If UTR provided: MFE on utr[-30:] + cds[:30] (60 nt, spans UTR-CDS junction).
    If no UTR: MFE on cds[:60] (60 nt from CDS start only).
    """
    if utr:
        window = utr[-UTR_WINDOW:] + cds[:CDS_WINDOW]
    else:
        window = cds[:UTR_WINDOW + CDS_WINDOW]
    _, mfe = RNA.fold(window)
    return float(mfe)


def mfe_worker(payload: Tuple) -> dict:
    """Worker for parallel MFE computation (spawn-safe)."""
    candidate_id, dna = payload
    structure, mfe = compute_mfe_structure(dna)
    return {
        "candidate_id": candidate_id,
        "structure": structure,
        "MFE_global": round(mfe, 4),
    }


# ===========================================================================
# ML ranker (robust5) — zero-shot Ridge on 5 UTR-free features
# ===========================================================================

def compute_robust5(cds: str) -> Dict[str, float]:
    """Compute the 5 robust5 features for a CDS.

    Definitions from ecoli_codon_ranker/sequence_metrics.py:
      cpg_per_kb      = 1000 * count(CG dinucleotides) / len(CDS)
      codon_gc_pos_NN = GC fraction of codon at 1-based position NN
    """
    cds = cds.upper()
    codons = [cds[i:i + 3] for i in range(0, len(cds) - 2, 3)]
    n_cg = sum(1 for i in range(len(cds) - 1) if cds[i:i + 2] == "CG")

    def _gc_frac(codon: str) -> float:
        return sum(c in "GC" for c in codon) / 3.0

    return {
        "cpg_per_kb": 1000.0 * n_cg / len(cds) if cds else np.nan,
        "codon_gc_pos_02": _gc_frac(codons[1]) if len(codons) >= 2 else np.nan,
        "codon_gc_pos_03": _gc_frac(codons[2]) if len(codons) >= 3 else np.nan,
        "codon_gc_pos_05": _gc_frac(codons[4]) if len(codons) >= 5 else np.nan,
        "codon_gc_pos_07": _gc_frac(codons[6]) if len(codons) >= 7 else np.nan,
    }


def load_ml_ranker(path: str):
    """Load the ML ranker artifact (joblib with keys: model, features, ...)."""
    try:
        import joblib
    except ImportError:
        raise SystemExit("ERROR: joblib not installed. pip install joblib")
    if not os.path.exists(path):
        raise SystemExit(
            f"ERROR: ML model not found at {path}. "
            f"Ship transferable_ranker_v2.joblib alongside this script under models/ "
            f"or pass --ml-model PATH."
        )
    artifact = joblib.load(path)
    if "model" not in artifact or "features" not in artifact:
        raise SystemExit("ERROR: ML model artifact missing 'model'/'features' keys.")
    return artifact


def ml_ranker_scores(df: pd.DataFrame, artifact) -> np.ndarray:
    """Score a per-protein candidate batch with the ML ranker.

    Replicates score_transferable_ranker.py: features are mean-centered by the
    CURRENT batch (per-protein candidate set), then the fitted pipeline
    (StandardScaler + Ridge) predicts. Scores are therefore relative within a
    batch — exactly what ranking needs. Validated: reproduces the published
    Kudla Spearman 0.445 / 0.352 to 3 decimal places.
    """
    feats = artifact["features"]
    x = df[feats].apply(pd.to_numeric, errors="coerce")
    xb = x - x.mean()
    return artifact["model"].predict(xb)


# ===========================================================================
# Pipeline
# ===========================================================================

def run_pipeline(
    protein: str,
    codon_table: Dict[str, Dict[str, float]],
    cps_table: Dict[str, float],
    n_candidates: int,
    utr: Optional[str],
    workers: int,
    seed: int,
    domain: str = "prokaryote",
    rank_by: str = "auto",
    ml_model_path: Optional[str] = None,
) -> Tuple[pd.DataFrame, List[dict]]:
    """Full pipeline: generate -> filter -> MFE -> (AUG filter) -> score.

    For prokaryotes: includes AUG pairing filter; ranking by ml_robust5
    (default), tisigner, or ensemble (rank average of both).
    For eukaryotes: skips AUG pairing filter and TISigner; ranks by MFE or CAI.

    Returns (results_df, filter_stats).
    """
    filter_stats: List[dict] = []

    def record_stage(name: str, n_input: int, n_removed: int, n_remaining: int):
        filter_stats.append({
            "stage": name,
            "N_input": n_input,
            "N_removed": n_removed,
            "N_remaining": n_remaining,
        })
        print(f"  {name}: {n_input} -> {n_remaining} "
              f"(removed {n_removed})")

    # --- Stage 2: Generate candidates ---
    print(f"\nGenerating {n_candidates} candidates "
          f"({workers} workers)...")
    candidates, failures = run_generation(
        protein, codon_table, n_candidates, seed,
        RESTRICTION_SITES, workers,
    )
    record_stage(
        "generation",
        n_candidates, len(failures), len(candidates),
    )

    if not candidates:
        print("ERROR: No candidates generated.")
        return pd.DataFrame(), filter_stats

    # --- Stage 3: Hard filters ---
    # 3a. Duplicates
    n_input = len(candidates)
    seen = set()
    unique: List[dict] = []
    for c in candidates:
        if c["dna"] in seen:
            continue
        seen.add(c["dna"])
        unique.append(c)
    candidates = unique
    record_stage("duplicates", n_input, n_input - len(candidates), len(candidates))

    # 3b. Restriction sites
    n_input = len(candidates)
    filtered = []
    for c in candidates:
        site = first_restriction_site(c["dna"], RESTRICTION_SITES)
        if site is not None:
            c["filter_reason"] = f"restriction_site:{site}"
            continue
        filtered.append(c)
    candidates = filtered
    record_stage("restriction_sites", n_input, n_input - len(candidates), len(candidates))

    # 3c. Homopolymers
    n_input = len(candidates)
    filtered = []
    for c in candidates:
        hpr = max_homopolymer_run(c["dna"])
        c["homopolymer_max_run"] = hpr
        if hpr < FILTER_PARAMS["homopolymer_max"]:
            filtered.append(c)
        else:
            c["filter_reason"] = f"homopolymer:{hpr}"
    candidates = filtered
    record_stage("homopolymers", n_input, n_input - len(candidates), len(candidates))

    # 3d. Total GC
    n_input = len(candidates)
    filtered = []
    for c in candidates:
        gc = gc_content(c["dna"])
        c["GC_total"] = gc
        if FILTER_PARAMS["gc_total_min"] <= gc <= FILTER_PARAMS["gc_total_max"]:
            filtered.append(c)
        else:
            c["filter_reason"] = f"GC_total:{gc:.4f}"
    candidates = filtered
    record_stage("GC_total", n_input, n_input - len(candidates), len(candidates))

    # 3e. Local GC
    n_input = len(candidates)
    filtered = []
    for c in candidates:
        ok = gc_sliding_check(
            c["dna"],
            FILTER_PARAMS["gc_window"],
            FILTER_PARAMS["gc_step"],
            FILTER_PARAMS["gc_local_min"],
            FILTER_PARAMS["gc_local_max"],
        )
        if ok:
            filtered.append(c)
        else:
            c["filter_reason"] = "GC_local"
    candidates = filtered
    record_stage("GC_local", n_input, n_input - len(candidates), len(candidates))

    # 3f. CAI range (recheck)
    n_input = len(candidates)
    filtered = []
    for c in candidates:
        cai = calculate_cai(c["dna"], codon_table)
        c["CAI"] = cai
        if FILTER_PARAMS["cai_min"] <= cai <= FILTER_PARAMS["cai_max"]:
            filtered.append(c)
        else:
            c["filter_reason"] = f"CAI:{cai:.4f}"
    candidates = filtered
    record_stage("CAI_range", n_input, n_input - len(candidates), len(candidates))

    if not candidates:
        print("ERROR: No candidates survived hard filters.")
        return pd.DataFrame(), filter_stats

    # --- Stage 4: ViennaRNA MFE structure ---
    print(f"\nComputing MFE structures for {len(candidates)} candidates...")
    mfe_payloads = [(c["candidate_id"], c["dna"]) for c in candidates]
    if workers <= 1:
        mfe_results = [mfe_worker(p) for p in mfe_payloads]
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=workers) as pool:
            mfe_results = pool.map(mfe_worker, mfe_payloads)

    mfe_by_id = {r["candidate_id"]: r for r in mfe_results}
    for c in candidates:
        r = mfe_by_id.get(c["candidate_id"])
        if r:
            c["structure"] = r["structure"]
            c["MFE_global"] = r["MFE_global"]

    # --- Stage 5: AUG pairing filter (prokaryotes only) ---
    if domain == "prokaryote":
        n_input = len(candidates)
        filtered = []
        for c in candidates:
            paired = count_aug_paired(c["structure"])
            c["AUG_paired"] = paired
            if paired < FILTER_PARAMS["aug_paired_threshold"]:
                filtered.append(c)
            else:
                c["filter_reason"] = f"AUG_paired:{paired}"
        candidates = filtered
        record_stage("AUG_pairing", n_input, n_input - len(candidates), len(candidates))

        if not candidates:
            print("ERROR: No candidates survived AUG pairing filter.")
            return pd.DataFrame(), filter_stats
    else:
        # Eukaryotes: AUG pairing is not a relevant filter (no SD sequence)
        for c in candidates:
            c["AUG_paired"] = count_aug_paired(c["structure"])
        record_stage("AUG_pairing_skipped", len(candidates), 0, len(candidates))

    # --- Stage 6: Compute v6.1 features (informational) + TISigner accessibility (ranking) ---
    print(f"\nComputing v6.1 features for {len(candidates)} candidates...")
    rows = []
    for c in candidates:
        cds = c["dna"]
        local_mfe = compute_local_mfe_5prime(cds, utr=utr)
        cai = calculate_cai(cds, codon_table)
        tis = count_sd_aware_internal_starts(
            cds,
            start_codons=FILTER_PARAMS["start_codons"],
            sd_min_length=FILTER_PARAMS["sd_min_length"],
            sd_window=FILTER_PARAMS["sd_window"],
        )
        cpb = calculate_cpb(cds, cps_table)
        rows.append({
            "candidate_id": c["candidate_id"],
            "cds_sequence": cds,
            "protein_sequence": translate_dna(cds),
            "local_mfe_5prime": local_mfe,
            "CAI": cai,
            "TIS": tis,
            "CPB": cpb,
            "GC_total": c.get("GC_total", gc_content(cds)),
            "homopolymer_max_run": c.get("homopolymer_max_run", max_homopolymer_run(cds)),
            "AUG_paired": c.get("AUG_paired", 0),
            "MFE_global": c.get("MFE_global", 0.0),
        })

    df = pd.DataFrame(rows)

    # --- Resolve ranking metric ---
    if rank_by == "auto":
        rank_by = DOMAIN_RANK_METRIC.get(domain, "ml_robust5")
    if rank_by in ("ml_robust5", "ensemble") and domain != "prokaryote":
        print(f"WARNING: rank_by={rank_by} was trained/validated on E. coli only. "
              f"Falling back to '{DOMAIN_RANK_METRIC['eukaryote']}' for eukaryote domain.")
        rank_by = DOMAIN_RANK_METRIC["eukaryote"]
    if rank_by == "ensemble" and not utr:
        print("WARNING: ensemble requires TISigner, which needs a 5'UTR for full accuracy. "
              "Without --utr, TISigner uses CDS-only folding (weak). Consider --rank-by ml_robust5.")
    print(f"\nRanking metric: {rank_by} ({RANK_METRIC_INFO[rank_by]})")
    print(f"  Domain: {domain}")

    # --- Stage 6b: compute ranking components as needed ---
    need_tisigner = rank_by in ("tisigner", "ensemble")
    need_ml = rank_by in ("ml_robust5", "ensemble")

    if need_tisigner:
        print(f"\nComputing TISigner accessibility for {len(candidates)} candidates...")
        rnaplfold_bin = _find_rnaplfold()
        utr_seq = utr if utr else ""
        print(f"  RNAplfold: {rnaplfold_bin}")
        print(f"  UTR: {len(utr_seq)} nt" + (" (CDS-only mode)" if not utr_seq else ""))

        tis_payloads = [(i, row["cds_sequence"]) for i, row in df.iterrows()]

        tmp_base = tempfile.mkdtemp(prefix="tisigner_")
        print(f"  Temp dir: {tmp_base}")

        tis_errors = []
        if workers <= 1:
            tis_results = []
            for p in tis_payloads:
                oe, err = compute_tisigner_accessibility(
                    p[1], utr_seq, rnaplfold_bin, tmp_base,
                )
                tis_results.append({"idx": p[0], "opening_energy": oe, "tisigner_error": err})
        else:
            ctx = mp.get_context("spawn")
            with ctx.Pool(
                processes=workers,
                initializer=_tis_worker_init,
                initargs=(tmp_base, rnaplfold_bin, utr_seq),
            ) as pool:
                tis_results = pool.map(_tis_worker_compute, tis_payloads)

        # Clean up temp dir
        try:
            import shutil as _shutil
            _shutil.rmtree(tmp_base)
        except OSError:
            pass

        # Merge TISigner results into df
        opening_energies = [None] * len(df)
        tis_errors_list = [None] * len(df)
        for r in tis_results:
            opening_energies[r["idx"]] = r["opening_energy"]
            tis_errors_list[r["idx"]] = r.get("tisigner_error")

        df["opening_energy"] = opening_energies
        df["tisigner_error"] = tis_errors_list

        n_tis_ok = df["opening_energy"].notna().sum()
        n_tis_err = df["opening_energy"].isna().sum()
        print(f"  TISigner: {n_tis_ok} succeeded, {n_tis_err} failed")
        if n_tis_err > 0 and n_tis_err < len(df):
            errs = df.loc[df["opening_energy"].isna(), "tisigner_error"].value_counts()
            for err_msg, cnt in errs.items():
                print(f"    error ({cnt}x): {err_msg}")

        # tisigner_acc = -opening energy (higher = more accessible)
        df["tisigner_acc"] = -df["opening_energy"].astype(float)

        # Drop candidates where TISigner failed
        if n_tis_err > 0:
            print(f"  Dropping {n_tis_err} candidates with TISigner errors")
            df = df[df["opening_energy"].notna()].reset_index(drop=True)

        if df.empty:
            print("ERROR: All candidates failed TISigner computation.")
            return pd.DataFrame(), filter_stats

    # --- Stage 6c: ML robust5 scoring (prokaryote ranking) ---
    if need_ml:
        ml_path = ml_model_path or DEFAULT_ML_MODEL
        print(f"\nComputing ML robust5 scores for {len(df)} candidates...")
        print(f"  Model: {ml_path}")
        artifact = load_ml_ranker(ml_path)
        print(f"  Features: {artifact['features']} (alpha={artifact.get('alpha')})")
        r5 = pd.DataFrame([compute_robust5(s) for s in df["cds_sequence"]],
                          index=df.index)
        for f in ROBUST5_FEATURES:
            df[f] = r5[f]
        df["ml_score"] = ml_ranker_scores(df, artifact)
        print(f"  ML scores: mean={df['ml_score'].mean():.4f}, "
              f"std={df['ml_score'].std():.4f}")

    # --- Final ranking ---
    if rank_by == "tisigner":
        df = df.sort_values("tisigner_acc", ascending=False).reset_index(drop=True)

    elif rank_by == "ml_robust5":
        df["tisigner_acc"] = df.get("tisigner_acc", np.nan)
        df = df.sort_values("ml_score", ascending=False).reset_index(drop=True)

    elif rank_by == "ensemble":
        # Rank average of TISigner accessibility and ML score (post-hoc option;
        # best macro Spearman in head-to-head: 0.437 dev / 0.505 clean external)
        r_tis = df["tisigner_acc"].rank(pct=True)
        r_ml = df["ml_score"].rank(pct=True)
        df["ensemble_score"] = (r_tis + r_ml) / 2
        df = df.sort_values("ensemble_score", ascending=False).reset_index(drop=True)

    elif rank_by == "mfe":
        # Eukaryotic mode: rank by global MFE (more negative = more stable mRNA)
        print(f"\nRanking by global MFE (mRNA stability) for {len(candidates)} candidates...")
        # MFE_global already computed in Stage 4
        n_mfe_ok = df["MFE_global"].notna().sum()
        print(f"  MFE computed: {n_mfe_ok}/{len(df)}")
        df["tisigner_acc"] = np.nan  # not computed in eukaryotic mode
        df["opening_energy"] = np.nan
        df["tisigner_error"] = "not_computed_eukaryote"

        # Rank by MFE ascending (most negative = most stable = first)
        df = df.sort_values("MFE_global", ascending=True).reset_index(drop=True)

    elif rank_by == "cai":
        # Rank by CAI descending (highest adaptation first)
        print(f"\nRanking by CAI for {len(candidates)} candidates...")
        df["tisigner_acc"] = np.nan
        df["opening_energy"] = np.nan
        df["tisigner_error"] = "not_computed_cai_mode"

        df = df.sort_values("CAI", ascending=False).reset_index(drop=True)

    else:
        print(f"ERROR: Unknown ranking metric '{rank_by}'.")
        return pd.DataFrame(), filter_stats

    df.insert(0, "rank", range(1, len(df) + 1))
    df["rank_metric"] = rank_by
    df["domain"] = domain

    return df, filter_stats


# ===========================================================================
# CLI
# ===========================================================================

def main():
    global RESTRICTION_SITES, UTR_WINDOW, CDS_WINDOW

    parser = argparse.ArgumentParser(
        description="Standalone codon optimization: generate candidates, "
                    "filter (v5), rank by the best validated metric for the "
                    "domain (prokaryote default: ML robust5; eukaryote: MFE). "
                    "v6.1 features kept as informational columns.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
Examples:
  # Minimal run (no UTR, all defaults)
  python codon_optimize_standalone.py \\
      --protein "MKTVTGLSLVLLVAAVQAQETT" \\
      --codon-usage ecoli_codon_usage.txt \\
      --codon-pair-usage ecoli_codon_pair_usage.txt

  # Full run with pET UTR shortcut
  python codon_optimize_standalone.py \\
      --protein "MKTVTGLSLVLLVAAVQAQETT" \\
      --codon-usage ecoli_codon_usage.txt \\
      --codon-pair-usage ecoli_codon_pair_usage.txt \\
      --n-candidates 2000 --workers 8 \\
      --utr pET \\
      --output candidates.csv

  # Full run with custom UTR
  python codon_optimize_standalone.py \\
      --protein "MKTVTGLSLVLLVAAVQAQETT" \\
      --codon-usage ecoli_codon_usage.txt \\
      --codon-pair-usage ecoli_codon_pair_usage.txt \\
      --utr "GGGGAATTGTGAGCGGATAACAATTCCCCTCTAGAAATAATTTTGTTTAACTTTAAGAAGGAGATATACAT" \\
      --output candidates.csv

  # Panel mode: multi-FASTA, top-5 per protein + full lists
  python codon_optimize_standalone.py \\
      --protein-file panel.fasta \\
      --codon-usage ecoli_codon_usage.txt \\
      --codon-pair-usage ecoli_codon_pair_usage.txt \\
      --utr pET --output panel_top5.csv --panel-full
""",
    )

    # ── General options ──
    gen = parser.add_argument_group("General options")
    gen.add_argument("--protein", type=str,
                     help="Amino acid sequence (single-letter, starts with M)")
    gen.add_argument("--protein-file", type=str,
                     help="FASTA file with protein sequence")
    gen.add_argument("--codon-usage", type=str, required=True,
                     help="CoCoPuts codon usage table file")
    gen.add_argument("--codon-pair-usage", type=str, required=True,
                     help="CoCoPuts codon pair usage table file")
    gen.add_argument("--species", type=str, default=None,
                     help="Species name for adaptive metric selection "
                          "(e.g. ecoli, yeast, human, zebrafish). "
                          "Auto-detects domain and selects best ranking metric. "
                          "Overrides --domain if both given.")
    gen.add_argument("--domain", type=str, default="prokaryote",
                     choices=["prokaryote", "eukaryote"],
                     help="Domain of life (default: prokaryote). "
                          "Prokaryote: ranks by TISigner accessibility. "
                          "Eukaryote: ranks by MFE (mRNA stability). "
                          "Use --species for auto-detection.")
    gen.add_argument("--rank-by", type=str, default="auto",
                     choices=["auto", "tisigner", "mfe", "cai", "ml_robust5", "ensemble"],
                     help="Ranking metric (default: auto, selects based on domain). "
                          "ml_robust5: ML Ridge on robust5 features (prokaryote default; "
                          "winner of the head-to-head: macro Spearman 0.413 vs TISigner 0.345). "
                          "tisigner: TISigner accessibility (prokaryotes; required when UTR varies). "
                          "ensemble: rank average of TISigner + ml_robust5 (post-hoc; best overall). "
                          "mfe: global MFE / mRNA stability (eukaryotes). "
                          "cai: Codon Adaptation Index.")
    gen.add_argument("--ml-model", type=str, default=None,
                     help="Path to ML ranker artifact (transferable_ranker_v2.joblib). "
                          "Default: models/transferable_ranker_v2.joblib next to this script.")
    gen.add_argument("--n-candidates", type=int, default=1000,
                     help="Number of candidates to generate (default: 1000)")
    gen.add_argument("--utr", type=str, default=None,
                     help="5' UTR sequence for TISigner accessibility and "
                          "local_mfe_5prime. Use 'pET' as a shortcut for the "
                          "71nt pET UTR. Optional; if omitted, TISigner uses "
                          "CDS-only folding.")
    gen.add_argument("--output", type=str,
                     default="codon_candidates_scored.csv",
                     help="Output CSV path (default: codon_candidates_scored.csv). "
                          "Panel mode: contains top-N candidates per protein.")
    gen.add_argument("--panel-top-n", type=int, default=5,
                     help="Panel mode (multi-FASTA --protein-file): keep top N "
                          "candidates per protein in the output CSV (default: 5)")
    gen.add_argument("--panel-full", action="store_true",
                     help="Panel mode: also write all surviving candidates for "
                          "every protein to <output base>_full.csv")
    gen.add_argument("--workers", type=int, default=4,
                     help="Parallel workers (default: 4)")
    gen.add_argument("--seed", type=int, default=42,
                     help="Random seed (default: 42)")

    # ── Filter parameters ──
    filt = parser.add_argument_group("Filter parameters (v5 hard filters)")
    filt.add_argument("--homopolymer-max", type=int, default=8,
                      help="Max homopolymer run allowed (default: 8)")
    filt.add_argument("--gc-total-min", type=float, default=0.40,
                      help="Minimum total GC content (default: 0.40)")
    filt.add_argument("--gc-total-max", type=float, default=0.60,
                      help="Maximum total GC content (default: 0.60)")
    filt.add_argument("--gc-window", type=int, default=50,
                      help="Sliding window size for local GC check (default: 50)")
    filt.add_argument("--gc-step", type=int, default=10,
                      help="Sliding window step for local GC check (default: 10)")
    filt.add_argument("--gc-local-min", type=float, default=0.20,
                      help="Minimum local GC in any window (default: 0.20)")
    filt.add_argument("--gc-local-max", type=float, default=0.80,
                      help="Maximum local GC in any window (default: 0.80)")
    filt.add_argument("--cai-min", type=float, default=0.50,
                      help="Minimum CAI (default: 0.50)")
    filt.add_argument("--cai-max", type=float, default=1.00,
                      help="Maximum CAI (default: 1.00)")
    filt.add_argument("--aug-paired-threshold", type=int, default=3,
                      help="Max paired nucleotides in start codon (default: 3; "
                           "candidate rejected if >= threshold)")

    # ── Restriction sites ──
    rest = parser.add_argument_group("Restriction sites")
    rest.add_argument("--restriction-sites", type=str,
                      default="GAATTC,GGATCC,AAGCTT,CTGCAG,GTCGAC,"
                              "TCTAGA,GAGCTC,CATATG,ACTAGT,CGCGATCGCG",
                      help="Comma-separated restriction sites to avoid "
                           "(default: EcoRI,BamHI,HindIII,PstI,SalI,XbaI,"
                           "SacI,NdeI,SpeI,BsaI)")
    rest.add_argument("--no-restriction-sites", action="store_true",
                      help="Disable restriction site filtering entirely")

    # ── Generation parameters ──
    genp = parser.add_argument_group("Candidate generation parameters")
    genp.add_argument("--cai-max-attempts", type=int, default=200,
                      help="Max attempts for CAI adjustment (default: 200)")
    genp.add_argument("--dna-chisel-boost", type=float, default=0.1,
                      help="DNA Chisel codon optimization strength 0-1 "
                           "(default: 0.1)")
    genp.add_argument("--dna-chisel-max-random-iters", type=int, default=1000,
                      help="DNA Chisel max random iterations (default: 1000)")
    genp.add_argument("--min-synonymous-frequency", type=float, default=0.10,
                      help="Minimum codon frequency to use in generation "
                           "(default: 0.10)")

    # ── TIS (internal starts) parameters ──
    tis = parser.add_argument_group("TIS (translation initiation sites) parameters")
    tis.add_argument("--sd-min-length", type=int, default=4,
                     help="Minimum Shine-Dalgarno motif length (default: 4)")
    tis.add_argument("--sd-window", type=int, default=15,
                     help="Upstream window for SD search (default: 15)")
    tis.add_argument("--start-codons", type=str, default="ATG,GTG,TTG",
                     help="Comma-separated start codons for TIS counting "
                          "(default: ATG,GTG,TTG)")

    # ── local_mfe_5prime window ──
    mfe = parser.add_argument_group("local_mfe_5prime window")
    mfe.add_argument("--utr-window", type=int, default=30,
                     help="Nucleotides from UTR 3' end for local MFE window "
                          "(default: 30)")
    mfe.add_argument("--cds-window", type=int, default=30,
                     help="Nucleotides from CDS 5' end for local MFE window "
                          "(default: 30)")

    args = parser.parse_args()

    # ── Apply CLI overrides to global config ──
    FILTER_PARAMS["homopolymer_max"] = args.homopolymer_max
    FILTER_PARAMS["gc_total_min"] = args.gc_total_min
    FILTER_PARAMS["gc_total_max"] = args.gc_total_max
    FILTER_PARAMS["gc_window"] = args.gc_window
    FILTER_PARAMS["gc_step"] = args.gc_step
    FILTER_PARAMS["gc_local_min"] = args.gc_local_min
    FILTER_PARAMS["gc_local_max"] = args.gc_local_max
    FILTER_PARAMS["cai_min"] = args.cai_min
    FILTER_PARAMS["cai_max"] = args.cai_max
    FILTER_PARAMS["cai_max_attempts"] = args.cai_max_attempts
    FILTER_PARAMS["dna_chisel_boost"] = args.dna_chisel_boost
    FILTER_PARAMS["dna_chisel_max_random_iters"] = args.dna_chisel_max_random_iters
    FILTER_PARAMS["min_synonymous_frequency"] = args.min_synonymous_frequency
    FILTER_PARAMS["aug_paired_threshold"] = args.aug_paired_threshold
    FILTER_PARAMS["sd_min_length"] = args.sd_min_length
    FILTER_PARAMS["sd_window"] = args.sd_window
    FILTER_PARAMS["start_codons"] = tuple(
        c.strip().upper() for c in args.start_codons.split(",") if c.strip()
    )

    if args.no_restriction_sites:
        RESTRICTION_SITES = []
    else:
        RESTRICTION_SITES = [
            s.strip().upper() for s in args.restriction_sites.split(",") if s.strip()
        ]

    UTR_WINDOW = args.utr_window
    CDS_WINDOW = args.cds_window

    # ── Print active configuration ──
    # Resolve domain from species if provided
    if args.species:
        species_key = args.species.lower().replace(" ", "_").replace("-", "_")
        if species_key in SPECIES_DOMAIN:
            domain = SPECIES_DOMAIN[species_key]
            print(f"Species '{args.species}' → domain: {domain}")
        else:
            print(f"WARNING: Species '{args.species}' not recognized. "
                  f"Using --domain={args.domain}. "
                  f"Known species: {', '.join(sorted(SPECIES_DOMAIN.keys()))}")
            domain = args.domain
    else:
        domain = args.domain

    rank_by = args.rank_by
    # Resolve auto to actual metric for display
    if rank_by == "auto":
        rank_by = DOMAIN_RANK_METRIC.get(domain, "ml_robust5")
    # ML ranker is E. coli-only: mirror the run_pipeline fallback here so
    # panel-mode summaries and prints use the actual metric
    if rank_by in ("ml_robust5", "ensemble") and domain != "prokaryote":
        print(f"WARNING: rank_by={rank_by} is validated for E. coli only. "
              f"Falling back to '{DOMAIN_RANK_METRIC['eukaryote']}' "
              f"for eukaryote domain.")
        rank_by = DOMAIN_RANK_METRIC["eukaryote"]

    print("=" * 60)
    print(f"CODON OPTIMIZATION — Adaptive metric selection")
    print(f"  Domain: {domain}")
    print(f"  Rank by: {rank_by} ({RANK_METRIC_INFO[rank_by]})")
    print("=" * 60)

    # Get protein sequence(s): single sequence or panel (multi-FASTA)
    if args.protein_file:
        records = read_fasta(args.protein_file)
        if not records:
            parser.error("No sequences found in FASTA file.")
        proteins = [(rid.strip() or f"protein_{i + 1}", seq)
                    for i, (rid, seq) in enumerate(records)]
    elif args.protein:
        proteins = [("query", args.protein)]
    else:
        parser.error("Provide --protein or --protein-file")

    panel_mode = len(proteins) > 1
    if panel_mode:
        # Protein IDs must be unique: they key the per-protein seed and output
        ids = [p[0] for p in proteins]
        if len(set(ids)) != len(ids):
            parser.error("Duplicate FASTA headers in --protein-file; "
                         "panel mode requires unique protein IDs.")

    # Resolve UTR
    utr_resolved = None
    utr_label = "none (TISigner will use CDS-only folding)"
    if args.utr:
        if args.utr.upper() == "PET":
            utr_resolved = PET_UTR
            utr_label = f"pET ({len(utr_resolved)} nt)"
        else:
            utr_resolved = args.utr.upper().replace("U", "T")
            utr_label = f"{len(utr_resolved)} nt (custom)"

    if panel_mode:
        _lens = [len(normalize_protein(s)) for _, s in proteins]
        print(f"\nPanel: {len(proteins)} proteins "
              f"({min(_lens)}-{max(_lens)} aa)")
    else:
        protein = normalize_protein(proteins[0][1])
        print(f"\nProtein: {len(protein)} aa ({len(protein) * 3} nt)")
    print(f"5' UTR: {utr_label}")

    print(f"\nFilters:")
    print(f"  homopolymer_max={FILTER_PARAMS['homopolymer_max']}  "
          f"GC_total=[{FILTER_PARAMS['gc_total_min']},{FILTER_PARAMS['gc_total_max']}]  "
          f"GC_local=[{FILTER_PARAMS['gc_local_min']},{FILTER_PARAMS['gc_local_max']}] "
          f"(window={FILTER_PARAMS['gc_window']}, step={FILTER_PARAMS['gc_step']})")
    print(f"  CAI=[{FILTER_PARAMS['cai_min']},{FILTER_PARAMS['cai_max']}]  "
          f"AUG_paired_threshold={FILTER_PARAMS['aug_paired_threshold']}")
    print(f"  restriction_sites={len(RESTRICTION_SITES)} sites"
          + ("" if RESTRICTION_SITES else " (disabled)"))

    print(f"\nGeneration:")
    print(f"  n_candidates={args.n_candidates}  workers={args.workers}  seed={args.seed}")
    print(f"  dna_chisel_boost={FILTER_PARAMS['dna_chisel_boost']}  "
          f"cai_max_attempts={FILTER_PARAMS['cai_max_attempts']}  "
          f"min_synonymous_frequency={FILTER_PARAMS['min_synonymous_frequency']}")

    print(f"\nlocal_mfe_5prime window: utr[-{UTR_WINDOW}:] + cds[:{CDS_WINDOW}] "
          f"= {UTR_WINDOW + CDS_WINDOW} nt")

    print(f"\nRanking: {rank_by}")
    if rank_by in ("tisigner", "ensemble"):
        print(f"  TISigner accessibility (tisigner_acc = -opening_energy)")
        print(f"  RNAplfold: -W {RNAPLFOLD_WINDOW} -u {RNAPLFOLD_MAX_UNPAIRED} -O")
        print(f"  Target position: nt {TISIGNER_NT_POS} in CDS, subsegment {TISIGNER_SUBSEG_LENGTH}")
    if rank_by in ("ml_robust5", "ensemble"):
        print(f"  ML robust5 ranker: {args.ml_model or DEFAULT_ML_MODEL}")
        print(f"  Features: {ROBUST5_FEATURES}")
    if rank_by == "ensemble":
        print(f"  Ensemble = mean of per-batch rank percentiles (TISigner, ML)")
    if rank_by == "mfe":
        print(f"  Global MFE (more negative = more stable mRNA = higher rank)")
    if rank_by == "cai":
        print(f"  CAI (higher = more adapted = higher rank)")

    # Load codon usage tables
    print(f"\nLoading codon usage: {args.codon_usage}")
    codon_table, overall_freqs = parse_cocoputs_codon_usage(args.codon_usage)
    print(f"  {len(codon_table)} amino acids, "
          f"{sum(len(v) for v in codon_table.values())} codons")

    print(f"Loading codon pair usage: {args.codon_pair_usage}")
    pair_counts = parse_cocoputs_codon_pairs(args.codon_pair_usage)
    cps_table = build_cps_table(pair_counts, overall_freqs, pseudocount=0.0)
    print(f"  {len(cps_table)} codon pair scores")

    output_path = args.output

    if panel_mode:
        # ===========================================================
        # PANEL MODE: one independent run per protein.
        # ML scores are batch-relative (mean-centered per batch), so
        # each protein MUST be scored as its own batch — run_pipeline
        # is called per protein, which guarantees this.
        # Per-protein seed = args.seed + crc32(protein_id): reproducible
        # and independent of FASTA record order.
        # ===========================================================
        score_col = {"ml_robust5": "ml_score", "tisigner": "tisigner_acc",
                     "ensemble": "ensemble_score", "mfe": "MFE_global",
                     "cai": "CAI"}[rank_by]
        top_n = max(1, args.panel_top_n)
        base, ext = os.path.splitext(output_path)
        log_path = base + "_panel.log"

        print(f"\n{'=' * 60}")
        print(f"PANEL MODE: {len(proteins)} proteins, rank by {rank_by}")
        print(f"Per-protein verbose log: {log_path}")
        print(f"{'=' * 60}")

        all_full: List[pd.DataFrame] = []
        top_rows: List[pd.DataFrame] = []
        failed: List[str] = []
        t0 = time.time()

        with open(log_path, "w") as logf:
            for i, (pid, pseq) in enumerate(proteins):
                pseq = normalize_protein(pseq)
                pseed = (args.seed + zlib.crc32(pid.encode())) % (2 ** 31)
                print(f"\n[{i + 1}/{len(proteins)}] {pid} "
                      f"({len(pseq)} aa, seed={pseed})")
                logf.write(f"\n{'=' * 60}\n"
                           f"[{i + 1}/{len(proteins)}] {pid} "
                           f"({len(pseq)} aa, seed={pseed})\n{'=' * 60}\n")
                try:
                    with contextlib.redirect_stdout(logf):
                        dfp, _ = run_pipeline(
                            protein=pseq,
                            codon_table=codon_table,
                            cps_table=cps_table,
                            n_candidates=args.n_candidates,
                            utr=utr_resolved,
                            workers=args.workers,
                            seed=pseed,
                            domain=domain,
                            rank_by=rank_by,
                            ml_model_path=args.ml_model,
                        )
                except Exception as exc:
                    logf.write(f"\nERROR for {pid}: {exc}\n")
                    print(f"  ERROR: {exc}")
                    failed.append(pid)
                    continue
                if dfp.empty:
                    logf.write(f"\nNo candidates survived for {pid}\n")
                    print(f"  WARNING: no candidates survived filters")
                    failed.append(pid)
                    continue
                dfp.insert(0, "protein_id", pid)
                all_full.append(dfp)
                top_rows.append(dfp.head(top_n))
                r0 = dfp.iloc[0]
                print(f"  {len(dfp)} candidates; "
                      f"best {score_col}={r0[score_col]:.4f} "
                      f"(CAI={r0['CAI']:.3f})")

        if not top_rows:
            print("\nNo candidates survived for any protein. Exiting.")
            return

        df_top = pd.concat(top_rows, ignore_index=True)
        df_top.to_csv(output_path, index=False)
        dt = time.time() - t0
        print(f"\n{'=' * 60}")
        print(f"Saved top-{top_n} per protein: {len(df_top)} rows, "
              f"{df_top['protein_id'].nunique()} proteins -> {output_path}")
        if args.panel_full:
            full_path = base + "_full" + ext
            pd.concat(all_full, ignore_index=True).to_csv(full_path, index=False)
            print(f"Saved full candidate lists -> {full_path}")
        if failed:
            print(f"WARNING: {len(failed)} proteins failed/empty: "
                  f"{', '.join(failed)}")
        print(f"Total wall time: {dt / 60:.1f} min "
              f"({dt / len(proteins):.1f} s/protein)")

        # Compact summary: best candidate per protein
        print(f"\n--- Panel summary: best candidate per protein "
              f"(rank by {rank_by}) ---")
        print(f"{'Protein':<28} {'TopScore':>10} {'CAI':>6} "
              f"{'GC_tot':>7} {'CDS[:40]'}")
        print("-" * 100)
        for dfp in all_full:
            r0 = dfp.iloc[0]
            print(f"{str(r0['protein_id']):<28} {r0[score_col]:>10.4f} "
                  f"{r0['CAI']:>6.3f} {r0['GC_total']:>7.4f} "
                  f"{r0['cds_sequence'][:40]}")
        return

    # Run pipeline (single protein)
    df, filter_stats = run_pipeline(
        protein=protein,
        codon_table=codon_table,
        cps_table=cps_table,
        n_candidates=args.n_candidates,
        utr=utr_resolved,
        workers=args.workers,
        seed=args.seed,
        domain=domain,
        rank_by=rank_by,
        ml_model_path=args.ml_model,
    )

    if df.empty:
        print("\nNo candidates survived all filters. Exiting.")
        return

    # Save output
    df.to_csv(output_path, index=False)
    print(f"\nSaved {len(df)} candidates to {output_path}")

    # Print filter statistics
    print("\n--- Filter Statistics ---")
    print(f"{'Stage':<25} {'Input':>8} {'Removed':>8} {'Remaining':>10}")
    print("-" * 55)
    for s in filter_stats:
        print(f"{s['stage']:<25} {s['N_input']:>8} "
              f"{s['N_removed']:>8} {s['N_remaining']:>10}")

    # Print top-10 summary
    if rank_by in ("auto", "tisigner"):
        print(f"\n--- Top 10 Candidates (ranked by TISigner accessibility) ---")
        print(f"{'Rank':>4} {'TIS_acc':>9} {'OpenEn':>9} "
              f"{'MFE_5p':>8} {'CAI':>6} {'TIS':>4} {'CPB':>7} {'CDS[:50]'}")
        print("-" * 90)
        for _, row in df.head(10).iterrows():
            print(f"{int(row['rank']):>4} {row['tisigner_acc']:>9.4f} "
                  f"{row['opening_energy']:>9.4f} "
                  f"{row['local_mfe_5prime']:>8.1f} {row['CAI']:>6.3f} "
                  f"{int(row['TIS']):>4} {row['CPB']:>7.3f} "
                  f"{row['cds_sequence'][:50]}")
    elif rank_by == "ml_robust5":
        print(f"\n--- Top 10 Candidates (ranked by ML robust5 score) ---")
        print(f"{'Rank':>4} {'ML_score':>9} {'CpG/kb':>8} {'CAI':>6} "
              f"{'GC_tot':>7} {'CPB':>7} {'CDS[:50]'}")
        print("-" * 95)
        for _, row in df.head(10).iterrows():
            print(f"{int(row['rank']):>4} {row['ml_score']:>9.4f} "
                  f"{row['cpg_per_kb']:>8.2f} {row['CAI']:>6.3f} "
                  f"{row['GC_total']:>7.4f} {row['CPB']:>7.3f} "
                  f"{row['cds_sequence'][:50]}")
    elif rank_by == "ensemble":
        print(f"\n--- Top 10 Candidates (ranked by ensemble = mean rank pct "
              f"of TISigner + ML) ---")
        print(f"{'Rank':>4} {'Ensembl':>8} {'TIS_acc':>9} {'ML_score':>9} "
              f"{'CAI':>6} {'CDS[:50]'}")
        print("-" * 95)
        for _, row in df.head(10).iterrows():
            print(f"{int(row['rank']):>4} {row['ensemble_score']:>8.4f} "
                  f"{row['tisigner_acc']:>9.4f} {row['ml_score']:>9.4f} "
                  f"{row['CAI']:>6.3f} {row['cds_sequence'][:50]}")
    elif rank_by == "mfe":
        print(f"\n--- Top 10 Candidates (ranked by MFE / mRNA stability) ---")
        print(f"{'Rank':>4} {'MFE':>10} {'CAI':>6} {'GC_tot':>7} {'CPB':>7} {'CDS[:50]'}")
        print("-" * 80)
        for _, row in df.head(10).iterrows():
            print(f"{int(row['rank']):>4} {row['MFE_global']:>10.2f} "
                  f"{row['CAI']:>6.3f} {row['GC_total']:>7.4f} "
                  f"{row['CPB']:>7.3f} "
                  f"{row['cds_sequence'][:50]}")
    elif rank_by == "cai":
        print(f"\n--- Top 10 Candidates (ranked by CAI) ---")
        print(f"{'Rank':>4} {'CAI':>6} {'MFE':>10} {'GC_tot':>7} {'CPB':>7} {'CDS[:50]'}")
        print("-" * 80)
        for _, row in df.head(10).iterrows():
            print(f"{int(row['rank']):>4} {row['CAI']:>6.3f} "
                  f"{row['MFE_global']:>10.2f} {row['GC_total']:>7.4f} "
                  f"{row['CPB']:>7.3f} "
                  f"{row['cds_sequence'][:50]}")


if __name__ == "__main__":
    main()
