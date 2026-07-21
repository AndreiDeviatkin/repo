# R version tested with:
# ape        5.8.1
# otuSummary 0.1.2
# phangorn   2.12.1
# ggplot2    4.0.1
# scales     1.4.0

library(ape)
library(otuSummary)
library(phangorn)
library(ggplot2)
library(scales)

setwd("D:/R/data/subtypes")


# ---------- Pairwise nucleotide and amino acid distances ----------

dna <- read.dna("tick_nt_0.98_al_ORF.fas", format = "fasta")

nt_dist <- dist.gene(dna, method = "percentage", pairwise.deletion = TRUE)
nt_dist <- matrixConvert(nt_dist, colname = c("id1", "id2", "nt_distance"))

protein <- read.phyDat("tick_aa_0.98_al_ORF.fas", format = "fasta", type = "AA")


# Figure 2A: uncorrected amino acid distances (Hamming distance)
aa_uncorrected <- as.matrix(dist.hamming(protein))
aa_uncorrected <- matrixConvert(aa_uncorrected, colname = c("id1", "id2", "aa_distance"))


# Figure 2B: amino acid distances using Blosum62 model
aa_blosum62 <- as.matrix(dist.ml(protein, model = "Blosum62"))
aa_blosum62 <- matrixConvert(aa_blosum62, colname = c("id1", "id2", "aa_distance"))


prepare_distances <- function(aa_dist) {
  
  data <- data.frame(
    id1 = as.character(nt_dist$id1),
    id2 = as.character(nt_dist$id2),
    nt_distance = as.numeric(nt_dist$nt_distance),
    aa_distance = as.numeric(aa_dist$aa_distance)
  )
  
  data$sp1 <- gsub("_subtype_.*", "", gsub(".*_species_", "", data$id1))
  data$sp2 <- gsub("_subtype_.*", "", gsub(".*_species_", "", data$id2))
  
  data$comparison <- ifelse(data$sp1 == data$sp2,
                            "intraspecies",
                            "interspecies")
  
  return(data)
}


plot_distance <- function(data, aa_limits, aa_breaks) {
  
  ggplot(data, aes(x = nt_distance * 100,
                   y = aa_distance * 100,
                   colour = comparison)) +
    geom_point(alpha = 0.15, size = 0.6) +
    scale_colour_manual(values = c("darkblue", "darkred")) +
    guides(colour = "none") +
    geom_vline(xintercept = c(21.4, 24.6),
               linetype = "dashed",
               linewidth = 0.3) +
    geom_hline(yintercept = aa_breaks,
               linetype = "dashed",
               linewidth = 0.3) +
    xlab("Nucleotide distance (%)") +
    ylab("Amino acid distance (%)") +
    scale_x_continuous(expand = c(0,0), limits = c(0,65)) +
    scale_y_continuous(expand = c(0,0), limits = aa_limits, breaks = pretty_breaks()) +
    theme_classic() +
    theme(axis.title = element_text(face = "bold"))
}

# Figure 2A
fig2A_data <- prepare_distances(aa_uncorrected)

Figure_2A <- plot_distance(fig2A_data,
                           aa_limits = c(0,45),
                           aa_breaks = c(12.3,15.1))

Figure_2A


# Figure 2B
fig2B_data <- prepare_distances(aa_blosum62)

Figure_2B <- plot_distance(fig2B_data,
                           aa_limits = c(0,65),
                           aa_breaks = c(13.5,16.7))

Figure_2B



# ---------- Figure 3: pairwise dN/dS distribution ----------

dnds <- read.csv("tick_nt_0.98_al_ORF_codon.fas_dnds.txt")

dnds$dnds_ratio <- dnds[,8] / dnds[,7]

dnds <- data.frame(
  id1 = as.character(dnds$name1),
  id2 = as.character(dnds$name2),
  dnds_ratio = dnds$dnds_ratio
)


dnds$sp1 <- gsub("_subtype_.*", "", gsub(".*_species_", "", dnds$id1))
dnds$sp2 <- gsub("_subtype_.*", "", gsub(".*_species_", "", dnds$id2))

dnds$comparison <- ifelse(dnds$sp1 == dnds$sp2,
                          "intraspecies",
                          "interspecies")

Figure_3 <- ggplot(dnds, aes(x = dnds_ratio, fill = comparison)) +
  geom_histogram(binwidth = 0.001, alpha = 0.8, position = "identity") +
  scale_fill_manual(values = c("intraspecies" = "darkblue",
                               "interspecies" = "darkred")) +
  geom_vline(xintercept = c(0.104, 0.128),
             linetype = "dashed",
             linewidth = 0.3) +
  xlab("Pairwise Nei–Gojobori dN/dS ratio") +
  ylab("Number of comparisons") +
  scale_x_continuous(expand = c(0,0), breaks = pretty_breaks()) +
  theme_classic() +
  theme(axis.title = element_text(face = "bold"),
        legend.position = "none")

Figure_3
