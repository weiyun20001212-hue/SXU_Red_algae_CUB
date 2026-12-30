# ===== Install Required Packages =====

if (!require("dendextend")) install.packages("dendextend")
if (!require("circlize")) install.packages("circlize")
if (!require("mclust")) install.packages("mclust")
if (!require("ape")) install.packages("ape")

library(dendextend)
library(circlize)
library(mclust)
library(ape)

# ===== Parameter Settings =====

rscu_file <- "RSCU_data.csv"
cds_file  <- "CDS_genetic_distance.csv"
output_pdf <- "RSCU_CDS_tanglegram.pdf"

title_main <- " "
model_cds <- "K80"
k_clusters <- 4
alpha_line <- 1
branch_lwd <- 5
connect_lwd <- 5
font_family <- "serif"

# =====================================================
# Font Size and Spacing Settings
# Adjust these parameters to customize the plot layout
# =====================================================

label_cex <- 1.9        # Species label size
title_cex <- 1.3
main_title_cex <- 1.4

# Scaling factor for the spacing between dendrograms
center_gap_mult <- 7.0

# Inner margin between dendrograms
margin_inner <- label_cex * center_gap_mult

# Outer margin between dendrograms and plot boundaries
margin_outer <- label_cex * 0.2

# ===== Tab20 Color Palette =====

tab20_colors <- c(
  "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
  "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
  "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5",
  "#c49c94", "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5"
)

# ===== 1. Read Input Data =====

rscu <- read.csv(rscu_file, row.names = 1)

if (grepl("\\.fasta$", cds_file, ignore.case = TRUE)) {
  
  seqs <- read.dna(cds_file, format = "fasta")
  
  dist_cds <- dist.dna(seqs, model = model_cds)
  
  cds_name <- rownames(as.matrix(dist_cds))
  
} else {
  
  cds <- read.csv(cds_file, row.names = 1)
  
  dist_cds <- as.dist(cds)
  
  cds_name <- rownames(cds)
}

# Retain taxa shared by both datasets

common_samples <- intersect(rownames(rscu), cds_name)

rscu <- rscu[common_samples, ]

dist_cds <- as.dist(
  as.matrix(dist_cds)[common_samples, common_samples]
)

# ===== 2. Hierarchical Clustering =====

hc1 <- hclust(dist(rscu), method = "ward.D2")

hc2 <- hclust(dist_cds, method = "ward.D2")

# Assign colors to dendrogram branches

dend1 <- color_branches(
  as.dendrogram(hc1),
  k = k_clusters,
  col = adjustcolor(
    tab20_colors[1:k_clusters],
    alpha.f = alpha_line
  )
)

dend2 <- color_branches(
  as.dendrogram(hc2),
  k = k_clusters,
  col = adjustcolor(
    tab20_colors[1:k_clusters],
    alpha.f = alpha_line
  )
)

# ===== 3. Connecting Line Colors =====

link_colors <- adjustcolor(
  c("#4C72B0", "#55A868", "#C44E52", "#8172B3", "#64B5CD"),
  alpha.f = 0.7
)

# ===== 4. Generate the Tanglegram =====

pdf(
  output_pdf,
  width = 13.5,
  height = 6.5,
  family = font_family
)

par(family = font_family)

tanglegram(
  dend1, dend2,
  lab.cex = label_cex,
  
  # Control the spacing between dendrograms
  margin_inner = margin_inner,
  
  # Control the outer plot margins
  margin_outer = margin_outer,
  
  lwd = branch_lwd,
  edge.lwd = connect_lwd,
  highlight_distinct_edges = TRUE,
  common_subtrees_color_lines = TRUE,
  main_left = "RSCU-based clustering",
  main_right = "CDS-based clustering",
  main = ifelse(title_main == "", NULL, title_main),
  cex.main = main_title_cex,
  cex.main.left = title_cex,
  cex.main.right = title_cex,
  color_lines = link_colors
)

dev.off()

# ===== 5. Calculate the Adjusted Rand Index (ARI) =====

ari <- adjustedRandIndex(
  cutree(hc1, k_clusters),
  cutree(hc2, k_clusters)
)

cat("\nARI =", round(ari, 3), "\n")
