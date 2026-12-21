# ============================================================
# Script  : 03_annotation_and_clean_plots.R
# Project : GSE10072 Differential Expression
# Author  : Amin Mosallanejad
# Description: Create clean plots using probe-set IDs (no gene-symbol annotation)
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(tibble)
  library(ggrepel)
})

# -----------------------------
# Resolve project directory
# -----------------------------
# Resolve the project root from this script's location (portable across systems)
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Run this script with Rscript from the command line.")
}
script_path <- normalizePath(sub("^--file=", "", script_arg[1]),
                              winslash = "/", mustWork = TRUE)
project_dir <- dirname(dirname(script_path))
setwd(project_dir)

# -----------------------------
# Load previous results
# -----------------------------
cat(">>> Loading previous results...\n")
results <- read.csv("02_processed_data/limma_full_results.csv")
gse     <- readRDS("01_raw_data/GSE10072_raw.rds")
expr    <- exprs(gse)
pheno   <- read.csv("02_processed_data/sample_metadata.csv", row.names = 1)
group   <- factor(pheno$group, levels = c("Normal", "Tumor"))

# -----------------------------
# Simple annotation (using ProbeID for now)
# -----------------------------
results$ProbeLabel <- results$ProbeID

# Significant DEGs
deg <- results %>%
  filter(adj.P.Val < 0.05, abs(logFC) > 1) %>%
  arrange(adj.P.Val)

cat(">>> Number of significant DEGs:", nrow(deg), "\n\n")

# -----------------------------
# Clean Volcano Plot
# -----------------------------
cat(">>> Creating clean Volcano plot...\n")

results$Significant <- case_when(
  results$adj.P.Val < 0.05 & results$logFC > 1  ~ "Up",
  results$adj.P.Val < 0.05 & results$logFC < -1 ~ "Down",
  TRUE ~ "NS"
)

# Select top genes to label (using ProbeID)
top_genes <- results %>%
  filter(Significant != "NS") %>%
  arrange(adj.P.Val) %>%
  head(10)

volcano_clean <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(color = Significant), alpha = 0.6, size = 1.4) +
  scale_color_manual(values = c("Up" = "#E63946", "Down" = "#457B9D", "NS" = "grey85")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_text_repel(
    data = top_genes,
    aes(label = ProbeLabel),
    size = 3,
    max.overlaps = 15,
    box.padding = 0.35,
    segment.color = "grey50"
  ) +
  labs(
    title = "Volcano Plot - GSE10072",
    subtitle = "Lung Adenocarcinoma vs Normal Tissue",
    x = "log2 Fold Change (Tumor / Normal)",
    y = "-log10 Adjusted P-value",
    color = "Regulation"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 11, color = "grey30"),
    panel.grid.minor = element_blank()
  )

ggsave("04_figures/02_volcano_clean.png", volcano_clean,
       width = 9.5, height = 7, dpi = 320)

cat(">>> Clean Volcano plot saved: 04_figures/02_volcano_clean.png\n")

# -----------------------------
# Clean Heatmap (Top 25 genes)
# -----------------------------
cat(">>> Creating clean Heatmap (Top 25 significant probe sets)...\n")

top25 <- deg %>% head(25)
mat <- expr[top25$ProbeID, ]
rownames(mat) <- top25$ProbeID
mat_scaled <- t(scale(t(mat)))

annotation_col <- data.frame(Group = group)
rownames(annotation_col) <- colnames(mat)

ann_colors <- list(
  Group = c(Normal = "#2A9D8F", Tumor = "#E76F51")
)

pheatmap(
  mat_scaled,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 9,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  color = colorRampPalette(c("#1D3557", "white", "#E63946"))(100),
  main = "Top 25 Differentially Expressed Probe Sets\nGSE10072 - Tumor vs Normal",
  filename = "04_figures/03_heatmap_top25_clean.png",
  width = 10,
  height = 8.5
)

cat(">>> Clean Heatmap saved: 04_figures/03_heatmap_top25_clean.png\n")

# -----------------------------
# Finish
# -----------------------------
cat("\n============================================\n")
cat("Script 03 completed successfully!\n")
cat("New clean figures created:\n")
cat(" - 04_figures/02_volcano_clean.png\n")
cat(" - 04_figures/03_heatmap_top25_clean.png\n")
cat("============================================\n")
