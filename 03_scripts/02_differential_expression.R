# ============================================================
# Script  : 02_differential_expression.R
# Project : Differential Expression Analysis of GSE10072
# Author  : Amin Mosallanejad
# Description: limma differential expression + Volcano + Heatmap
# ============================================================

# -----------------------------
# 1. Load packages
# -----------------------------
suppressPackageStartupMessages({
  library(Biobase)     # for exprs()
  library(limma)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(tibble)
})

# -----------------------------
# 2. Resolve project directory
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

cat(">>> Working directory:\n")
print(getwd())
cat("\n")

# -----------------------------
# 3. Load data from previous step
# -----------------------------
cat(">>> Loading data...\n")

gse   <- readRDS("01_raw_data/GSE10072_raw.rds")
pheno <- read.csv("02_processed_data/sample_metadata.csv", row.names = 1)
expr  <- exprs(gse)

# Make sure group is a factor with correct levels
group <- factor(pheno$group, levels = c("Normal", "Tumor"))

cat(">>> Group distribution:\n")
print(table(group))
cat("\n")

# -----------------------------
# 4. Differential Expression with limma
# -----------------------------
cat(">>> Running limma differential expression...\n")

design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

fit <- lmFit(expr, design)
contrast.matrix <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Full results table
results <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH")
results <- results %>% rownames_to_column("ProbeID")

# Save full results
write.csv(results, "02_processed_data/limma_full_results.csv", row.names = FALSE)
cat(">>> Full results saved: 02_processed_data/limma_full_results.csv\n")

# Significant DEGs
deg <- results %>%
  filter(adj.P.Val < 0.05, abs(logFC) > 1)

write.csv(deg, "02_processed_data/significant_DEGs.csv", row.names = FALSE)

cat("\n================= RESULTS =================\n")
cat("Total significant DEGs (adj.P < 0.05 & |logFC| > 1):", nrow(deg), "\n")
cat("Upregulated in Tumor :", sum(deg$logFC > 1), "\n")
cat("Downregulated in Tumor:", sum(deg$logFC < -1), "\n")
cat("===========================================\n\n")

# -----------------------------
# 5. Volcano Plot
# -----------------------------
cat(">>> Creating Volcano plot...\n")

results$Significant <- ifelse(results$adj.P.Val < 0.05 & abs(results$logFC) > 1,
                              "Significant", "Not Significant")

volcano <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val), color = Significant)) +
  geom_point(alpha = 0.55, size = 1.15) +
  scale_color_manual(values = c("grey70", "#D62728")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.6) +
  labs(
    title = "Volcano Plot - GSE10072",
    subtitle = "Lung Adenocarcinoma vs Normal Tissue",
    x = "log2 Fold Change (Tumor / Normal)",
    y = "-log10 Adjusted P-value"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11, color = "grey30")
  )

ggsave("04_figures/02_volcano_plot.png", volcano,
       width = 9, height = 6.8, dpi = 300)

cat(">>> Volcano plot saved: 04_figures/02_volcano_plot.png\n")

# -----------------------------
# 6. Heatmap of top 50 genes
# -----------------------------
cat(">>> Creating Heatmap of top 50 significant probe sets...\n")

top50_probes <- results %>%
  arrange(adj.P.Val) %>%
  head(50) %>%
  pull(ProbeID)

mat <- expr[top50_probes, ]
mat_scaled <- t(scale(t(mat)))

# Annotation for columns
annotation_col <- data.frame(Group = group)
rownames(annotation_col) <- colnames(mat)

# Color for annotation
ann_colors <- list(Group = c(Normal = "#4CAF50", Tumor = "#E53935"))

pheatmap(
  mat_scaled,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_rownames = FALSE,
  show_colnames = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  main = "Top 50 Differentially Expressed Probe Sets\nGSE10072 - Tumor vs Normal",
  filename = "04_figures/03_heatmap_top50.png",
  width = 9.5,
  height = 8.5
)

cat(">>> Heatmap saved: 04_figures/03_heatmap_top50.png\n")

# -----------------------------
# 7. Finish
# -----------------------------
cat("\n============================================\n")
cat("Script 02 completed successfully!\n")
cat("Check the figures in the 04_figures/ folder.\n")
cat("============================================\n")
