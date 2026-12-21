# ============================================================
# Script  : 01_download_and_QC.R
# Project : Differential Expression Analysis of GSE10072
# Author  : Amin Mosallanejad
# Description: Download GSE10072 from GEO and perform basic QC
# ============================================================

# -----------------------------
# 1. Load packages
# -----------------------------
suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(limma)
  library(ggplot2)
  library(dplyr)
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

# Create required folders
dir.create("01_raw_data", showWarnings = FALSE, recursive = TRUE)
dir.create("02_processed_data", showWarnings = FALSE, recursive = TRUE)
dir.create("04_figures", showWarnings = FALSE, recursive = TRUE)

cat(">>> Working directory set to:\n")
print(getwd())
cat("\n")

# -----------------------------
# 3. Download GSE10072
# -----------------------------
cat(">>> Downloading GSE10072 from GEO (this may take a few minutes)...\n")

gse_list <- getGEO("GSE10072", GSEMatrix = TRUE, getGPL = FALSE)

# GSE10072 has only one platform
gse <- gse_list[[1]]

cat(">>> Download completed.\n")
cat("Number of samples :", ncol(gse), "\n")
cat("Number of probes  :", nrow(gse), "\n\n")

# Save the GEO series-matrix ExpressionSet (processed expression values, not raw CEL files)
saveRDS(gse, file = "01_raw_data/GSE10072_raw.rds")
cat(">>> Raw ExpressionSet saved: 01_raw_data/GSE10072_raw.rds\n")

# -----------------------------
# 4. Clean phenotype / metadata
# -----------------------------
pheno <- pData(gse)

# Create clean group: Tumor vs Normal
# Looking at source_name_ch1 is the most reliable way for this dataset
pheno$group <- ifelse(
  grepl("Tumor|tumor|adenocarcinoma", pheno$source_name_ch1, ignore.case = TRUE),
  "Tumor",
  "Normal"
)

pheno$group <- factor(pheno$group, levels = c("Normal", "Tumor"))

# Add sample title for easier checking
pheno$sample_title <- pheno$title

# Save metadata
write.csv(pheno, file = "02_processed_data/sample_metadata.csv", row.names = TRUE)

cat(">>> Sample group distribution:\n")
print(table(pheno$group))
cat("\n")

# -----------------------------
# 5. Expression matrix
# -----------------------------
expr <- exprs(gse)

# Quick check
cat(">>> Expression matrix dimensions:", dim(expr), "\n")
cat(">>> Range of expression values:", range(expr, na.rm = TRUE), "\n\n")

# Save expression matrix
saveRDS(expr, file = "02_processed_data/expression_matrix_raw.rds")
cat(">>> Expression matrix saved: 02_processed_data/expression_matrix_raw.rds\n")

# -----------------------------
# 6. Basic QC – Density plot
# -----------------------------
cat(">>> Generating density plot...\n")

png("04_figures/01_expression_density.png", width = 1000, height = 700, res = 120)
plotDensities(expr,
              legend = FALSE,
              main = "Expression Density - GSE10072 (All Samples)")
dev.off()

cat(">>> Density plot saved: 04_figures/01_expression_density.png\n")

# -----------------------------
# 7. Finish
# -----------------------------
cat("\n============================================\n")
cat("Script 01 completed successfully!\n")
cat("Next step: Run 02_differential_expression.R\n")
cat("============================================\n")
