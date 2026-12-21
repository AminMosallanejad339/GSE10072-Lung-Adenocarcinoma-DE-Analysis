
# Differential Expression Analysis of Lung Adenocarcinoma (GSE10072)

**An R/Bioconductor workflow for probe-level differential expression analysis of lung adenocarcinoma versus normal lung tissue.**

[![R](https://img.shields.io/badge/R-4.4+-blue.svg)](https://www.r-project.org/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-3.20-green.svg)](https://bioconductor.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE.txt)

---

## Project Overview

This project performs a probe-level differential expression analysis on the public microarray dataset **GSE10072** using the Bioconductor ecosystem in R.

**Dataset:** [GSE10072](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10072)  
- Platform: Affymetrix Human Genome U133A  
- Samples: 58 Lung Adenocarcinoma + 49 Normal lung tissue  
- Total probe sets: 22,283

---

## Key Results

| Metric                 | Value                        |
| ---------------------- | ---------------------------- |
| Total significant probe sets | **859**                      |
| Upregulated probe sets | 297                          |
| Downregulated probe sets | 562                          |
| Significance threshold | adj.P < 0.05 & \|logFC\| > 1 |

---

## Project Structure


```
GSE10072-Lung-Adenocarcinoma-DE-Analysis/
 ├── 01_raw_data/                  # GEO series-matrix ExpressionSet
 ├── 02_processed_data/            # Metadata + DEG tables
 ├── 03_scripts/                   # Analysis scripts
 │   ├── 01_download_and_QC.R
 │   ├── 02_differential_expression.R
 │   └── 03_clean_plots.R
 ├── 04_figures/                   # Final figures
 │   ├── 01_expression_density.png
 │   ├── 02_volcano_clean.png
 │   └── 03_heatmap_top25_clean.png
 ├── 06_docs/
 └── README.md
```

## Data source and original study

GSE10072 was originally reported by Landi et al. (2008), *Gene expression signature of cigarette smoking and its role in lung adenocarcinoma development and survival*, **PLOS ONE** 3(2):e1651. [https://doi.org/10.1371/journal.pone.0001651](https://doi.org/10.1371/journal.pone.0001651). This repository performs a separate Tumor-versus-Normal reanalysis of the 107-sample GEO series; it does not reproduce the original paper's full smoking-stratified analyses.

## Methods Summary

1. Data was downloaded from GEO using `GEOquery`
2. Differential expression analysis was performed with `limma` (linear modeling + empirical Bayes moderation)
3. Probe sets with adjusted p-value < 0.05 and absolute log2 fold change > 1 were considered significant
4. Visualization was performed using `ggplot2` and `pheatmap`

---

## Main Figures

The labels in these plots are Affymetrix probe-set IDs, not gene symbols; a separate annotation step is not included in this repository.

### Volcano Plot
![Volcano Plot](04_figures/02_volcano_clean.png)

### Heatmap (Top 25 significant probe sets)
![Heatmap](04_figures/03_heatmap_top25_clean.png)

---

## How to Reproduce

The GEO series matrix contains processed expression values (RMA-normalized for GPL96); the saved `GSE10072_raw.rds` filename is retained for compatibility and does not mean raw CEL intensity files.

### 1. Clone the repository

```bash
git clone https://github.com/AminMosallanejad339/GSE10072-Lung-Adenocarcinoma-DE-Analysis.git
cd GSE10072-Lung-Adenocarcinoma-DE-Analysis
```

### 2. Set up the R environment

This project was developed with R (>= 4.4) and Bioconductor (>= 3.20). Install the required packages:

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("GEOquery", "Biobase", "limma"))
install.packages(c("ggplot2", "pheatmap", "dplyr", "tibble", "ggrepel"))
```

### 3. Run the analysis pipeline

```bash
Rscript 03_scripts/01_download_and_QC.R
Rscript 03_scripts/02_differential_expression.R
Rscript 03_scripts/03_clean_plots.R
```

---

## Author

**Amin Mosallanejad**  
- GitHub: [AminMosallanejad339](https://github.com/AminMosallanejad339)  
- LinkedIn: [amin-mosallanejad](https://www.linkedin.com/in/amin-mosallanejad)  
- Email: mosallanejadamin1400@gmail.com

---

## License

This project is licensed under the MIT License.
