# 2026_hiPS-Snai2

Markdown

# 2026: Bulk RNA-seq and scRNA-seq Analysis Pipelines
Transcriptomic downstream analysis and visualization pipelines for Bulk RNA-seq (Figure 4) and Single-cell RNA-seq (RamDA-seq)(Figure 6).

## Repository Contents

### 1. Bulk RNA-seq (`RNA-seq/`)
* `RNA-seq_analysis.R`: R script for PCA dimensionality reduction, Volcano plot, DEG counts bar plot, cell polarity/adhesion heatmap, and GO Biological Process enrichment (`clusterProfiler`).
* **Input**: `Expression Browser.xlsx`

### 2. Single-cell RNA-seq (`scRNA-seq/`)
* `scRNA-seq_analysis.R`: R script for Seurat clustering, Slingshot trajectory inference, and figure generation (Figure 6).
* **Input**: `data/count_matrix.csv`

## Requirements
* **R**: v4.6.2
* **Bulk RNA-seq**: `readxl`, `dplyr`, `tidyr`, `tibble`, `ggplot2`, `ggrepel`, `pheatmap`, `viridis`, `clusterProfiler`, `org.Hs.eg.db`
* **scRNA-seq**:`dplyr`, `ggplot2`, `patchwork`, `RColorBrewer`, `scales`
* **Seurat**: v6.0.1
* **slingshot**: v2.22.0
* **SingleCellExperiment**: v1.36.0

  ## Data Availability
Raw sequencing reads and processed expression matrices have been deposited in [GEO / DRR] under accession number
* **Bulk RNA-seq**: **[PRJDB46355]**.
* **scRNA-seq**: **[PRJDB46360]**.
