# Prostate Cancer scRNA-seq Analysis Pipeline

Single-cell RNA sequencing analysis of prostate cancer tumor microenvironment (TME) using dataset **GSE193337** (4 benign / 4 tumor samples, 4 matched patients).

**Author:** Hamed Khedmatgozar, PhD  
**Affiliation:** Texas Tech University Health Sciences Center  
**Contact:** HamedKhedmatgozar1@gmail.com

---

## Dataset

| Property | Value |
|----------|-------|
| GEO Accession | GSE193337 |
| Samples | 8 (P1n, P2n, P3n, P4n, P1t, P2t, P3t, P4t) |
| Raw cells | 39,516 |
| Cells after QC + doublet removal | 23,820 |
| Technology | 10x Genomics Chromium 3' scRNA-seq |
| Genome | Human (GRCh38) |

---

## Pipeline Overview

```
01_load_and_merge.R        Load 10x data → merge 8 samples
02_quality_control.R       Adaptive QC filtering + doublet detection
03_normalization.R         Log-normalization, HVG selection, scaling
04_cell_cycle.R            Cell cycle scoring (regression not needed)
05_dimensionality.R        PCA (50 PCs) → Harmony → UMAP
06_clustering.R            Leiden clustering, clustree resolution sweep
07_annotation.R            FindAllMarkers + cell type annotation
08_epithelial_subclustering.R   Two-pass epithelial sub-clustering
09_differential_abundance.R     MiloR differential abundance analysis
10_pseudobulk_DE.R         edgeR pseudobulk differential expression
11_visualization.R         UMAP, violin, dot, and feature plots
```

---

## Cell Types Identified

| Cell Type | Marker Genes | Notes |
|-----------|-------------|-------|
| CD4 T cell | IL7R, LTB, ICOS, CD28 | |
| CD8 T cell | CD8A, GZMB, NKG7 | |
| NK cell | XCL1, KLRC1, KLRC2, GNLY | |
| B cell | MS4A1, CD79A, VPREB3 | Naive B cells |
| TAM | C1QA, C1QB, C1QC, TREM2 | TREM2+ immunosuppressive |
| Monocyte | S100A8, S100A12, CD14 | Inflammatory myeloid |
| Mast cell | TPSAB1, TPSB2, MS4A2 | Tumor-enriched |
| CAF | LUM, PDGFRA, SFRP2 | Cancer-associated fibroblasts |
| Endothelial | PECAM1, VWF, ACKR1 | Blood endothelial |
| Lymphatic endothelial | VEGFC, GJA5, SEMA3G | |
| Smooth muscle | MYH11, MYOCD, CASQ2 | |
| Epithelial luminal | KLK3, KLK2, AR, NKX3-1 | |
| Epithelial basal | KRT5, KRT14, TP63 | |

### Epithelial Sub-clusters

| Sub-cluster | Markers | Annotation |
|-------------|---------|------------|
| 1 | KRT5, KRT14, KRT17 | Basal |
| 2 | KLK3, AR, AMACR, ERG | **Malignant luminal** |
| 3 | SCGB3A1, PIGR, MMP7 | Club / hillock cells |
| 4 | KLK3, KLK2, AR, FOLH1 | Normal luminal secretory |
| 6 | KLK3, MSMB, ACPP | Normal luminal (high secretory) |
| 8 | KRT5, KRT14, MKI67, TOP2A | Proliferating basal |

---

## Requirements

### R packages

```r
# CRAN
install.packages(c("Seurat", "harmony", "dplyr", "ggplot2",
                   "patchwork", "clustree", "BiocManager"))

# Bioconductor
BiocManager::install(c("scDblFinder", "SingleCellExperiment",
                       "miloR", "muscat", "DESeq2", "edgeR",
                       "BiocParallel"))

# GitHub
remotes::install_github("satijalab/seurat-wrappers")
```

### R version

Tested on R 4.4.1

---

## Usage

### 1. Prepare data

Download GSE193337 from GEO and place all `.gz` files in one folder. Then run the reorganization script to create per-sample subfolders:

```r
source("01_load_and_merge.R")
```

This automatically:
- Detects the 8 valid 10x samples (ignores non-10x files in the GEO download)
- Creates per-sample subfolders with standardized filenames
- Merges all samples into one Seurat object
- Assigns group labels (benign/tumor) from sample name suffix

### 2. Run QC

```r
source("02_quality_control.R")
```

Uses adaptive per-sample MAD-based thresholds (not fixed cutoffs) and scDblFinder for doublet detection run per sample.

### 3–11. Run remaining scripts in order

Each script reads from the previous checkpoint `.rds` file and saves its output.

---

## Key Findings

- **23,820 high-quality cells** across 8 samples after QC and doublet removal
- **15 major cell type clusters** identified at Leiden resolution 0.6
- **Malignant epithelial population** (cluster 2 in epithelial sub-clustering) identified by AMACR+/ERG+ expression and near-exclusive tumor enrichment
- **TREM2+ TAMs** (C1QA/B/C+TREM2+) represent the dominant macrophage population — associated with immunosuppression and poor prognosis in prostate cancer
- **Mast cells** are tumor-enriched, consistent with emerging pro-tumorigenic role in prostate cancer
- **Differential abundance analysis** (MiloR) confirms epithelial luminal neighbourhoods show the greatest tumor vs benign enrichment
- **No cell cycle regression** needed — proliferating cells mix freely across all PCA arms, indicating cell type drives transcriptional structure

---

## File Structure

```
prostate_scrna_pipeline/
├── README.md
├── 01_load_and_merge.R
├── 02_quality_control.R
├── 03_normalization.R
├── 04_cell_cycle.R
├── 05_dimensionality.R
├── 06_clustering.R
├── 07_annotation.R
├── 08_epithelial_subclustering.R
├── 09_differential_abundance.R
├── 10_pseudobulk_DE.R
└── 11_visualization.R
```

---

## Citation

If you use this pipeline, please cite:

- **Seurat**: Hao et al. 2021, Cell
- **Harmony**: Korsunsky et al. 2019, Nature Methods
- **scDblFinder**: Germain et al. 2022, F1000Research
- **MiloR**: Dann et al. 2022, Nature Biotechnology
- **muscat**: Crowell et al. 2020, Nature Communications
- **GSE193337**: original dataset publication

---

## Notes

- All `.rds` checkpoint files are excluded from the repository (too large for GitHub). Rerun scripts sequentially to reproduce.
- Large file writes go to `C:/scRNAseq_temp/` to avoid OneDrive sync issues.
- The pipeline uses **Leiden clustering** (algorithm 4 in Seurat) rather than the older Louvain algorithm.
- Pseudobulk DE uses **edgeR** via muscat — treating each donor as the unit of replication, not individual cells.
