################################################################################
##  03_normalization.R
##  Log-normalization, highly variable gene selection, and scaling
##
##  Input:  seurat_qc_nodbl.rds
##  Output: seurat_scaled.rds
##
##  Notes:
##    - CP10k normalization + log1p transformation
##    - 2,000 HVGs selected by VST method
##    - All genes scaled (not just HVGs) for downstream visualization
################################################################################

rm(list = ls())
library(Seurat)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load data ─────────────────────────────────────────────────────────────────
scobj <- readRDS("seurat_qc_nodbl.rds")
cat("Loaded:", ncol(scobj), "cells\n")

# ── Log-normalization ─────────────────────────────────────────────────────────
# Divides each cell's counts by total UMI × 10,000, then log1p transforms
# Removes sequencing-depth bias between cells
scobj <- NormalizeData(scobj,
  normalization.method = "LogNormalize",
  scale.factor         = 1e4)

# ── Highly variable gene selection ───────────────────────────────────────────
# VST method: fits mean-variance trend, selects genes above the trend
# 2,000 HVGs captures all major cell types in this TME dataset
scobj <- FindVariableFeatures(scobj,
  selection.method = "vst",
  nfeatures        = 2000)

# Inspect top 20 HVGs — should reflect known prostate tissue biology
top20 <- head(VariableFeatures(scobj), 20)
cat("Top 20 highly variable genes:\n")
print(top20)
# Expected: MSMB, ACPP, RGS5, KRT17, S100A8/9, LYZ, C1QA/B/C etc.

# ── Scale data ────────────────────────────────────────────────────────────────
# Z-score per gene: mean=0, SD=1 across all cells
# Scale all genes (not just HVGs) so DotPlot/heatmap work for any gene
cat("Scaling data — takes 3-6 minutes on a laptop...\n")
scobj <- ScaleData(scobj, features = rownames(scobj))
cat("Scaling complete.\n")

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(scobj, "seurat_scaled.rds")
cat("Saved: seurat_scaled.rds\n")
