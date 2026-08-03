################################################################################
##  05_dimensionality.R
##  PCA → Harmony batch correction → UMAP
##
##  Input:  seurat_scaled.rds
##  Output: seurat_umap.rds
##
##  Parameters:
##    PCA:     50 PCs computed, 25 used downstream (elbow at ~PC20-25)
##    Harmony: batch = orig.ident (each sample treated as separate batch)
##    UMAP:    dims = 1:25 harmony PCs, seed = 42
##
##  Key PC loadings (biological validation):
##    PC1: T/NK cells vs endothelial/stromal
##    PC2: Luminal epithelial (KLK3, AR, NKX3-1) vs immune
##    PC3: Endothelial (VWF, PECAM1) vs smooth muscle (ACTA2, MYH11)
##    PC4: T cells (CD8A, GZMA) vs macrophages (LYZ, CD68)
##    PC5: Mature luminal vs basal/club epithelial
################################################################################

rm(list = ls())
library(Seurat)
library(harmony)
library(SeuratWrappers)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load data ─────────────────────────────────────────────────────────────────
scobj <- readRDS("seurat_scaled.rds")
cat("Loaded:", ncol(scobj), "cells\n")

# ── PCA ───────────────────────────────────────────────────────────────────────
# Compute 50 PCs — inspect elbow plot to decide how many to use downstream
scobj <- RunPCA(scobj,
  features       = VariableFeatures(object = scobj),
  npcs           = 50,
  reduction.name = "pca")

# Elbow plot: variance explained per PC
# For GSE193337: elbow at ~PC20, using 25 PCs for safety margin
ElbowPlot(scobj, ndims = 50) +
  ggtitle("Elbow plot — variance explained per PC")

# PC gene loadings (biological validation)
VizDimLoadings(scobj, dims = 1:4, reduction = "pca")

# ── Harmony batch correction ──────────────────────────────────────────────────
# Iteratively aligns PCA coordinates across samples while preserving biology
# group.by.vars = "orig.ident": each of 8 samples treated as a batch
# IMPORTANT: Do NOT use harmony PCs for differential expression testing
#            Always use normalized count data for DE

scobj <- RunHarmony(scobj,
  reduction        = "pca",
  group.by.vars    = "orig.ident",
  reduction.save   = "harmony",
  plot_convergence = TRUE)

# Verify: samples should mix in harmony space
DimPlot(scobj, reduction = "harmony", group.by = "orig.ident") +
  ggtitle("Harmony embedding — samples should overlap")

# ── UMAP ──────────────────────────────────────────────────────────────────────
# 2D projection of harmony PCs preserving local neighborhood structure
# dims = 1:25 based on elbow plot inspection
# seed.use = 42 for reproducibility

scobj <- RunUMAP(scobj,
  reduction      = "harmony",
  dims           = 1:25,
  reduction.name = "umap",
  seed.use       = 42)

# Quick visualization
DimPlot(scobj, reduction = "umap", group.by = "orig.ident", pt.size = 0.3) +
  ggtitle("UMAP by sample — check mixing")

DimPlot(scobj, reduction = "umap", group.by = "group", pt.size = 0.3) +
  ggtitle("UMAP by group (tumor vs benign)")

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(scobj, "seurat_umap.rds")
cat("Saved: seurat_umap.rds\n")
