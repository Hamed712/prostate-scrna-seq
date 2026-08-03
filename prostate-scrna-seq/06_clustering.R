################################################################################
##  06_clustering.R
##  KNN graph construction and Leiden clustering with resolution sweep
##
##  Input:  seurat_umap.rds
##  Output: seurat_clustered.rds
##
##  Parameters:
##    k.param    = 20 neighbors
##    dims       = 1:25 harmony PCs
##    algorithm  = 4 (Leiden — preferred over Louvain)
##    resolution = 0.6 (selected after clustree inspection)
##    Result     = 15 clusters
##
##  Why Leiden over Louvain:
##    Leiden (2019) guarantees internally well-connected clusters.
##    Louvain can produce disconnected subgraphs — a subtle but real bug.
################################################################################

rm(list = ls())
library(Seurat)
library(clustree)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load data ─────────────────────────────────────────────────────────────────
scobj <- readRDS("seurat_umap.rds")
cat("Loaded:", ncol(scobj), "cells\n")

# ── Build KNN graph ───────────────────────────────────────────────────────────
# k=20 neighbors in harmony PC space
# Same graph used by UMAP (already run) and Leiden clustering
scobj <- FindNeighbors(scobj,
  reduction = "harmony",
  dims      = 1:25,
  k.param   = 20)

# ── Leiden clustering — resolution sweep ──────────────────────────────────────
# Sweep resolution 0.2 to 1.2 — results stored as columns in metadata
# algorithm = 4 → Leiden
scobj <- FindClusters(scobj,
  resolution = seq(0.2, 1.2, 0.1),
  algorithm  = 4)

# ── Clustree: visualize cluster stability ─────────────────────────────────────
# Thick arrows = stable clusters; thin/crossing = over-splitting
# For GSE193337: stable up to ~0.7, instability begins at 0.8+
clustree(scobj, prefix = "RNA_snn_res.") +
  ggtitle("Clustree — resolution 0.6 selected (stable, biologically meaningful)")

# ── Set final resolution ──────────────────────────────────────────────────────
chosen_resolution <- 0.6

scobj@meta.data$seurat_clusters <- scobj@meta.data[[
  paste0("RNA_snn_res.", chosen_resolution)
]]
Idents(scobj) <- "seurat_clusters"

cat("Clusters at resolution", chosen_resolution, ":", nlevels(scobj), "\n")

# Visualize
DimPlot(scobj, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 0.3) +
  ggtitle(paste("Leiden clusters, resolution =", chosen_resolution))

DimPlot(scobj, reduction = "umap", group.by = "orig.ident") +
  ggtitle("Colored by sample — batch correction validation")

DimPlot(scobj, reduction = "umap", group.by = "group") +
  ggtitle("Colored by group (tumor vs benign)")

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(scobj, "seurat_clustered.rds")
cat("Saved: seurat_clustered.rds\n")
