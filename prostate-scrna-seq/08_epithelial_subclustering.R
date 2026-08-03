################################################################################
##  08_epithelial_subclustering.R
##  Two-pass epithelial sub-clustering to identify malignant cells
##
##  Input:  seurat_annotated.rds
##  Output: seurat_epithelial_subclustered.rds
##
##  Strategy (two-pass clustering):
##    The whole-dataset PCA is dominated by major cell type differences.
##    Subsetting epithelial cells and re-running PCA reveals subtypes
##    invisible at the whole-dataset scale (malignant vs normal luminal,
##    club cells, proliferating basal, etc.)
##
##  Key finding:
##    Cluster 2 = Malignant luminal epithelial
##      - Expresses AMACR and ERG (canonical malignant markers)
##      - Nearly exclusively from tumor samples
##      - Distinct from normal luminal clusters (4, 6) in UMAP space
################################################################################

rm(list = ls())
library(Seurat)
library(harmony)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load annotated object ─────────────────────────────────────────────────────
scobj <- readRDS("seurat_annotated.rds")
cat("Loaded:", ncol(scobj), "cells\n")

# ── Subset epithelial cells ───────────────────────────────────────────────────
scobj_epi <- subset(scobj,
  main_anno %in% c("Epithelial_luminal", "Epithelial_basal"))

cat("Epithelial cells for sub-clustering:", ncol(scobj_epi), "\n")
print(table(scobj_epi$main_anno))

# ── Re-run full pipeline on epithelial subset ─────────────────────────────────
# Re-normalization: removes any cross-compartment normalization artifacts
# Re-PCA: now finds axes of variation WITHIN epithelium, not between cell types
# 25 PCs sufficient for ~4 expected subtypes in 7,543 cells

scobj_epi <- NormalizeData(scobj_epi)
scobj_epi <- FindVariableFeatures(scobj_epi, nfeatures = 2000)
scobj_epi <- ScaleData(scobj_epi, features = rownames(scobj_epi))
scobj_epi <- RunPCA(scobj_epi,
  features = VariableFeatures(scobj_epi), npcs = 25)

# Key PC loadings for epithelial subset:
#   PC1: mature luminal (NPY, FOLH1, ERG) vs basal/club (KRT5, KRT17)
#   PC2: secretory luminal (MSMB, KLK4) vs another epithelial state
#   PC3: basal (KRT5, KRT14) vs club/luminal progenitor (PIGR, SCGB3A1)

# Batch correct within epithelial subset
scobj_epi <- RunHarmony(scobj_epi,
  reduction      = "pca",
  group.by.vars  = "orig.ident",
  reduction.save = "harmony_epi")

scobj_epi <- RunUMAP(scobj_epi,
  reduction      = "harmony_epi",
  dims           = 1:20,
  reduction.name = "umap_epi",
  seed.use       = 42)

scobj_epi <- FindNeighbors(scobj_epi,
  reduction = "harmony_epi", dims = 1:20)

scobj_epi <- FindClusters(scobj_epi,
  resolution = 0.4, algorithm = 4)

scobj_epi <- JoinLayers(scobj_epi)

cat("Epithelial sub-clusters found:", nlevels(scobj_epi), "\n")

# ── Visualize ─────────────────────────────────────────────────────────────────
DimPlot(scobj_epi, reduction = "umap_epi",
  label = TRUE, repel = TRUE) +
  ggtitle("Epithelial sub-clusters")

DimPlot(scobj_epi, reduction = "umap_epi",
  group.by = "group", pt.size = 0.5) +
  ggtitle("Epithelial: tumor vs benign\ntumor-enriched clusters = candidate malignant")

# ── Marker DotPlot ────────────────────────────────────────────────────────────
epi_markers <- c(
  "KLK3","KLK2","AR","NKX3-1",        # mature luminal / secretory
  "ACPP","MSMB","FOLH1",              # luminal secretory (PSA pathway)
  "SCGB3A1","PIGR","MMP7",            # club / hillock cells
  "KRT5","KRT14","TP63","KRT17",      # basal layer
  "MKI67","TOP2A",                    # proliferating
  "AMACR","ERG","EZH2",              # malignant epithelial
  "TIAM1","FOXA2","CHGA","SOX2"       # additional markers of interest
)

DotPlot(scobj_epi,
  features = epi_markers,
  group.by = "seurat_clusters") +
  RotatedAxis() +
  ggtitle("Epithelial subtype markers per cluster")

# ── Assign epithelial subtype labels ──────────────────────────────────────────
# Based on DotPlot + tumor/benign UMAP (GSE193337, resolution 0.4):
#
#   Cluster 2: AMACR+, ERG+, KLK3+, tumor-only → Malignant luminal
#   Cluster 1: KRT5+, KRT14+, KRT17+ → Basal
#   Cluster 3: SCGB3A1+, PIGR+, MMP7+ → Club cells
#   Cluster 4: KLK3+, KLK2+, AR+, FOLH1+ → Normal luminal secretory
#   Cluster 6: KLK3+, MSMB+, ACPP+ (high) → Normal luminal (high secretory)
#   Cluster 8: KRT5+, KRT14+, MKI67+, TOP2A+ → Proliferating basal
#   Others: transitional / low-signal states

epi_labels <- c(
  "1"  = "Basal",
  "2"  = "Malignant_luminal",
  "3"  = "Club_cells",
  "4"  = "Normal_luminal",
  "5"  = "Luminal_progenitor",
  "6"  = "Normal_luminal_high",
  "7"  = "Luminal_transitional",
  "8"  = "Proliferating_basal",
  "9"  = "Ambiguous",
  "10" = "Rare"
)

scobj_epi@meta.data$epi_subtype <- epi_labels[
  as.character(scobj_epi@meta.data$seurat_clusters)
]

Idents(scobj_epi) <- "epi_subtype"

DimPlot(scobj_epi, reduction = "umap_epi",
  label = TRUE, repel = TRUE, pt.size = 0.3) +
  ggtitle("Annotated epithelial subtypes") +
  theme(legend.position = "none")

# ── TIAM1 expression in epithelial subtypes ───────────────────────────────────
FeaturePlot(scobj_epi,
  features  = "TIAM1",
  reduction = "umap_epi",
  split.by  = "group",
  pt.size   = 0.5,
  cols      = c("lightgrey", "red"),
  label     = TRUE,
  repel     = TRUE)

VlnPlot(scobj_epi,
  features = "TIAM1",
  group.by = "epi_subtype",
  split.by = "group",
  pt.size  = 0) +
  ggtitle("TIAM1 per epithelial subtype: benign vs tumor") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(scobj_epi, "seurat_epithelial_subclustered.rds")
cat("Saved: seurat_epithelial_subclustered.rds\n")
