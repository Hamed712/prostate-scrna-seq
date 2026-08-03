################################################################################
##  11_visualization.R
##  Publication-quality plots: UMAP, violin, dot, and feature plots
##
##  Input:  seurat_annotated.rds, seurat_epithelial_subclustered.rds
##  Output: Plots (save manually or add ggsave() calls as needed)
##
##  Sections:
##    A. Whole-dataset UMAP plots
##    B. Gene of interest: TIAM1
##    C. Epithelial sub-cluster plots
##    D. Cell type composition barplot
################################################################################

rm(list = ls())
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load objects ──────────────────────────────────────────────────────────────
scobj     <- readRDS("seurat_annotated.rds")
scobj_epi <- readRDS("seurat_epithelial_subclustered.rds")

# Set cell type as active identity
Idents(scobj)     <- "main_anno"
Idents(scobj_epi) <- "epi_subtype"

# ══ A. WHOLE-DATASET UMAP PLOTS ══════════════════════════════════════════════

# Annotated cell types
DimPlot(scobj,
  reduction = "umap",
  label     = TRUE,
  repel     = TRUE,
  pt.size   = 0.3) +
  ggtitle("Prostate TME — annotated cell types (GSE193337)") +
  theme(legend.position = "none")

# Split by tumor vs benign
DimPlot(scobj,
  reduction = "umap",
  split.by  = "group",
  group.by  = "main_anno",
  label     = TRUE,
  repel     = TRUE,
  pt.size   = 0.3) +
  theme(legend.position = "none") +
  ggtitle("Cell types: benign vs tumor")

# Colored by sample (batch correction validation)
DimPlot(scobj,
  reduction = "umap",
  group.by  = "orig.ident",
  pt.size   = 0.3) +
  ggtitle("Colored by sample — Harmony batch correction")

# ══ B. TIAM1 EXPRESSION ══════════════════════════════════════════════════════

# TIAM1 on whole-dataset UMAP split by group
FeaturePlot(scobj,
  features  = "TIAM1",
  reduction = "umap",
  split.by  = "group",
  pt.size   = 0.3,
  cols      = c("lightgrey", "red"),
  label     = TRUE,
  repel     = TRUE)

# TIAM1 violin per cell type
VlnPlot(scobj,
  features = "TIAM1",
  group.by = "main_anno",
  split.by = "group",
  pt.size  = 0) +
  ggtitle("TIAM1 expression per cell type: benign vs tumor") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ══ C. EPITHELIAL SUB-CLUSTER PLOTS ══════════════════════════════════════════

# Annotated epithelial subtypes
DimPlot(scobj_epi,
  reduction = "umap_epi",
  label     = TRUE,
  repel     = TRUE,
  pt.size   = 0.3) +
  ggtitle("Epithelial subtypes") +
  theme(legend.position = "none")

# Tumor vs benign in epithelial UMAP
DimPlot(scobj_epi,
  reduction = "umap_epi",
  group.by  = "group",
  pt.size   = 0.5) +
  ggtitle("Epithelial cells: tumor vs benign\nCluster 2 (Malignant_luminal) = tumor-only")

# TIAM1 in epithelial sub-clusters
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

# Malignant marker validation DotPlot
malignant_markers <- c(
  "KLK3","KLK2","AR","NKX3-1",
  "ACPP","MSMB","FOLH1",
  "SCGB3A1","PIGR","MMP7",
  "KRT5","KRT14","TP63","KRT17",
  "MKI67","TOP2A",
  "AMACR","ERG","EZH2",
  "TIAM1"
)

DotPlot(scobj_epi,
  features = malignant_markers,
  group.by = "epi_subtype") +
  RotatedAxis() +
  ggtitle("Epithelial subtype marker validation")

# ══ D. CELL TYPE COMPOSITION ══════════════════════════════════════════════════

comp_df <- scobj@meta.data %>%
  group_by(orig.ident, main_anno, group) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(pct = n / sum(n) * 100)

ggplot(comp_df, aes(x = orig.ident, y = pct, fill = main_anno)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ group, scales = "free_x") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Cell type composition per sample",
       x = "Sample", y = "Percentage (%)", fill = "Cell type")
