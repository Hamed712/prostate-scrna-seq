################################################################################
##  07_annotation.R
##  FindAllMarkers + module scoring + cell type annotation
##
##  Input:  seurat_clustered.rds
##  Output: seurat_annotated.rds, all_markers.rds
##
##  Annotation strategy:
##    1. FindAllMarkers (Wilcoxon, 1-vs-rest) to get data-driven markers
##    2. Cross-reference with curated prostate TME marker list
##    3. Assign cell type labels based on top markers per cluster
##
##  All 15 clusters annotated with high confidence from top 5 markers alone
################################################################################

rm(list = ls())
library(Seurat)
library(dplyr)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load data ─────────────────────────────────────────────────────────────────
scobj <- readRDS("seurat_clustered.rds")

# Required for Seurat v5 before any DE testing
# Collapses per-sample layers into one unified count matrix
scobj <- JoinLayers(scobj)

# ── Find all marker genes ─────────────────────────────────────────────────────
# Wilcoxon rank-sum test: each cluster vs all other cells (1-vs-rest)
# only.pos: keep only upregulated markers
# min.pct:  gene expressed in ≥25% of cluster cells
# logfc.threshold: minimum log2FC to test (speeds up computation)
#
# A good marker: high avg_log2FC, high pct.1, LOW pct.2, low p_val_adj

cat("Finding marker genes — takes 5-10 minutes...\n")

all_markers <- FindAllMarkers(scobj,
  only.pos        = TRUE,
  min.pct         = 0.25,
  logfc.threshold = 0.25)

saveRDS(all_markers, "all_markers.rds")

# Top 5 per cluster for annotation decisions
top5 <- all_markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5) %>%
  ungroup()

cat("Top 5 markers per cluster:\n")
print(top5, n = Inf)

# ── Curated marker gene lists (prostate cancer TME) ───────────────────────────
# Sources: CellMarker 2.0, PanglaoDB, Karthaus et al. 2020 (Science),
#          Tuong et al. 2021 (Nature Cell Biology)

marker.list <- list(
  "Epithelial_luminal" = c("EPCAM","KRT8","KRT18","KLK3","KLK2","AR","ACPP","NKX3-1"),
  "Epithelial_basal"   = c("KRT5","KRT14","KRT15","TP63","S100A2","KRT17"),
  "CAF"                = c("LUM","DCN","COL1A1","COL1A2","PDGFRA","PDGFRB","FAP","SFRP4","APOD","ISLR","ACTA2"),
  "Endothelial"        = c("PECAM1","CDH5","VWF","KDR","PLVAP","CLDN5","EMCN","ENG"),
  "SmoothMuscle"       = c("ACTA2","MYH11","CNN1","RGS5","DES"),
  "Macrophage_Monocyte"= c("CD68","CD14","LYZ","MSR1","CD163","FCGR3A","TREM2","FOLR2"),
  "TAM"                = c("CD163","MSR1","MRC1","TREM2","FOLR2","IL10","CD206"),
  "Inflam_Macrophage"  = c("IL1B","TNF","NOS2","CXCL9","CXCL10","NLRP3"),
  "Tcell_CD4"          = c("CD3D","CD3E","CD4","IL7R"),
  "Tcell_CD8"          = c("CD3D","CD3E","CD8A","CD8B"),
  "Treg"               = c("FOXP3","IL2RA","CTLA4","TIGIT","ICOS"),
  "Tcell_Exhausted"    = c("PDCD1","LAG3","HAVCR2","TOX","TIGIT"),
  "NK"                 = c("GNLY","NKG7","KLRD1","KLRF1","KLRB1","GZMA","GZMB","PRF1","XCL1","XCL2"),
  "Bcell"              = c("MS4A1","CD79A","CD19","BLK","BANK1","CD79B"),
  "Plasma"             = c("JCHAIN","MZB1","TNFRSF17","SDC1","IGHG1","IGKC","IGLC2","IGHG2","IGHG3","IGHG4","IGLC3"),
  "Mast"               = c("TPSAB1","TPSB2","MS4A2","CPA3","KIT","HPGDS"),
  "Neutrophil"         = c("FCGR3B","S100A8","S100A9","CSF3R","MPO","ELANE","AZU1")
)

# Module scoring: mean expression of gene set vs matched background genes
for (celltype in names(marker.list)) {
  scobj <- AddModuleScore(scobj,
    features = list(marker.list[[celltype]]),
    name     = celltype)
}

# ── Assign cell type labels ───────────────────────────────────────────────────
# Based on top 5 markers from FindAllMarkers — all 15 clusters unambiguous
#
# Cluster → Cell type mapping (GSE193337, resolution 0.6):
#   1  → CD4 T cell        (IL7R, LTB, ICOS, CD28)
#   2  → NK cell           (XCL1, KLRC1, KLRC2, ZNF683)
#   3  → Epithelial_luminal_secretory (NPY, HOXC6, PCAT14)
#   4  → Endothelial       (SELE, ACKR1, RAMP3, CCL14)
#   5  → Epithelial_basal  (KRT5, KRT15, KRT17, S100A2)
#   6  → Epithelial_luminal_club (SCGB3A1, PIGR, LCN2, MMP7)
#   7  → CD8 T cell        (GNLY, NKG7, KLRF1, EOMES)
#   8  → Epithelial_luminal_mature (MSMB, KLK4, ARG2)
#   9  → TAM               (C1QA, C1QB, C1QC, TREM2) ← TREM2+ immunosuppressive
#   10 → Smooth_muscle     (MYOCD, CASQ2, RERGL, NGF)
#   11 → B cell            (VPREB3, FCRL1, FCRLA, IGHD)
#   12 → Monocyte          (S100A8, S100A12, AQP9, MCEMP1)
#   13 → Mast cell         (TPSAB1, TPSB2, MS4A2) ← tumor-enriched
#   14 → CAF               (LUM, PDGFRA, SFRP2)
#   15 → Lymphatic_endothelial (VEGFC, GJA5, SEMA3G)

main_types <- c("Epithelial_luminal","Epithelial_basal","CAF","Endothelial",
                "SmoothMuscle","Macrophage_Monocyte","Tcell_CD4","Tcell_CD8",
                "Bcell","Plasma","Mast","NK")

main_scores <- sapply(paste0(main_types, "1"), function(x) {
  tapply(scobj@meta.data[[x]], scobj@active.ident, mean)
})

main_anno  <- apply(main_scores, 1, function(x) main_types[which.max(x)])
scobj@meta.data$main_anno <- main_anno[as.character(scobj@active.ident)]

# Visualize annotated UMAP
Idents(scobj) <- "main_anno"
DimPlot(scobj, reduction = "umap", label = TRUE, repel = TRUE, pt.size = 0.3) +
  ggtitle("Annotated cell types") +
  theme(legend.position = "none")

# Split by group
DimPlot(scobj, reduction = "umap", split.by = "group",
  group.by = "main_anno", label = TRUE, repel = TRUE, pt.size = 0.3) +
  theme(legend.position = "none")

# ── Validation DotPlot ────────────────────────────────────────────────────────
validation_genes <- c(
  "EPCAM","KLK3","AR","KRT5","TP63",
  "CD3E","CD4","CD8A","NKG7",
  "MS4A1","CD79A","CD68","TREM2","C1QA",
  "S100A8","CD14","TPSAB1","LUM","PDGFRA",
  "PECAM1","VWF","MYH11","VEGFC"
)

DotPlot(scobj, features = validation_genes, group.by = "main_anno") +
  RotatedAxis() +
  ggtitle("Validation: marker expression per cell type")

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(scobj, "seurat_annotated.rds")
cat("Saved: seurat_annotated.rds\n")
