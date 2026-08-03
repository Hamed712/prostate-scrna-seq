################################################################################
##  04_cell_cycle.R
##  Cell cycle scoring and decision on regression
##
##  Input:  seurat_scaled.rds
##  Output: seurat_scaled.rds (same file, cell cycle scores added to metadata)
##
##  Result for GSE193337:
##    Cell cycle does NOT drive PCA structure — all three phases (G1/S/G2M)
##    mix freely across all PCA arms. No regression needed.
##    This is consistent with the low-proliferation nature of the prostate
##    tumors in this cohort.
################################################################################

rm(list = ls())
library(Seurat)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load data ─────────────────────────────────────────────────────────────────
scobj <- readRDS("seurat_scaled.rds")

# ── Score cell cycle ──────────────────────────────────────────────────────────
# Seurat built-in gene lists from Tirosh et al. 2016
# s.genes: S-phase (DNA synthesis)
# g2m.genes: G2/M-phase (cell division)
# Warnings about MLF1IP, FAM64A, HN1 are harmless — renamed genes not in dataset

s.genes   <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

scobj <- CellCycleScoring(scobj,
  s.features   = s.genes,
  g2m.features = g2m.genes,
  set.ident    = FALSE)

cat("Cell cycle phase distribution:\n")
print(table(scobj$Phase))

# ── Quick PCA to check cell cycle effect ──────────────────────────────────────
scobj_tmp <- RunPCA(scobj,
  features = VariableFeatures(scobj),
  npcs     = 20, verbose = FALSE)

# If phases separate in PCA → regression needed
# If phases mix freely → no regression needed (our case)
DimPlot(scobj_tmp, reduction = "pca", group.by = "Phase") +
  ggtitle("PCA by cell cycle phase\nFree mixing = no regression needed")

VlnPlot(scobj_tmp,
  features = c("S.Score", "G2M.Score"),
  group.by = "orig.ident", pt.size = 0) +
  ggtitle("Cell cycle scores per sample — all near zero = no effect")

rm(scobj_tmp)

# ── Decision: NO regression for GSE193337 ────────────────────────────────────
# Phases mix freely across all PCA arms (verified by visual inspection)
# Proliferating cells are rare and evenly distributed across all cell types
# Regressing out cell cycle would remove biologically meaningful signal
cat("Cell cycle regression: NOT applied (phases mix freely in PCA)\n")

# ── Save with cell cycle scores in metadata ───────────────────────────────────
saveRDS(scobj, "seurat_scaled.rds")
cat("Saved: seurat_scaled.rds (cell cycle scores added)\n")
