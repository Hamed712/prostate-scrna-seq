################################################################################
##  02_quality_control.R
##  Adaptive per-sample QC filtering + scDblFinder doublet detection
##
##  Input:  seurat_combined_raw.rds
##  Output: seurat_qc_nodbl.rds
##
##  QC strategy:
##    - Adaptive MAD-based thresholds per sample (not fixed cutoffs)
##    - Mitochondrial cap at 25% (prostate tissue is not intrinsically high-mito)
##    - scDblFinder run per sample (doublets only form within one droplet)
##
##  Results: 39,516 raw → 25,373 after QC → 23,820 after doublet removal
################################################################################

rm(list = ls())
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load data ─────────────────────────────────────────────────────────────────
scobj <- readRDS("seurat_combined_raw.rds")
cat("Loaded:", ncol(scobj), "cells\n")

# ── Calculate QC metrics ──────────────────────────────────────────────────────
# Human mitochondrial genes: "^MT-"  (mouse: "^mt-")
scobj[["percent.mt"]]   <- PercentageFeatureSet(scobj, pattern = "^MT-")
scobj[["percent.ribo"]] <- PercentageFeatureSet(scobj, pattern = "^RPS|^RPL")

# ── Visualize before filtering ────────────────────────────────────────────────
VlnPlot(scobj,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
  ncol     = 4, pt.size = 0, group.by = "orig.ident")

FeatureScatter(scobj, feature1 = "nCount_RNA", feature2 = "percent.mt",
  group.by = "orig.ident", pt.size = 0.1) +
  geom_hline(yintercept = 25, linetype = "dashed", color = "red")

# ── Adaptive QC thresholds ────────────────────────────────────────────────────
# median ± 3×MAD per sample — adapts to each sample's own distribution
# This is more principled than fixed thresholds copied from tutorials

compute_adaptive_thresholds <- function(values, n_mad = 3) {
  med     <- median(values)
  mad_val <- mad(values)
  list(lower = med - n_mad * mad_val,
       upper = med + n_mad * mad_val)
}

samples  <- unique(scobj$orig.ident)
qc_pass  <- rep(TRUE, ncol(scobj))

for (s in samples) {
  idx      <- scobj$orig.ident == s
  thr_feat <- compute_adaptive_thresholds(scobj$nFeature_RNA[idx])
  thr_mt   <- compute_adaptive_thresholds(scobj$percent.mt[idx])

  qc_pass[idx] <- (
    scobj$nFeature_RNA[idx] > max(200, thr_feat$lower) &
    scobj$nFeature_RNA[idx] < thr_feat$upper            &
    scobj$percent.mt[idx]   < min(25, thr_mt$upper)     # 25% mito cap
  )
}

scobj$qc_pass <- qc_pass
cat("Cells passing QC:", sum(qc_pass), "/", ncol(scobj), "\n")

scobj <- subset(scobj, qc_pass == TRUE)
cat("Cells after QC filter:", ncol(scobj), "\n")

# ── Doublet detection with scDblFinder ───────────────────────────────────────
# Run per sample — doublets only form within one droplet
# Expected rate: ~0.8% per 1,000 cells recovered

set.seed(42)

doublet_results <- lapply(unique(scobj$orig.ident), function(s) {
  cells_s <- colnames(scobj)[scobj$orig.ident == s]
  scobj_s <- scobj[, cells_s]
  sce_s   <- as.SingleCellExperiment(scobj_s)
  sce_s   <- scDblFinder(sce_s, dbr = NULL, nfeatures = 500)

  data.frame(
    cell      = colnames(sce_s),
    dbl_score = sce_s$scDblFinder.score,
    dbl_class = sce_s$scDblFinder.class,
    row.names = colnames(sce_s)
  )
})

doublet_df      <- do.call(rbind, doublet_results)
scobj$dbl_score <- doublet_df[colnames(scobj), "dbl_score"]
scobj$dbl_class <- doublet_df[colnames(scobj), "dbl_class"]

cat("Doublets per sample:\n")
print(table(scobj$orig.ident, scobj$dbl_class))

# Visualize doublet scores
VlnPlot(scobj, features = "dbl_score", group.by = "orig.ident", pt.size = 0) +
  ggtitle("Doublet score by sample (higher = more doublet-like)")

# ── Remove doublets ───────────────────────────────────────────────────────────
cat("Before doublet removal:", ncol(scobj), "\n")
scobj <- subset(scobj, dbl_class == "singlet")
cat("After doublet removal:", ncol(scobj), "\n")

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(scobj, "seurat_qc_nodbl.rds")
cat("Saved: seurat_qc_nodbl.rds\n")
