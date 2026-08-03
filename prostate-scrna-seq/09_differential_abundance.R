################################################################################
##  09_differential_abundance.R
##  MiloR differential abundance analysis: tumor vs benign
##
##  Input:  seurat_annotated.rds
##  Output: milo_DA_results.rds
##
##  Why MiloR over simple proportion comparison:
##    - Cluster proportions are compositional (sum to 1) — naive comparison
##      inflates false positives
##    - MiloR tests overlapping "neighbourhoods" of cells with a negative
##      binomial GLM, treating each donor as the unit of replication
##    - This is the current gold standard for differential abundance
##
##  Key finding:
##    Epithelial_luminal neighbourhoods show the greatest logFC spread
##    (−4 to +8), confirming a subset of luminal cells is tumor-specific
##    (malignant epithelial) while others are shared between conditions
##
##  Note: With 4 donors per group, statistical power is limited.
##        Results show biological trends but some may not reach FDR < 0.05.
################################################################################

rm(list = ls())
library(Seurat)
library(miloR)
library(SingleCellExperiment)
library(BiocParallel)
library(dplyr)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load annotated object ─────────────────────────────────────────────────────
scobj <- readRDS("seurat_annotated.rds")
cat("Loaded:", ncol(scobj), "cells\n")

# ── Build Milo object ─────────────────────────────────────────────────────────
milo_obj <- Milo(as.SingleCellExperiment(scobj))

# Build KNN graph (same k as Seurat clustering)
milo_obj <- buildGraph(milo_obj, k = 20, d = 30,
  reduced.dim = "HARMONY")

# Sample neighbourhoods
# prop = 0.1: 10% of cells used as neighbourhood indices
milo_obj <- makeNhoods(milo_obj, prop = 0.1, k = 20, d = 30,
  refined = TRUE, reduced_dims = "HARMONY")

# Check neighbourhood sizes — should be centered 30-100 cells
plotNhoodSizeHist(milo_obj)

# ── Count cells per neighbourhood per sample ───────────────────────────────────
sample_meta <- unique(scobj@meta.data[, c("orig.ident", "group")])
rownames(sample_meta) <- sample_meta$orig.ident

milo_obj <- countCells(milo_obj,
  meta.data = data.frame(colData(milo_obj)),
  samples   = "orig.ident")

# ── Test differential abundance ───────────────────────────────────────────────
milo_design <- sample_meta[colnames(nhoodCounts(milo_obj)), ]
milo_design$group <- factor(milo_design$group, levels = c("benign", "tumor"))

milo_obj <- calcNhoodDistance(milo_obj, d = 30, reduced.dim = "HARMONY")

da_results <- testNhoods(milo_obj,
  design      = ~ group,
  design.df   = milo_design,
  reduced.dim = "HARMONY")

# ── Annotate with cell type ───────────────────────────────────────────────────
# Note: assign to da_results (not milo_obj) — common mistake
da_results <- annotateNhoods(milo_obj, da_results, coldata_col = "main_anno")

cat("Significant neighbourhoods (FDR < 0.05):",
    sum(da_results$SpatialFDR < 0.05), "\n")
cat("Significant neighbourhoods (FDR < 0.1):",
    sum(da_results$SpatialFDR < 0.1), "\n")

# ── Beeswarm plot ─────────────────────────────────────────────────────────────
# Each dot = one neighbourhood
# x-axis: logFC (positive = enriched in tumor)
# Key finding: Epithelial_luminal has widest spread (normal + malignant mixed)

plotDAbeeswarm(da_results, group.by = "main_anno") +
  ggtitle("Differential abundance: tumor vs benign\n+ = enriched in tumor")

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(da_results, "C:/scRNAseq_temp/milo_DA_results.rds")
saveRDS(milo_obj,   "C:/scRNAseq_temp/milo_object.rds")
cat("Saved: milo_DA_results.rds\n")
