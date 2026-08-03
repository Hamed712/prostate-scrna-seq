################################################################################
##  10_pseudobulk_DE.R
##  Pseudobulk differential expression: tumor vs benign per cell type
##
##  Input:  seurat_annotated.rds
##  Output: pseudobulk_DE_significant.csv, pseudobulk_DE_allgenes.csv
##
##  Why pseudobulk (not FindMarkers across conditions):
##    FindMarkers treats every cell as independent — pseudoreplication.
##    Cells from the same donor share all donor-level variation (genetics,
##    age, diet) and are NOT independent observations.
##    Pseudobulk sums counts per cell type per donor, then runs bulk DE
##    (edgeR), correctly treating donors as the unit of replication.
##    Single-cell Wilcoxon p-values can be off by many orders of magnitude.
##
##  Method: edgeR via muscat
##  Design: ~ group (tumor vs benign)
##  Minimum cells: 10 per pseudobulk sample
################################################################################

rm(list = ls())
library(Seurat)
library(muscat)
library(SingleCellExperiment)
library(dplyr)
library(ggplot2)

setwd("C:/Users/hamed/OneDrive/Desktop/scRNAseq")

# ── Load annotated object ─────────────────────────────────────────────────────
scobj <- readRDS("seurat_annotated.rds")
scobj <- JoinLayers(scobj)
cat("Loaded:", ncol(scobj), "cells\n")

# ── Convert to SCE and prepare pseudobulk ────────────────────────────────────
sce <- as.SingleCellExperiment(scobj)

# prepSCE standardizes metadata for muscat
sce <- prepSCE(sce,
  kid  = "main_anno",   # cell type identity
  sid  = "orig.ident",  # sample (donor) ID
  gid  = "group",       # condition: "tumor" or "benign"
  drop = FALSE)

# Aggregate raw counts per cell type per sample (pseudobulk)
pb <- aggregateData(sce,
  assay = "counts",
  fun   = "sum",
  by    = c("cluster_id", "sample_id"))

cat("Pseudobulk object:\n")
print(pb)

# ── Build design matrix ───────────────────────────────────────────────────────
design_matrix <- model.matrix(~ group_id, data = as.data.frame(colData(pb)))
rownames(design_matrix) <- rownames(colData(pb))

cat("Design matrix:\n")
print(design_matrix)

# ── Run pseudobulk DE with edgeR ──────────────────────────────────────────────
# coef = 2: tests "group_idtumor" (tumor vs benign)
# filter = "both": removes lowly expressed genes and samples with too few cells
# min_cells = 10: minimum cells per pseudobulk sample

res <- pbDS(pb,
  design    = design_matrix,
  coef      = 2,
  method    = "edgeR",
  filter    = "both",
  min_cells = 10)

# ── Extract results ───────────────────────────────────────────────────────────
de_results <- lapply(names(res$table), function(ct) {
  df          <- res$table[[ct]][[1]]
  df$cell_type <- ct
  df
})
de_results <- do.call(rbind, de_results)

# Significant DE genes
sig_de <- de_results %>%
  filter(p_adj.loc < 0.05, abs(logFC) > 0.5) %>%
  arrange(cell_type, p_adj.loc)

cat("Significant DE genes (FDR<0.05, |logFC|>0.5) per cell type:\n")
print(table(sig_de$cell_type))

# ── Check gene of interest: TIAM1 ────────────────────────────────────────────
tiam1 <- de_results %>%
  filter(gene == "TIAM1") %>%
  arrange(p_adj.loc)

cat("\nTIAM1 pseudobulk DE results (tumor vs benign):\n")
print(tiam1[, c("cell_type", "logFC", "p_val", "p_adj.loc")])

# ── Save results ──────────────────────────────────────────────────────────────
write.csv(sig_de,     "C:/scRNAseq_temp/pseudobulk_DE_significant.csv", row.names = FALSE)
write.csv(de_results, "C:/scRNAseq_temp/pseudobulk_DE_allgenes.csv",    row.names = FALSE)
cat("Saved DE results.\n")
