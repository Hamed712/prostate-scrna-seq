################################################################################
##  01_load_and_merge.R
##  Load GSE193337 10x Genomics data and merge into one Seurat object
##
##  Input:  Raw GEO download folder (flat, all files in one directory)
##  Output: seurat_combined_raw.rds
################################################################################

rm(list = ls())
library(Seurat)

# ── Set paths ─────────────────────────────────────────────────────────────────
raw_dir  <- "C:/Users/hamed/OneDrive/Desktop/scRNAseq/GSE193337/GSE193337_RAW"
out_dir  <- "C:/Users/hamed/OneDrive/Desktop/scRNAseq"
setwd(out_dir)

# ── Step 1: Reorganize flat GEO download into per-sample subfolders ───────────
# GEO deposits all files flat; Read10X() needs one subfolder per sample
# containing barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz

all_files    <- list.files(raw_dir, full.names = TRUE)
sample_names <- unique(gsub("_(barcodes|features|matrix).*", "",
                            basename(all_files)))

# Keep only the 8 real 10x samples (ignore non-10x txt.gz files)
# We detect valid samples by checking for all 3 required files
cat("Organizing files into per-sample subfolders...\n")

for (s in sample_names) {
  subdir <- file.path(raw_dir, s)
  dir.create(subdir, showWarnings = FALSE)

  sample_files <- all_files[grepl(paste0("^", s, "_"), basename(all_files))]

  for (f in sample_files) {
    if      (grepl("barcodes", f)) new_name <- file.path(subdir, "barcodes.tsv.gz")
    else if (grepl("features", f)) new_name <- file.path(subdir, "features.tsv.gz")
    else if (grepl("matrix",   f)) new_name <- file.path(subdir, "matrix.mtx.gz")
    else next
    if (!file.exists(new_name)) file.copy(f, new_name)
  }
}

# ── Step 2: Detect valid 10x subfolders ───────────────────────────────────────
folders <- list.dirs(raw_dir, recursive = FALSE)

valid_folders <- folders[sapply(folders, function(d) {
  files        <- list.files(d)
  has_barcodes <- any(grepl("barcodes", files))
  has_features <- any(grepl("features", files))
  has_matrix   <- any(grepl("matrix",   files))
  has_barcodes & has_features & has_matrix
})]

cat("Valid 10x samples found:", length(valid_folders), "\n")
print(basename(valid_folders))

# ── Step 3: Load each sample ──────────────────────────────────────────────────
seurat_list <- lapply(valid_folders, function(dir) {
  cat("Loading:", basename(dir), "\n")
  CreateSeuratObject(
    counts  = Read10X(data.dir = dir),
    project = basename(dir)
  )
})
names(seurat_list) <- basename(valid_folders)

cat("\nCells per sample:\n")
print(sapply(seurat_list, ncol))

# ── Step 4: Merge all samples ─────────────────────────────────────────────────
# add.cell.ids prefixes barcodes with sample name to prevent collisions
seurat_combined <- merge(
  seurat_list[[1]],
  y            = seurat_list[-1],
  add.cell.ids = names(seurat_list)
)

cat("Total cells after merge:", ncol(seurat_combined), "\n")

# ── Step 5: Add group labels ──────────────────────────────────────────────────
# Naming convention: sample ending in "n" = benign, "t" = tumor
seurat_combined$group <- ifelse(
  grepl("n$", seurat_combined$orig.ident), "benign", "tumor"
)

cat("Group distribution:\n")
print(table(seurat_combined$group))

# ── Save ──────────────────────────────────────────────────────────────────────
saveRDS(seurat_combined, file = "seurat_combined_raw.rds")
cat("Saved: seurat_combined_raw.rds\n")
