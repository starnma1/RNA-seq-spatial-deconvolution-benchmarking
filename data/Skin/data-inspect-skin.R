# =============================================================================
# 01_load_skin.R
# Load the Ganier et al. 2024 skin scRNA-seq atlas ("BCC and Normal (all)"),
# keep healthy face skin only, recover raw counts from the log-normalized
# matrix, and save as .rds. After this script, the h5ad file is not needed.
# =============================================================================

library(zellkonverter)
library(SingleCellExperiment)
library(Matrix)

in_file  <- "data/Skin/bcc_and_normal-CG_portal_fat.h5ad"   # adjust to your file name
out_file <- "data/Skin/skin_face_counts.rds"

# reader = "R" avoids starting Python and is usually faster for big files
sce <- readH5AD(in_file, reader = "R")
cat("Full dataset, genes x cells:", dim(sce), "\n")

# Strip "X00_" style prefixes from metadata column names, if present
colnames(colData(sce)) <- sub("^X(\\d+_)?", "", colnames(colData(sce)))
print(colnames(colData(sce)))

# -----------------------------------------------------------------------------
# 1. Keep healthy face skin only (group: "face", "body", "BCCface")
# -----------------------------------------------------------------------------
print(table(sce$group))
sce <- sce[, sce$group == "face"]
cat("Healthy face cells:", ncol(sce), "\n")

# Drop cell types that are not skin (cartilage, skeletal muscle)
drop_types <- c("Chondrocytes", "Skeletal muscle cells")
sce <- sce[, !(sce$celltypes %in% drop_types)]
sce$celltypes <- droplevels(factor(sce$celltypes))
cat("After dropping non-skin types:", ncol(sce), "cells\n")

# Remove empty sample levels left over from the BCC/body samples.
# The 14 face samples are treated as 14 donors (one sample per donor).
sce$sample <- droplevels(factor(sce$sample))
print(table(sce$sample))

# -----------------------------------------------------------------------------
# 2. Recover raw counts (data is log-normalized)
# -----------------------------------------------------------------------------
m <- as(assay(sce, "X"), "CsparseMatrix")

# How far a matrix is from whole numbers (0 = perfect)
max_dev <- function(x) max(abs(x@x - round(x@x)))

if (all(m@x == round(m@x))) {
  cat("Matrix already holds raw counts\n")
  counts <- m
} else {
  expd <- m
  expd@x <- expm1(expd@x)                      # undo log(1 + x)
  
  # Attempt A: Seurat default, count / nCount_RNA * 10,000
  counts <- expd %*% Diagonal(x = sce$nCount_RNA / 1e4)
  dimnames(counts) <- dimnames(m)
  cat("Attempt A (scale factor 1e4), max deviation:", max_dev(counts), "\n")
  
  # Attempt B: smallest non-zero value in each cell is a count of 1
  if (max_dev(counts) > 0.01) {
    cat("Attempt A failed, trying per-cell rescaling...\n")
    cell_min <- sapply(seq_len(ncol(expd)), function(j) {
      v <- expd@x[(expd@p[j] + 1):expd@p[j + 1]]
      if (length(v) == 0) NA else min(v)
    })
    counts <- expd %*% Diagonal(x = 1 / cell_min)
    dimnames(counts) <- dimnames(m)
    cat("Attempt B, max deviation:", max_dev(counts), "\n")
  }
  
  if (max_dev(counts) > 0.01) {
    stop("Could not recover integer counts. The data may use a different ",
         "normalization (e.g. SCTransform). Raw counts are on ArrayExpress.")
  }
  
  counts@x <- round(counts@x)
  counts <- drop0(counts)
}

cat("Recovered totals vs nCount_RNA (first cells):\n")
print(head(cbind(recovered = colSums(counts), nCount_RNA = sce$nCount_RNA)))

# -----------------------------------------------------------------------------
# 3. Overview for planning the donor split
# -----------------------------------------------------------------------------
cat("\nCells per sample:\n");    print(table(sce$sample))
cat("\nCells per cell type:\n"); print(table(sce$celltypes))
cat("\nSample x cell type:\n");  print(table(sce$sample, sce$celltypes))

# -----------------------------------------------------------------------------
# 4. Save: raw counts + metadata only, as .rds
# -----------------------------------------------------------------------------
sce_out <- SingleCellExperiment(
  assays  = list(counts = counts),
  colData = colData(sce)
)
saveRDS(sce_out, out_file)
cat("Saved", ncol(sce_out), "cells to", out_file, "\n")

# Later scripts load it with:
# sce <- readRDS("data/Skin/skin_face_counts.rds")