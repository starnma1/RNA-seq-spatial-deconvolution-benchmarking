# Exploration of the reference scRNA-seq dataset (SingleCellExperiment)
# Purpose: find out which cell types exist, how many cells each has, and whether
#          the data are suitable as a deconvolution reference.
# Run with: Rscript 00_explore_reference.R   (edit the config block first)
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(ggplot2)
})

# ---- 1. Config --------------------------------------------------------------

tumor_data_dir <- "data/ref_transcriptomic_profiles/Skin"

cfg <- list(
  sce_path      = paste0(tumor_data_dir,"/skin_face_counts.rds"),
  label_col     = NULL,   # colData column holding cell type labels; NULL = list candidates
  assay_name    = NULL,   # NULL = "counts" if present, otherwise the first assay
  min_cells_warn = 50,    # warn if a cell type has fewer cells than this
  out_dir       = "output/ref_transcriptomic_profiles"
)

# ---- 2. Load and describe the object ---------------------------------------
sce <- readRDS(cfg$sce_path)
stopifnot(is(sce, "SingleCellExperiment"))

cat("== Dimensions (genes x cells):", dim(sce), "\n")
cat("== Assays:", paste(assayNames(sce), collapse = ", "), "\n")
cat("== Reduced dims:", paste(reducedDimNames(sce), collapse = ", "), "\n")
cat("== Alternative experiments:", paste(altExpNames(sce), collapse = ", "), "\n")
cat("== colData columns:\n"); print(colnames(colData(sce)))
cat("== rowData columns:\n"); print(colnames(rowData(sce)))
cat("== First gene IDs:", paste(head(rownames(sce), 5), collapse = ", "), "\n")

# ---- 3. Which column holds the cell type labels? ---------------------------
# Candidates = character/factor columns with a moderate number of levels
cd <- as.data.frame(colData(sce))
is_cat <- vapply(cd, function(v) is.character(v) || is.factor(v), logical(1))
n_lev  <- vapply(cd[is_cat], function(v) length(unique(v)), integer(1))
cat("\n== Categorical colData columns (name: number of levels):\n")
print(n_lev)

if (is.null(cfg$label_col)) {
  cat("\nSet cfg$label_col to the cell type column and re-run for per-type statistics.\n")
  quit(save = "no")
}
stopifnot(cfg$label_col %in% colnames(cd))
labels <- as.character(cd[[cfg$label_col]])
if (anyNA(labels)) warning(sum(is.na(labels)), " cells have NA labels")

# ---- 4. Count matrix sanity checks -----------------------------------------
assay_name <- if (!is.null(cfg$assay_name)) cfg$assay_name else
  if ("counts" %in% assayNames(sce)) "counts" else assayNames(sce)[1]
X <- assay(sce, assay_name)
cat("\n== Using assay:", assay_name, "\n")

# Raw counts should be non-negative integers; most RCTD/cell2location-type
# methods expect them (log-normalised values would be a problem)
x_sample <- if (methods::is(X, "dgCMatrix")) head(X@x, 1e5) else head(as.vector(X), 1e5)
cat("   all non-negative:", all(x_sample >= 0),
    "| all integer-valued:", all(x_sample == round(x_sample)), "\n")
cat("   sparsity (fraction of zeros):",
    round(1 - Matrix::nnzero(X) / prod(dim(X)), 3), "\n")

# ---- 5. Per-cell-type statistics -------------------------------------------
lib_size  <- Matrix::colSums(X)
n_genes   <- Matrix::colSums(X > 0)

stats <- do.call(rbind, lapply(split(seq_along(labels), labels), function(i) {
  data.frame(n_cells         = length(i),
             median_counts   = median(lib_size[i]),
             median_genes    = median(n_genes[i]))
}))
stats$cell_type <- rownames(stats)
stats$fraction  <- round(stats$n_cells / sum(stats$n_cells), 4)
stats <- stats[order(-stats$n_cells), c("cell_type", "n_cells", "fraction",
                                        "median_counts", "median_genes")]
rownames(stats) <- NULL
cat("\n== Cell types (sorted by abundance):\n"); print(stats)

low <- stats$cell_type[stats$n_cells < cfg$min_cells_warn]
if (length(low)) cat("\nWARNING: few cells (<", cfg$min_cells_warn, ") for: ",
                     paste(low, collapse = ", "), "\n", sep = "")

# ---- 6. Other metadata that may confound the reference ----------------------
# e.g. patient / sample / batch columns; show how labels distribute over them
for (col in setdiff(names(n_lev)[n_lev <= 30], cfg$label_col)) {
  cat("\n== ", cfg$label_col, " x ", col, "\n", sep = "")
  print(table(labels, cd[[col]]))
}

# ---- 7. Outputs -------------------------------------------------------------
write.csv(stats, file.path(cfg$out_dir, "cell_type_stats.csv"), row.names = FALSE)

p <- ggplot(stats, aes(reorder(cell_type, n_cells), n_cells)) +
  geom_col() + coord_flip() +
  labs(x = NULL, y = "number of cells", title = "Reference: cells per cell type") +
  theme_minimal(base_size = 11)
ggsave(file.path(cfg$out_dir, "cells_per_type.png"), p, width = 6, height = 4, dpi = 150)
cat("\nSaved stats and plot to", cfg$out_dir, "\n")

