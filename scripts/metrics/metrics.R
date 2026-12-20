# =============================================================================
# metrics.R
#
# Compute performance metrics on a deconvolution method's predictions and
# export a 4x2 TSV (metric, value) for the reporting stage.
#
# Input:
#   - Method predictions RDS (runtime_sec, proportions)
#   - Ground-truth RDS (P, coords)
#
# Output:
#   - 4x2 TSV: runtime_sec, global_mae, celltype_mae, spot_jsd
# =============================================================================

# ---- 0. Setup --------------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
})

# ---- 1. Configuration (argument parsing) -----------------------------------
opt <- parse_args(OptionParser(
  option_list = list(
  
    make_option("--method",     default = "CARD"),
    make_option("--dataset",    default = "baseline"),
    make_option("--seed",       type = "integer", default = 1),
    
    # IMPORTANT NOTE: the three CLI-flags below serve the ability to do interim manual testing
    # once I have it working, can be removed again
    make_option("--pred_file", type = "character", default = NULL),
    make_option("--gt_file",   type = "character", default = NULL),
    make_option("--out_file",  type = "character", default = NULL),
    
    # Additional CLI arguments (potentially required by OmniBenchmark)
    make_option("--name",       type = "character", default = NULL),
    make_option("--output_dir", type = "character", default = NULL)
  )
))

# Honor OmniBenchmark's --output_dir when provided; fall back to local path
out_dir <- if (!is.null(opt$output_dir) && nzchar(opt$output_dir)) {
  opt$output_dir
} else {
  file.path("output", "metrics", opt$method)
}

# Minimal fallback for manual baseline sanity check
pred_path <- if (!is.null(opt$pred_file) && nzchar(opt$pred_file)) {
  opt$pred_file
} else {
  file.path("output", opt$method, sprintf("%s.proportions.rds", opt$dataset))
}

gt_path <- if (!is.null(opt$gt_file) && nzchar(opt$gt_file)) {
  opt$gt_file
} else {
  file.path("data", "GT", sprintf("%s_GT.rds", opt$dataset))
}

out_tsv <- if (!is.null(opt$out_file) && nzchar(opt$out_file)) {
  opt$out_file
} else {
  file.path(out_dir, sprintf("%s__%s__seed%d.metrics.tsv", opt$dataset, opt$method, opt$seed))
}

cfg <- list(
  pred    = pred_path,
  gt      = gt_path,
  out_dir = dirname(out_tsv),
  out_tsv = out_tsv
)


dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Input loading and validation ---------------------------------------

# 2.1 Load ground truth
gt <- readRDS(cfg$gt)
P  <- gt$P
rm(gt)
gc(verbose = FALSE)

# 2.2 Load method predictions
pred    <- readRDS(cfg$pred)
runtime <- pred$runtime_sec
Phat    <- pred$proportions
rm(pred)
gc(verbose = FALSE)

# 2.3 Align ground-truth and predicted proportions
stopifnot(setequal(colnames(P), colnames(Phat)))

common_spots <- intersect(rownames(P), rownames(Phat))
stopifnot(
  length(common_spots) == nrow(P),
  nrow(P) == nrow(Phat)
)

P    <- P[common_spots, , drop = FALSE]
Phat <- Phat[common_spots, colnames(P), drop = FALSE]
rm(common_spots)

# 2.4 Sanity checks
stopifnot(
  identical(colnames(P), colnames(Phat)),
  identical(rownames(P), rownames(Phat)),
  identical(dim(P), dim(Phat)),
  !anyNA(Phat),
  all(Phat >= 0),
  all(abs(rowSums(P) - 1) < 1e-6),
  all(abs(rowSums(Phat) - 1) < 1e-6)
)

# ---- 3. Metric calculation -------------------------------------------------

# 3.1 Runtime (seconds)
runtime_sec <- as.numeric(runtime)

# 3.2 Global MAE
global_mae <- mean(abs(P - Phat))

# 3.3 Cell-type-specific MAE
celltype_mae <- colMeans(abs(P - Phat))

# 3.4 Spot-level Jensen-Shannon divergence (JSD)
jsd <- function(p, q) {
  m <- (p + q) / 2
  kl <- function(a, b) {
    idx <- a > 0
    sum(a[idx] * log2(a[idx] / b[idx]))
  }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}

spot_jsd <- vapply(
  seq_len(nrow(P)),
  function(i) jsd(P[i, ], Phat[i, ]),
  numeric(1)
)
names(spot_jsd) <- rownames(P)

# ---- 4. Format and export 4x2 TSV ------------------------------------------

# High precision avoids rounding drift when reporting.R unpacks strings
fmt_num <- function(x) sprintf("%.10g", x)

celltype_mae_str <- paste(
  paste0(names(celltype_mae), ":", fmt_num(celltype_mae)),
  collapse = ";"
)

spot_jsd_str <- paste(
  paste0(names(spot_jsd), ":", fmt_num(spot_jsd)),
  collapse = ";"
)

metrics_4x2 <- data.frame(
  metric = c("runtime_sec", "global_mae", "celltype_mae", "spot_jsd"),
  value  = c(
    fmt_num(runtime_sec),
    fmt_num(global_mae),
    celltype_mae_str,
    spot_jsd_str
  ),
  stringsAsFactors = FALSE
)

write.table(
  metrics_4x2,
  file      = cfg$out_tsv,
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

cat("Wrote 4x2 metrics TSV to:", cfg$out_tsv, "\n")
