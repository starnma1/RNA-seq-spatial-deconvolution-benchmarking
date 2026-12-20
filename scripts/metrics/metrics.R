# =============================================================================
# metrics.R
#
# Compare ONE method prediction with its ground truth.
#
# Omnibenchmark contract (metrics stage):
#   --data.gt              path to <dataset>_GT.rds            (uses $P)
#   --methods.proportions  path to <dataset>.proportions.rds   (uses $proportions)
#   --output_dir           folder to write into (given by omnibenchmark)
#   --name                 dataset name, e.g. "baseline" (given by omnibenchmark)
#
# Output:
#   <output_dir>/<name>.metrics.tsv   one row per metric (long format), with the
#                                     dataset, method and seed on every row, so the
#                                     collector can just stack all files
#   <output_dir>/<name>.metrics.rds   same metrics + per-spot JSD, for plots
#
# Spots a method could not estimate (NA rows, e.g. CARD dropping low-count spots)
# are left out of the metrics and counted in "n_na_spots".
#
# Manual use (no args) falls back to the defaults below.
# =============================================================================


# ---- 0. Setup --------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
})


# ---- 1. Arguments ----------------------------------------------------------

opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.gt",             default = "data/GT/complex_GT.rds",
              help = "ground-truth bundle (.rds)"),
  make_option("--methods.proportions", default = "output/SPADE/complex.proportions.rds",
              help = "method prediction (.rds)"),
  make_option("--output_dir",          default = "output/metrics/SPADE",
              help = "output folder"),
  make_option("--name",                default = "complex",
              help = "dataset name, used in the output file names")
)))

cfg <- list(
  gt       = opt$data.gt,
  pred     = opt$methods.proportions,
  out_tsv  = file.path(opt$output_dir, paste0(opt$name, ".metrics.tsv")),
  out_rds  = file.path(opt$output_dir, paste0(opt$name, ".metrics.rds"))
)


# ---- 2. Load and align -----------------------------------------------------

# 2.1 Ground truth
P <- readRDS(cfg$gt)$P                      # spots x cell types (true proportions)

# 2.2 Prediction
pred <- readRDS(cfg$pred)
Phat        <- pred$proportions             # spots x cell types (estimated)
method      <- if (is.null(pred$method)) NA_character_ else pred$method
seed        <- if (is.null(pred$seed))   NA_integer_   else pred$seed
runtime_sec <- if (is.null(pred$runtime_sec)) NA_real_ else pred$runtime_sec
rm(pred)

# 2.3 Same cell types and same spots, in the same order
stopifnot(!is.null(rownames(P)), !is.null(rownames(Phat)))
stopifnot(setequal(colnames(P), colnames(Phat)))
stopifnot(setequal(rownames(P), rownames(Phat)))

Phat <- Phat[rownames(P), colnames(P), drop = FALSE]

# 2.4 Spots the method could not estimate -> leave out, but count them
na_spot    <- apply(Phat, 1, anyNA)
n_na_spots <- sum(na_spot)
if (n_na_spots > 0) message(n_na_spots, " spot(s) with NA predictions left out")

P    <- P[!na_spot, , drop = FALSE]
Phat <- Phat[!na_spot, , drop = FALSE]
stopifnot(nrow(P) > 0)

# 2.5 Sanity checks
stopifnot(all(abs(rowSums(P) - 1) < 1e-6))         # truth must be exact
stopifnot(all(Phat >= -1e-8))                      # no negative proportions
off <- max(abs(rowSums(Phat) - 1))
if (off > 1e-4) warning("predicted rows don't all sum to 1 (max deviation ", signif(off, 3), ")")


# ---- 3. Metrics ------------------------------------------------------------

# 3.1 Global errors over all spots x cell types
global_mae  <- mean(abs(P - Phat))
global_rmse <- sqrt(mean((P - Phat)^2))

# 3.2 Per cell type
celltype_mae  <- colMeans(abs(P - Phat))
celltype_rmse <- sqrt(colMeans((P - Phat)^2))

# 3.3 Spot-level Jensen-Shannon divergence (log2, so between 0 and 1)
jsd <- function(p, q) {
  m  <- (p + q) / 2
  kl <- function(a, b) {
    idx <- a > 0
    sum(a[idx] * log2(a[idx] / b[idx]))
  }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}
spot_jsd <- vapply(seq_len(nrow(P)), function(i) jsd(P[i, ], Phat[i, ]), numeric(1))
names(spot_jsd) <- rownames(P)


# ---- 4. Output -------------------------------------------------------------

# 4.1 Long table: one row per metric (cell_type = "all" for global ones)
row <- function(metric, value, cell_type = "all") {
  data.frame(dataset = opt$name, method = method, seed = seed,
             metric = metric, cell_type = cell_type, value = unname(value),
             stringsAsFactors = FALSE)
}

metrics_tbl <- rbind(
  row("rmse",        global_rmse),
  row("mae",         global_mae),
  row("jsd_mean",    mean(spot_jsd)),
  row("jsd_median",  median(spot_jsd)),
  row("runtime_sec", runtime_sec),
  row("n_na_spots",  n_na_spots),
  row("rmse",        celltype_rmse, names(celltype_rmse)),
  row("mae",         celltype_mae,  names(celltype_mae))
)

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
write.table(metrics_tbl, cfg$out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

# 4.2 Full detail for plots (per-spot JSD)
saveRDS(list(
  dataset       = opt$name,
  method        = method,
  seed          = seed,
  runtime_sec   = runtime_sec,
  global_rmse   = global_rmse,
  global_mae    = global_mae,
  celltype_rmse = celltype_rmse,
  celltype_mae  = celltype_mae,
  spot_jsd      = spot_jsd,
  n_na_spots    = n_na_spots,
  na_spots      = names(which(na_spot))
), cfg$out_rds)

message("Saved: ", cfg$out_tsv)
print(metrics_tbl[metrics_tbl$cell_type == "all", c("metric", "value")], row.names = FALSE)
