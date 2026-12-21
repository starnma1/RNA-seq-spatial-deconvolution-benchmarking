# =============================================================================
# metrics.R
#
# computes metrics for one deconvolution output
#
# Inputs:  deconvolution output (.rds), ground truth (.rds)
# Outputs: metrics - runtime, global MAE, cell type MAE, spot JSD (.rds)
#
# (note: the output file additionally contains the dataset, method, and seed for downstream aggregation)
# =============================================================================

# 1. Setup & parsing ---------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
})

# Parse CLI arguments
opt <- parse_args(OptionParser(option_list = list(
  make_option("--pred", default = "output/CARD/baseline.proportions.rds", help = "Path to prediction .rds"),
  make_option("--gt", default = "data/GT/baseline_GT.rds", help = "Path to ground truth .rds"),
  make_option("--out_rds", default = "output/metrics/baseline.metrics.rds", help = "Path to output metrics .rds")
)))
# note: although the ouput labeling may seem to cause path collisions (no method and seed specification in the name), 
# omnibenchmark's procedure will not encounter this problem


# 2. Load & align -------------------------------------------------------------
gt   <- readRDS(opt$gt)
pred <- readRDS(opt$pred)

# Extract ground-truth and predicted proportion matrices
P    <- as.matrix(gt$P)
Phat <- as.matrix(pred$proportions)

# Align prediction spots and cell types to match GT order
spots <- rownames(P)
cts   <- colnames(P)
P     <- P[spots, cts, drop = FALSE]
Phat  <- Phat[spots, cts, drop = FALSE]

# 3. Metrics ------------------------------------------------------------------
# Runtime 
runtime_sec <- as.numeric(pred$runtime_sec)[1]

# Overall mean absolute error across all spots and cell types
global_mae <- mean(abs(P - Phat))

# Mean absolute error per cell type (columns)
celltype_mae <- colMeans(abs(P - Phat))

# Symmetric base-2 Jensen-Shannon divergence for one spot's distribution pair
jsd_row <- function(p, q) {
  m  <- 0.5 * (p + q)
  kl <- function(a, b) {
    idx <- a > 0
    sum(a[idx] * log2(a[idx] / b[idx]))
  }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}

# Spot-level JSD vector named by spot ID
spot_jsd <- vapply(seq_len(nrow(P)), function(i) jsd_row(P[i, ], Phat[i, ]), numeric(1))
names(spot_jsd) <- spots

# 4. Export -------------------------------------------------------------------
out <- list(
  dataset      = pred$dataset,
  method       = pred$method,
  seed         = pred$seed,
  runtime_sec  = runtime_sec,
  global_mae   = global_mae,
  celltype_mae = celltype_mae,
  spot_jsd     = spot_jsd
)

# save output as rds in previously specified output dir
dir.create(dirname(opt$out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(out, opt$out_rds)