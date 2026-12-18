# =============================================================================
# metrics.R
#
# compute performance metrics on the methods' predictions
#
# Input (per method, tissue, and spatial information)
#   - Method predictions (RDS)
#   - Ground-truth proportions (RDS)
#
# Output (per method, tissue, and spatial information)
#   - Performance metrics (RDS)
#
# =============================================================================


# ---- 0. Setup --------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
})


# ---- 1. Configuration (argument parsing) -----------------------------------

opt <- parse_args(OptionParser(
  option_list = list(
    make_option("--method", default = "CARD"),
    make_option("--tissue", default = "skin"),
    make_option("--spatial", default = "original"),
    
    # Additional CLI arguments (potentially required by OmniBenchmark)
    make_option("--name"),
    make_option("--output_dir")
  )
))

# Define input and output paths
cfg <- list(
  pred = paste0("output/", opt$method, "/", opt$method, "_prediction-", opt$tissue,"_",opt$spatial,".rds"),
  gt = paste0("data/GT/", opt$tissue, "_GT_",opt$spatial,".rds"),
  out_dir = file.path("output", "metrics", opt$method)
)

# Create output dir if not already existent
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)


# ---- 2. Input loading and validation ---------------------------------------

# 2.1 Load ground truth
gt <- readRDS(cfg$gt)

P <- gt$P        # Ground-truth cell-type proportions

rm(gt)


# 2.2 Load method predictions
pred <- readRDS(cfg$pred)

runtime <- pred$runtime_sec
Phat <- pred$proportions  # Estimated cell-type proportions

rm(pred)


# 2.3 Align ground-truth and predicted proportions

# Verify that both matrices contain the same cell types
stopifnot(setequal(colnames(P), colnames(Phat)))

# Identify common spots and verify complete overlap
common_spots <- intersect(rownames(P), rownames(Phat))
stopifnot(length(common_spots) == nrow(P), nrow(P) == nrow(Phat))

# Align spot order and cell-type order
P <- P[common_spots, , drop = FALSE]
Phat <- Phat[common_spots, colnames(P), drop = FALSE]


rm(common_spots)


# 2.4 Sanity checks

# Verify successful alignment (from 2.3)
stopifnot(identical(colnames(P), colnames(Phat)))
stopifnot(identical(rownames(P), rownames(Phat)))

# Verify matching dimensions
stopifnot(dim(P) == dim(Phat))

# Verify nonmissing, nonnegative predictions
stopifnot(!anyNA(Phat), all(Phat >= 0))

# Verify that proportions sum to 1 for every spot
stopifnot(
  all(abs(rowSums(P) - 1) < 1e-6),
  all(abs(rowSums(Phat) - 1) < 1e-6)
)



# ---- 3. Metric calculation -------------------------------------------------

# 3.1 Runtime (seconds)
runtime_sec <- runtime


# 3.2 Global MAE & RMSE
global_mae <- mean(abs(P - Phat))
global_rmse <- sqrt(mean((P - Phat)^2))


# 3.3 Cell-type-specific MAE 
celltype_mae <- colMeans(abs(P - Phat))



# 3.4 Spot-level Jensen-Shannon divergence (JSD)

# Calculate JSD between two cell-type proportion distributions
jsd <- function(p, q) {
  m <- (p + q) / 2
  
  kl <- function(a, b) {
    idx <- a > 0
    sum(a[idx] * log2(a[idx] / b[idx]))
  }
  
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}

# Calculate JSD independently for each spot
spot_jsd <- vapply(
  seq_len(nrow(P)),
  function(i) jsd(P[i, ], Phat[i, ]),
  numeric(1)
)

# Associate JSD values with spot identifiers
names(spot_jsd) <- rownames(P)


# ---- 4. Output -------------------------------------------------------------

# Collect metrics into a single list
metrics <- list(
  runtime_sec = runtime_sec,
  global_mae = global_mae,
  celltype_mae = celltype_mae,
  spot_jsd = spot_jsd
)

# Save metrics for the current method-tissue combination
saveRDS(
  metrics,
  file.path(cfg$out_dir, paste0(opt$method,"_metrics-",opt$tissue,"_",opt$spatial,".rds"))
)