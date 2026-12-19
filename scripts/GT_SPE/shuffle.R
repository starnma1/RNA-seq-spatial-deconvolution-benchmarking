# =============================================================================
# spatial_shuffle.R
#
# Randomly shuffle spatial coordinates across spots for a given condition.
# Expression data and ground-truth proportions remain unchanged.
#
# Input:
#   - Baseline GT  (data/GT/<condition>_GT.rds)
#   - Baseline SPE (data/SPE/<condition>_SPE.rds)
#
# Output:
#   - Shuffled GT  (data/GT/<condition>_GT_shuffled.rds)
#   - Shuffled SPE (data/SPE/<condition>_SPE_shuffled.rds)
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
  library(SpatialExperiment)
})

# ---- 1. Configuration -------------------------------------------------------
opt <- parse_args(OptionParser(
  option_list = list(
    make_option("--condition", default = "baseline"),
    make_option("--seed", type = "integer", default = 1)
  )
))

cfg <- list(
  gt      = file.path("data", "GT",  sprintf("%s_GT.rds",           opt$condition)),
  spe     = file.path("data", "SPE", sprintf("%s_SPE.rds",          opt$condition)),
  out_gt  = file.path("data", "GT",  sprintf("%s_GT_shuffled.rds",  opt$condition)),
  out_spe = file.path("data", "SPE", sprintf("%s_SPE_shuffled.rds", opt$condition))
)

# ---- 2. Load data -----------------------------------------------------------
gt  <- readRDS(cfg$gt)
spe <- readRDS(cfg$spe)

# ---- 3. Shuffle spatial coordinates ----------------------------------------
set.seed(opt$seed)

xy <- gt$coords
stopifnot(
  !is.null(rownames(xy)),
  setequal(rownames(xy), colnames(spe$spe))
)

# One random permutation of spots; rownames stay aligned to spot IDs
permutation <- sample(seq_len(nrow(xy)))
xy_shuffled <- xy[permutation, , drop = FALSE]
rownames(xy_shuffled) <- rownames(xy)

# ---- 4. Update GT and SPE ---------------------------------------------------
gt$coords <- xy_shuffled
gt$spatial <- "shuffled"
gt$shuffle_seed <- opt$seed

spatialCoords(spe$spe) <- xy_shuffled[colnames(spe$spe), , drop = FALSE]
spe$spatial <- "shuffled"

# ---- 5. Save ----------------------------------------------------------------
dir.create(dirname(cfg$out_gt),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(cfg$out_spe), recursive = TRUE, showWarnings = FALSE)

saveRDS(gt,  cfg$out_gt)
saveRDS(spe, cfg$out_spe)

cat("Saved shuffled GT to :", cfg$out_gt, "\n")
cat("Saved shuffled SPE to:", cfg$out_spe, "\n")