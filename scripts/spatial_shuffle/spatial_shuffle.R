# =============================================================================
# spatial_shuffle.R
#
# Randomly shuffle spatial coordinates across spots.
# Expression data and ground-truth proportions remain unchanged.
#
# Input:
#   - Original GT (RDS)
#   - Original SPE (RDS)
#
# Output:
#   - Shuffled GT (RDS)
#   - Shuffled SPE (RDS)
# =============================================================================


# ---- 0. Setup --------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(SpatialExperiment)
})


# ---- 1. Configuration ------------------------------------------------------

opt <- parse_args(OptionParser(
  option_list = list(
    make_option("--tissue", default = "skin"),
    make_option("--seed", type = "integer", default = 1)
  )
))

cfg <- list(
  gt = file.path("data", "GT", paste0(opt$tissue, "_GT_original.rds")),
  spe = file.path("data", "SPE", paste0(opt$tissue, "_SPE_original.rds")),
  out_gt = file.path("data", "GT", paste0(opt$tissue, "_GT_shuffled.rds")),
  out_spe = file.path("data", "SPE", paste0(opt$tissue, "_SPE_shuffled.rds"))
)


# ---- 2. Load data ----------------------------------------------------------

gt <- readRDS(cfg$gt)
spe <- readRDS(cfg$spe)

# ---- 3. Shuffle spatial coordinates ---------------------------------------

set.seed(opt$seed)

# Extract original coordinates
xy <- gt$coords

# Verify that GT and SPE contain the same spots

stopifnot(setequal(rownames(xy), colnames(spe$spe)))

# Generate one random permutation of spots
permutation <- sample(seq_len(nrow(xy)))

# Shuffle coordinates while preserving spot identifiers
xy_shuffled <- xy[permutation, , drop = FALSE]
rownames(xy_shuffled) <- rownames(xy)


# ---- 4. Update GT and SPE --------------------------------------------------

# Replace coordinates in GT
gt$coords <- xy_shuffled

# Replace coordinates in SPE using the same shuffled assignment
spatialCoords(spe$spe) <- xy_shuffled[colnames(spe$spe), , drop = FALSE]


# ---- 5. Save ---------------------------------------------------------------

saveRDS(gt, cfg$out_gt)
saveRDS(spe, cfg$out_spe)

