# Simulated data with known ground truth: baseline tumor (major cell types)
#
# Input : reference SCE
# Output: data/GT/<condition>_GT.rds and data/SPE/<condition>_SPE.rds
#
# --shuffle TRUE builds the exact same baseline (same seed), then randomly permutes
# the spot coordinates: expression + GT stay attached to each spot, only positions
# move.


# Load libraries
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(Matrix)
  library(optparse)
})

## Defining Parameters --------------------------------------------------------

# Option for running in the CLI
# Omnibenchmark passes one "--output <id>=<path>" per declared output (it can repeat),
# which optparse can't collect -> take those pairs out before parsing.
raw_args <- as.character(unlist(lapply(commandArgs(trailingOnly = TRUE), function(a)
  if (startsWith(a, "--output=")) c("--output", sub("^--output=", "", a)) else a)))
i_out    <- which(raw_args == "--output")
ob_out   <- raw_args[i_out + 1]
ob_out   <- setNames(sub("^[^=]*=", "", ob_out), sub("=.*", "", ob_out))
cli_args <- if (length(i_out)) raw_args[-c(i_out, i_out + 1)] else raw_args

# Output path: the one omnibenchmark gave for this output id, else our own naming
out_path <- function(id, fallback) if (!is.na(ob_out[id])) unname(ob_out[id]) else fallback

opt <- parse_args(OptionParser(option_list = list(
  make_option("--reference_file", default = "data/ref_transcriptomic_profiles/tumour_counts.rds", help = "reference file (SCE) location"),
  make_option("--output_dir_GT", default = "data/GT/", help = "write Ground Truth path here"),
  make_option("--output_dir_SPE", default = "data/SPE/", help = "write SPE path here"),
  make_option("--output_dir", default = NA, help = "omnibenchmark: write GT + SPE both here (overrides the two above)"),
  make_option("--name", default = NA, help = "what the file will be named (default: baseline, or shuffled with --shuffle TRUE)"),
  make_option("--shuffle", default = FALSE, type = "logical", help = "For shuffled data TRUE"),
  make_option("--seed", default = 1, type = "integer", help = "give random seed")
)), args = cli_args)

# No name given: baseline, or shuffled when --shuffle TRUE (so a shuffled run never overwrites baseline)
if (is.na(opt$name)) opt$name <- if (isTRUE(opt$shuffle)) "shuffled" else "baseline"
# Under omnibenchmark: fixed dataset names (used as labels downstream)
if (length(ob_out)) opt$name <- if (isTRUE(opt$shuffle)) "shuffled" else "baseline"

# Set the configurations
cfg <- list(
  condition  = opt$name,  # Baseline or shuffled str
  n_rows     = 50,        # y-dim of grid (depth)
  n_cols     = 60,        # x-dim of grid (lateral)
  epi_depth  = 6,         # mean epidermis depth (rows)
  smooth     = 0.8,       # transition width (rows)
  tumor_cx   = 34,        # tumor center x (lateral)
  tumor_cy   = 25,        # tumor center y (depth)
  tumor_r0   = 9.5,       # base tumor radius
  ref_file   = opt$reference_file,
  label_col  = "celltype_major",   # colData column with cell type names
  sample_col = "patient",         # colData column used to split samples (spots vs. reference)
  min_cells  = 50,                 # min. cells per cell type on each side of the split
  gt_dir     = if (is.na(opt$output_dir)) opt$output_dir_GT  else opt$output_dir,
  spe_dir    = if (is.na(opt$output_dir)) opt$output_dir_SPE else opt$output_dir,
  seed       = opt$seed,
  shuffle    = isTRUE(opt$shuffle)
)

# Define necessary paras
cell_types <- c(
  "Cancer Epithelial", "Normal Epithelial", "CAFs",
  "T-cells", "Myeloid", "Endothelial"
)

# Rows = zones, Columns = cell types
zone_means <- rbind(
  normal_epi  = c(0.00, 0.86, 0.04, 0.05, 0.03, 0.02),
  stroma_bg   = c(0.00, 0.02, 0.58, 0.14, 0.12, 0.14),
  peritumoral = c(0.18, 0.02, 0.34, 0.20, 0.16, 0.10),
  tumor_core  = c(0.76, 0.00, 0.10, 0.05, 0.06, 0.03)
)

colnames(zone_means) <- cell_types

# Every zone must be a proper composition (no negatives, sums to 1)
stopifnot(all(zone_means >= 0), all(abs(rowSums(zone_means) - 1) < 1e-8))

## Creating the Tumor design mathematically ------------------------------------

# Organic lobed radius: varies smoothly with angle theta around (cx, cy)
lobed_radius <- function(dx, dy, r0, amp1 = 0.22, amp2 = 0.14, amp3 = 0.08) {
  theta <- atan2(dy, dx)
  r0 * (1 +
          amp1 * sin(3 * theta + 0.6) +
          amp2 * cos(5 * theta - 1.1) +
          amp3 * sin(7 * theta + 2.0))
}

build_design <- function(cfg, zone_means) {
  coords <- expand.grid(
    x = seq_len(cfg$n_cols),
    y = seq_len(cfg$n_rows)
  )

  # Wavy epithelial boundary (depth y as a function of lateral x)
  epi_y <- cfg$epi_depth +
    1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)

  # Slight vertical stretch (1.15x on y) + angular lobing for an irregular contour
  dx <- coords$x - cfg$tumor_cx
  dy <- (coords$y - cfg$tumor_cy) / 1.15
  dist <- sqrt(dx^2 + dy^2)
  r_bound <- lobed_radius(dx, dy, cfg$tumor_r0)
  d_norm <- dist / pmax(r_bound, 1e-6)

  tau <- max(cfg$smooth, 1e-6)
  sig <- function(z) 1 / (1 + exp(-z))

  # Unnormalised zone weights (>= 0)
  w <- cbind(
    normal_epi  = sig((epi_y - coords$y) / tau),
    stroma_bg   = rep(0.25, nrow(coords)),
    peritumoral = exp(-0.5 * ((d_norm - 1.16) / 0.20)^2),
    tumor_core  = sig((1.0 - d_norm) / (0.25 * tau))
  )

  rs <- rowSums(w)
  stopifnot(all(rs > 0))
  w <- w / rs

  list(coords = coords, w = w, P = w %*% zone_means)
}

design   <- build_design(cfg, zone_means)

# Store the objects
coords   <- design$coords
P_design <- design$P

## Load the reference cells and store ------------------------------------------

# Set the seed for this run
set.seed(cfg$seed)

# Read in the reference data
sce <- readRDS(cfg$ref_file)

# Standard column names: CARD and SPADE read colData(ref)$cell_type and $sample
sce$cell_type <- as.character(colData(sce)[[cfg$label_col]])
sce$sample    <- as.character(colData(sce)[[cfg$sample_col]])
stopifnot(all(cell_types %in% sce$cell_type))

# Keep only the cell types we want to use (takes time)
sce <- sce[, sce$cell_type %in% cell_types]

## Split into reference cells and experimental cells (hide-away-split)----------

# Single deterministic split
samples      <- unique(sce$sample)
pool_samples <- sample(samples, floor(length(samples) / 2))
ref_samples  <- setdiff(samples, pool_samples)
in_pool      <- sce$sample %in% pool_samples

n_pool <- table(factor(sce$cell_type[in_pool],  levels = cell_types))
n_ref  <- table(factor(sce$cell_type[!in_pool], levels = cell_types))

# Both sides need enough cells of every type
stopifnot(all(n_pool >= cfg$min_cells), all(n_ref >= cfg$min_cells))

# per cell type: cells that may be used to build spots
pool <- lapply(cell_types, function(ct) which(in_pool & sce$cell_type == ct))
names(pool) <- cell_types

# cells the methods will see as reference
ref_ids <- which(!in_pool)

# documentation of the split (stored in the GT bundle)
sample_split <- list(
  spots             = pool_samples,   # samples used to build the spots
  reference         = ref_samples,    # samples used as reference
  n_cells_spots     = n_pool,         # cells per cell type available for spots
  n_cells_reference = n_ref           # cells per cell type in the reference
)


## Make spots and compute ground truth -----------------------------------------

# Define layout
n_spots <- nrow(coords)

# Define the spot names
spot_id <- sprintf("spot_%04d", seq_len(n_spots))

# Randomly pick how many cells per spot
n_cells <- sample(5:15, n_spots, replace = TRUE)

# Make the matrix
P <- matrix(0,
            nrow = n_spots,
            ncol = length(cell_types),
            dimnames = list(spot_id, cell_types))

# Fill in the matrix
picked <- vector("list", n_spots)

for (s in seq_len(n_spots)) {
  types <- sample(cell_types, size = n_cells[s], replace = TRUE, prob = P_design[s, ])
  picked[[s]] <- vapply(
    types,
    function(ct) pool[[ct]][sample.int(length(pool[[ct]]), size = 1)],
    integer(1)
  )
  P[s, ] <- as.numeric(table(factor(types, levels = cell_types))) / n_cells[s]
}

## Aggregate the counts into a spot --------------------------------------------

M <- sparseMatrix(
  i = unlist(picked, use.names = FALSE),
  j = rep(seq_len(n_spots), times = n_cells),
  x = 1,
  dims = c(ncol(sce), n_spots)
)

Y <- as(counts(sce), "CsparseMatrix") %*% M
dimnames(Y) <- list(rownames(sce), spot_id)

# Save spot coordinates as matrix
rownames(coords) <- spot_id
coords_mat <- as.matrix(coords)

# Optional: shuffle spot positions (destroys spatial structure, keeps everything else)
# Done last, so everything above is identical with or without --shuffle
permutation <- NULL
if (cfg$shuffle) {
  permutation <- sample(seq_len(n_spots))
  coords_mat  <- coords_mat[permutation, , drop = FALSE]
  rownames(coords_mat) <- spot_id
}

spe <- SpatialExperiment(
  assays = list(counts = Y),
  spatialCoords = coords_mat
)
colData(spe)$n_cells <- n_cells
metadata(spe)$condition <- cfg$condition

# Save the experiment data
spe_bundle <- list(
  condition  = cfg$condition,
  spe        = spe,               # SpatialExperiment (counts + spatialCoords)
  reference  = sce[, ref_ids],    # SingleCellExperiment reference subset
  cell_types = cell_types,
  cfg        = cfg
)

# Save the ground truth data
gt_bundle <- list(
  condition    = cfg$condition,
  coords       = coords_mat,
  P            = P,                 # realized ground-truth proportions (spots x cell types)
  P_design     = P_design,          # intended analytical proportions before cell sampling
  zone_w       = design$w,          # analytical zone weights (spots x zones)
  zone_means   = zone_means,        # zone-level cell-type composition profiles
  n_cells      = setNames(n_cells, spot_id),
  sample_split = sample_split,    # which samples built the spots / the reference
  permutation  = permutation,     # NULL, or the coordinate permutation if shuffled
  cell_types   = cell_types,
  cfg          = cfg
)

# If dir do not exist, create them
dir.create(cfg$gt_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$spe_dir, recursive = TRUE, showWarnings = FALSE)

# FULL SAVE
gt_path  <- file.path(cfg$gt_dir,  sprintf("%s_GT.rds",  cfg$condition))
spe_path <- file.path(cfg$spe_dir, sprintf("%s_SPE.rds", cfg$condition))

# Omnibenchmark: write to the paths it gives for data.gt / data.spe
gt_path  <- out_path("data.gt",  gt_path)
spe_path <- out_path("data.spe", spe_path)
dir.create(dirname(gt_path),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(spe_path), recursive = TRUE, showWarnings = FALSE)

saveRDS(gt_bundle, gt_path)
saveRDS(spe_bundle, spe_path)
