# Simulated data with known ground truth: baseline tumor (major cell types)
# Uses a single irregular, multi-lobed tumor mass instead of a clean ellipse.
# Input : reference SCE (.rds)
# Output: data/GT/<condition>_GT.rds and data/SPE/<condition>_SPE.rds
#         (with --output_dir: both files go into that folder, as omnibenchmark expects)
#
# --shuffle TRUE builds the exact same baseline (same seed), then randomly permutes
# the spot coordinates: expression + GT stay attached to each spot, only positions
# move. Saved as "shuffled" by default.
#
# Manual use (no args) falls back to the defaults below.

# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(optparse)
})

# For parsing in the CLI
opt <- parse_args(OptionParser(option_list = list(
  make_option("--output_dir", default = NA,
              help = "write GT + SPE here (omnibenchmark); default: data/GT and data/SPE"),
  make_option("--name",       default = NA,
              help = "dataset name, used in the output file names (default: baseline / shuffled)"),
  make_option("--shuffle",    type = "logical", default = FALSE,
              help = "randomly permute spot coordinates (TRUE/FALSE)"),
  make_option("--seed",       type = "integer", default = 1,
              help = "random seed"),
  make_option("--ref_file",   default = "data/ref_transcriptomic_profiles/Tumor/tumour_counts.rds",
              help = "reference SCE (.rds)")
)))

if (is.na(opt$name)) opt$name <- if (isTRUE(opt$shuffle)) "shuffled" else "baseline"

# ---- 1. Config & zone compositions ------------------------------------------
cfg <- list(
  condition  = opt$name,                  # from --name
  n_rows     = 50,        # y-dim of grid (depth)
  n_cols     = 60,        # x-dim of grid (lateral)
  epi_depth  = 6,         # mean epidermis depth (rows)
  smooth     = 0.8,       # transition width (rows)
  tumor_cx   = 34,        # tumor center x (lateral)
  tumor_cy   = 25,        # tumor center y (depth)
  tumor_r0   = 9.5,       # base tumor radius
  ref_file   = opt$ref_file,              # from --ref_file
  label_col  = "celltype_major",   # colData column with cell type names
  sample_col = "patient",         # colData column used to split samples (spots vs. reference)
  min_cells  = 50,                 # min. cells per cell type on each side of the split
  gt_dir     = if (is.na(opt$output_dir)) "data/GT"  else opt$output_dir,   # from --output_dir
  spe_dir    = if (is.na(opt$output_dir)) "data/SPE" else opt$output_dir,
  seed       = opt$seed,                  # from --seed
  shuffle    = isTRUE(opt$shuffle)        # from --shuffle
)

cell_types <- c(
  "Cancer Epithelial", "Normal Epithelial", "CAFs",
  "T-cells", "Myeloid", "Endothelial"
)

# Rows = zones, Columns = cell types (each row sums to 1)
zone_means <- rbind(
  normal_epi  = c(0.00, 0.86, 0.04, 0.05, 0.03, 0.02),
  stroma_bg   = c(0.00, 0.02, 0.58, 0.14, 0.12, 0.14),
  peritumoral = c(0.18, 0.02, 0.34, 0.20, 0.16, 0.10),
  tumor_core  = c(0.76, 0.00, 0.10, 0.05, 0.06, 0.03)
)
colnames(zone_means) <- cell_types

stopifnot(
  all(zone_means >= 0),
  all(abs(rowSums(zone_means) - 1) < 1e-8)
)

# ---- 2. Geometry & GT construction ------------------------------------------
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
coords   <- design$coords
P_design <- design$P

# ---- 3. Load the reference cells --------------------------------------------
set.seed(cfg$seed)

sce <- readRDS(cfg$ref_file)
stopifnot(cfg$label_col %in% colnames(colData(sce)))
sce$cell_type <- as.character(colData(sce)[[cfg$label_col]])

# uniform sample column (tumor: patients), used for the split in step 4
stopifnot(cfg$sample_col %in% colnames(colData(sce)))
sce$sample <- as.character(colData(sce)[[cfg$sample_col]])
stopifnot(all(cell_types %in% sce$cell_type))

sce <- sce[, sce$cell_type %in% cell_types]

# ---- 4. Split by SAMPLE into spot pool and reference set -------------------
# Single deterministic split (seed controls reproducibility); guard ensures both sides have min_cells.
samples      <- unique(sce$sample)
pool_samples <- sample(samples, floor(length(samples) / 2))
ref_samples  <- setdiff(samples, pool_samples)
in_pool      <- sce$sample %in% pool_samples

n_pool <- table(factor(sce$cell_type[in_pool],  levels = cell_types))
n_ref  <- table(factor(sce$cell_type[!in_pool], levels = cell_types))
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

# ---- 5. Sample cells into spots & compute realized ground truth -------------
n_spots <- nrow(coords)
spot_id <- sprintf("spot_%04d", seq_len(n_spots))
n_cells <- sample(5:15, n_spots, replace = TRUE)

P <- matrix(
  0,
  nrow = n_spots,
  ncol = length(cell_types),
  dimnames = list(spot_id, cell_types)
)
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

# ---- 6. Aggregate counts into spots -----------------------------------------
M <- sparseMatrix(
  i = unlist(picked, use.names = FALSE),
  j = rep(seq_len(n_spots), times = n_cells),
  x = 1,
  dims = c(ncol(sce), n_spots)
)

Y <- as(counts(sce), "CsparseMatrix") %*% M
dimnames(Y) <- list(rownames(sce), spot_id)

# ---- 7. Build SPE & GT objects and save separately -------------------------
rownames(coords) <- spot_id
coords_mat <- as.matrix(coords)

# Optional: shuffle spot positions (destroys spatial structure, keeps everything else)
# Done last, so the baseline above is identical with or without --shuffle.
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

spe_bundle <- list(
  condition  = cfg$condition,
  spe        = spe,               # SpatialExperiment (counts + spatialCoords)
  reference  = sce[, ref_ids],    # SingleCellExperiment reference subset
  cell_types = cell_types,
  cfg        = cfg
)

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

dir.create(cfg$gt_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$spe_dir, recursive = TRUE, showWarnings = FALSE)

gt_path  <- file.path(cfg$gt_dir,  sprintf("%s_GT.rds",  cfg$condition))
spe_path <- file.path(cfg$spe_dir, sprintf("%s_SPE.rds", cfg$condition))

saveRDS(gt_bundle, gt_path)
saveRDS(spe_bundle, spe_path)

cat("Genes x spots:", dim(spe)[1], "x", dim(spe)[2], "\n")
cat("Saved GT to :", gt_path, "\n")
cat("Saved SPE to:", spe_path, "\n")
cat("Mean realized proportion per cell type:\n")
print(round(colMeans(P), 3))
cat("Samples used for spots    :", paste(sample_split$spots, collapse = ", "), "\n")
cat("Samples used for reference:", paste(sample_split$reference, collapse = ", "), "\n")