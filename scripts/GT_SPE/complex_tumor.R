# Simulated data with known ground truth: HIGH-complexity tumor (minor cell types)
# Input : reference SCE (.rds)
# Output: data/GT/<condition>.rds and data/SPE/<condition>.rds

# ---- 0. Setup ---------------------------------------------------------------
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SpatialExperiment)
})

# ---- 1. Config & zone compositions ------------------------------------------
cfg <- list(
  condition = "complex_tumor",
  n_rows    = 50,
  n_cols    = 60,
  epi_depth = 6,
  smooth    = 0.7,
  ref_file  = "data/ref_transcriptomic_profiles/Tumor/tumour_counts.rds", # adjust path
  label_col = "celltype_minor",   # colData column with cell type names
  sample_col = "patient",         # colData column used to split samples (spots vs. reference)
  min_cells = 50,                 # min. cells per cell type on each side of the split
  gt_dir    = "data/GT",
  spe_dir   = "data/SPE",
  seed      = 1
)

cell_types <- c(
  "Cancer LumA SC", "Cancer Basal SC", "Cancer Cycling", "Mature Luminal",
  "CAFs myCAF-like", "CAFs MSC iCAF-like", "T cells CD8+", "Macrophage",
  "Endothelial CXCL12"
)

# Rows: luminal_epi, stroma_quiet, invasive_front, luma_nest, basal_cycling_nest (sum to 1)
zone_means <- rbind(
  luminal_epi        = c(0.00, 0.00, 0.00, 0.80, 0.04, 0.04, 0.05, 0.03, 0.04),
  stroma_quiet       = c(0.00, 0.00, 0.00, 0.02, 0.34, 0.30, 0.10, 0.10, 0.14),
  invasive_front     = c(0.16, 0.20, 0.10, 0.00, 0.22, 0.12, 0.08, 0.08, 0.04),
  luma_nest          = c(0.64, 0.07, 0.12, 0.00, 0.06, 0.04, 0.03, 0.02, 0.02),
  basal_cycling_nest = c(0.07, 0.57, 0.23, 0.00, 0.05, 0.03, 0.02, 0.02, 0.01)
)
colnames(zone_means) <- cell_types

stopifnot(
  all(zone_means >= 0),
  all(abs(rowSums(zone_means) - 1) < 1e-8)
)

# ---- 2. Geometry & GT construction ------------------------------------------
norm_nest_dist <- function(x, y, cx, cy, r0, sy = 1.0, phase = 0, lobes = 3) {
  dx <- x - cx
  dy <- (y - cy) / sy
  theta <- atan2(dy, dx)
  r_eff <- r0 * (1 +
                   0.24 * sin(lobes * theta + phase) +
                   0.13 * cos((lobes + 2) * theta - 0.7 * phase))
  sqrt(dx^2 + dy^2) / pmax(r_eff, 1e-6)
}

build_design <- function(cfg, zone_means) {
  coords <- expand.grid(
    x = seq_len(cfg$n_cols),
    y = seq_len(cfg$n_rows)
  )
  
  epi_y <- cfg$epi_depth +
    1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)
  
  # Four separate tumor foci: two LumA-skewed nests and two Basal/Cycling-skewed nests
  d_luma_1  <- norm_nest_dist(coords$x, coords$y, cx = 39, cy = 19, r0 = 6.5, sy = 1.1, phase = 0.4, lobes = 3)
  d_luma_2  <- norm_nest_dist(coords$x, coords$y, cx = 45, cy = 35, r0 = 4.5, sy = 0.9, phase = 1.9, lobes = 4)
  d_basal_1 <- norm_nest_dist(coords$x, coords$y, cx = 21, cy = 31, r0 = 7.2, sy = 1.2, phase = 1.1, lobes = 3)
  d_basal_2 <- norm_nest_dist(coords$x, coords$y, cx = 13, cy = 18, r0 = 4.2, sy = 1.0, phase = 2.6, lobes = 4)
  
  d_luma_min  <- pmin(d_luma_1, d_luma_2)
  d_basal_min <- pmin(d_basal_1, d_basal_2)
  d_any_min   <- pmin(d_luma_min, d_basal_min)
  
  tau <- max(cfg$smooth, 1e-6)
  sig <- function(z) 1 / (1 + exp(-z))
  
  # Unnormalised zone weights (>= 0)
  w <- cbind(
    luminal_epi        = sig((epi_y - coords$y) / tau),
    stroma_quiet       = rep(0.25, nrow(coords)),
    invasive_front     = exp(-0.5 * ((d_any_min - 1.18) / 0.18)^2),
    luma_nest          = sig((1.0 - d_luma_min) / (0.22 * tau)),
    basal_cycling_nest = sig((1.0 - d_basal_min) / (0.22 * tau))
  )
  
  rs <- rowSums(w)
  stopifnot(all(rs > 0))
  w <- w / rs
  
  # Intended proportions per spot: (spots x zones) %*% (zones x cell types)
  list(coords = coords, w = w, P = w %*% zone_means)
}

design   <- build_design(cfg, zone_means)
coords   <- design$coords    # spot positions (x, y)
P_design <- design$P

# ---- 3. Load the reference cells --------------------------------------------
set.seed(cfg$seed)

sce <- readRDS(cfg$ref_file)
stopifnot(cfg$label_col %in% colnames(colData(sce)))
sce$cell_type <- as.character(colData(sce)[[cfg$label_col]])

# uniform sample column (skin: samples, tumor: patients), used for the split in step 4
stopifnot(cfg$sample_col %in% colnames(colData(sce)))
sce$sample <- as.character(colData(sce)[[cfg$sample_col]])
stopifnot(all(cell_types %in% sce$cell_type))

sce <- sce[, sce$cell_type %in% cell_types]

# ---- 4. Split by SAMPLE into spot pool and reference set -------------------
# Whole samples go either to the spot pool or to the reference, never to both,
# so the methods are not tested on samples they have already seen.
samples <- unique(sce$sample)

ok <- FALSE
for (attempt in 1:1000) {
  # randomly assign half of the samples to build the spots
  pool_samples <- sample(samples, floor(length(samples) / 2))
  ref_samples  <- setdiff(samples, pool_samples)
  in_pool      <- sce$sample %in% pool_samples
  
  # number of cells per cell type on each side
  n_pool <- table(factor(sce$cell_type[in_pool],  levels = cell_types))
  n_ref  <- table(factor(sce$cell_type[!in_pool], levels = cell_types))
  
  # accept the split only if every cell type has enough cells on BOTH sides
  if (all(n_pool >= cfg$min_cells) && all(n_ref >= cfg$min_cells)) { ok <- TRUE; break }
}
if (!ok) stop("No sample split with >= ", cfg$min_cells, " cells per cell type on both sides")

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
  condition  = cfg$condition,
  coords     = coords_mat,
  P          = P,                 # realized ground-truth proportions (spots x cell types)
  P_design   = P_design,          # intended analytical proportions before cell sampling
  zone_w     = design$w,          # analytical zone weights (spots x zones)
  zone_means = zone_means,        # zone-level cell-type composition profiles
  n_cells    = setNames(n_cells, spot_id),
  sample_split = sample_split,    # which samples built the spots / the reference
  cell_types = cell_types,
  cfg        = cfg
)

dir.create(cfg$gt_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$spe_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(gt_bundle, file.path(cfg$gt_dir, sprintf("%s_GT.rds", cfg$condition)))
saveRDS(spe_bundle, file.path(cfg$spe_dir, sprintf("%s_SPE.rds", cfg$condition)))

cat("Genes x spots:", dim(spe)[1], "x", dim(spe)[2], "\n")
cat("Saved GT to :", file.path(cfg$gt_dir, sprintf("%s_GT.rds", cfg$condition)), "\n")
cat("Saved SPE to:", file.path(cfg$spe_dir, sprintf("%s_SPE.rds", cfg$condition)), "\n")
cat("Mean realized proportion per cell type:\n")
print(round(colMeans(P), 3))
cat("Samples used for spots    :", paste(sample_split$spots, collapse = ", "), "\n")
cat("Samples used for reference:", paste(sample_split$reference, collapse = ", "), "\n")