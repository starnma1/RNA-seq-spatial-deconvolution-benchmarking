# Simulated data with known ground truth: healthy skin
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
  condition = "skin",
  n_rows    = 50,        # y-dim of grid (depth)
  n_cols    = 60,        # x-dim of grid (lateral)
  epi_depth = 6,         # mean epidermis depth (rows)
  smooth    = 0.8,       # transition width (rows)
  ref_file  = "data/ref_transcriptomic_profiles/Skin/skin_face_counts.rds",
  label_col = "celltypes",   # colData column with cell type names
  sample_col = "sample",    # colData column used to split samples (spots vs. reference)
  min_cells = 50,            # min. cells per cell type on each side of the split
  gt_dir    = "data/GT",
  spe_dir   = "data/SPE",
  seed      = 1
)

# 5 healthy skin cell types, for which we have reference transcriptomic profiles in the rds files
# (located in data/ref_transcriptomic/profiles/Skin)
cell_types <- c(
  "Suprabasal keratinocytes", "Basal keratinocytes",
  "Fibroblasts", "T cells", "VEC"
)

# zone-level structure of skin biopsy sample
# Rows = zones, Columns = cell types
# each row sums to 1, i.e. relative abundances/proportions)
zone_means <- rbind(
  suprabasal = c(0.90, 0.08, 0.00, 0.02, 0.00),
  basal      = c(0.25, 0.60, 0.08, 0.04, 0.03),
  papillary  = c(0.00, 0.02, 0.55, 0.20, 0.23),
  reticular  = c(0.00, 0.00, 0.80, 0.10, 0.10)
)
colnames(zone_means) <- cell_types

# sanity checks
stopifnot(
  all(zone_means >= 0), # no negative proportions (elements)
  all(abs(rowSums(zone_means) - 1) < 1e-8) # all zones relative proportions summing to 1
)

# ---- 2. Geometry & GT construction ------------------------------------------
build_design <- function(cfg, zone_means) {
  
  # matrix storing spot - location (xy-coord) mapping
  coords <- expand.grid(
    x = seq_len(cfg$n_cols),
    y = seq_len(cfg$n_rows)
  )
  
  # Wavy dermal-epidermal junction
  
  # depth y as a function of lateral x (two sinusoids with different )
  junction <- cfg$epi_depth +
    1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)
  
  # signed distance from junction: s < 0 = above (epidermis), s > 0 = below (dermis)
  s <- coords$y - junction
  tau <- max(cfg$smooth, 1e-6)
  sig <- function(z) 1 / (1 + exp(-z))
  
  # weighing zones according to distance from dermal-epidermal junction
  w <- cbind(
    suprabasal = sig((-s - 2.0) / tau),
    basal      = exp(-0.5 * ((s + 0.5) / 1.5)^2),
    papillary  = exp(-0.5 * ((s - 4.0) / 3.0)^2),
    reticular  = sig((s - 8.0) / (2 * tau))
  )
  
  # sanity check for exclusively non-negative proportions
  rs <- rowSums(w)
  stopifnot(all(rs > 0))
  
  # normalize weights
  w <- w / rs
  
  # outputs
  # - coords matrix (spots x location, dim 3000 x 2)
  # - weight matrix used to compute GT matrix P
  # - GT matrix P (spots x cell types, dim 3000 x 5)
  list(coords = coords, w = w, P = w %*% zone_means)
}

# call function on specified cfg and zone_means (specified at top of script)
design   <- build_design(cfg, zone_means)

# extract individual elements from generated GT
coords   <- design$coords
P_design <- design$P





# ---- 3. Load the reference cells --------------------------------------------

# reproducibility
set.seed(cfg$seed)

# import reference transcriptomic profiles
sce <- readRDS(cfg$ref_file)

# sanity check that there is an entry on cell types in the ref transcriptomic profiles file
stopifnot(cfg$label_col %in% colnames(colData(sce)))

# adjust label of cell type
sce$cell_type <- as.character(colData(sce)[[cfg$label_col]])

# uniform sample column (skin: samples, tumor: patients), used for the split in step 4
stopifnot(cfg$sample_col %in% colnames(colData(sce)))
sce$sample <- as.character(colData(sce)[[cfg$sample_col]])

# sanity check that all cell types used in simulation have available ref transcriptomic profile
stopifnot(all(cell_types %in% sce$cell_type))

sce <- sce[, sce$cell_type %in% cell_types]



# ---- 4. Split by SAMPLE into spot pool and reference set -------------------
# Whole samples go either to the spot pool or to the reference, never to both,
# so the methods are not tested on samples they have already seen.
# (note: unlike the split variable "patient" for the tumor tissues, we here use "sample", since there was no information on patient)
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