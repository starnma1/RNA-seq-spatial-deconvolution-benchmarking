# Simulated data with known ground truth: MID-complexity tumor (major cell types)
# Uses a single irregular, multi-lobed tumor mass instead of a clean ellipse.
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
  condition = "simple_tumor",
  n_rows    = 50,        # y-dim of grid (depth)
  n_cols    = 60,        # x-dim of grid (lateral)
  epi_depth = 6,         # mean epidermis depth (rows)
  smooth    = 0.8,       # transition width (rows)
  tumor_cx  = 34,        # tumor center x (lateral)
  tumor_cy  = 25,        # tumor center y (depth)
  tumor_r0  = 9.5,       # base tumor radius
  ref_file  = "data/ref_transcriptomic_profiles/Tumor/tumour_counts.rds", # adjust path
  label_col = "celltype_major",
  gt_dir    = "data/GT",
  spe_dir   = "data/SPE",
  seed      = 1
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
stopifnot(all(cell_types %in% sce$cell_type))

sce <- sce[, sce$cell_type %in% cell_types]

# ---- 4. Split cells into spot pool and reference set ------------------------
pool    <- list()
ref_ids <- integer(0)

for (ct in cell_types) {
  ids <- sample(which(sce$cell_type == ct))
  stopifnot(length(ids) >= 2)
  half <- floor(length(ids) / 2)
  pool[[ct]] <- ids[seq_len(half)]
  ref_ids    <- c(ref_ids, ids[(half + 1):length(ids)])
}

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
  cell_types = cell_types,
  cfg        = cfg
)

dir.create(cfg$gt_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$spe_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(gt_bundle, file.path(cfg$gt_dir, sprintf("%s.rds", cfg$condition)))
saveRDS(spe_bundle, file.path(cfg$spe_dir, sprintf("%s.rds", cfg$condition)))

cat("Genes x spots:", dim(spe)[1], "x", dim(spe)[2], "\n")
cat("Saved GT to :", file.path(cfg$gt_dir, sprintf("%s.rds", cfg$condition)), "\n")
cat("Saved SPE to:", file.path(cfg$spe_dir, sprintf("%s.rds", cfg$condition)), "\n")
cat("Mean realized proportion per cell type:\n")
print(round(colMeans(P), 3))