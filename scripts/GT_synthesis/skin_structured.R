# Deterministic ground-truth (GT) simulation: baseline skin (50x60 grid, 3,000 spots)
# Output: saves rds only; prints proportion and dominant-type maps.


# ---- 0. setup ---------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))

# ---- 1. Config & zone compositions ------------------------------------------
cfg <- list(
  condition = "skin",
  n_rows    = 50,        # y-dim of plate
  n_cols    = 60,        # x-dim of plate
  epi_depth = 6,         # mean epidermis depth (rows)
  smooth    = 0.8,       # transition width (rows)
  out_dir   = "data/GT"
)


# 5 relevant cell types for which we have ref transcriptomic profile
# (s. script "skin_exploration.R" in ../ref_transcriptomic_profiles)
cell_types <- c("Suprabasal keratinocytes", "Basal keratinocytes",
                "Fibroblasts", "T cells", "VEC")


# spatial comparatmentalization
# and definition of cell type abundances for each layer
# order "Suprabasal keratinocytes","Basal keratinocytes","Fibroblasts", "T cells", "VEC"
zone_means <- rbind(
  suprabasal = c(0.90, 0.08, 0.00, 0.02, 0.00),
  basal      = c(0.25, 0.60, 0.08, 0.04, 0.03),
  papillary  = c(0.00, 0.02, 0.55, 0.20, 0.23),
  reticular  = c(0.00, 0.00, 0.80, 0.10, 0.10)
)
colnames(zone_means) <- cell_types

# sanity check that all layers are composition (relative abundances)
stopifnot(all(abs(rowSums(zone_means) - 1) < 1e-8))

# ---- 2. Geometry & GT construction ------------------------------------------
build_gt <- function(cfg, zone_means) {

  # All (x, y) pixel positions of the grid, one row per pixel (x varies fastest)
  coords <- expand.grid(x = seq_len(cfg$n_cols),
                        y = seq_len(cfg$n_rows))
  
  # wavy dermal-epidermal junction
  # at each pixel's x position, base depth + two sine waves (periods 9 and 23 px) to mimic rete ridges
  junction <- cfg$epi_depth + 1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)
  
  # Signed distance of each pixel from the junction (in px):
  # s < 0: above junction (epidermis), s > 0: below junction (dermis)
  s <- coords$y - junction
  
  # Width of the soft transitions between zones (floored to avoid division by 0)
  tau <- max(cfg$smooth, 1e-6)
  
  # Logistic sigmoid: smooth step from 0 to 1
  sig <- function(z) 1 / (1 + exp(-z))
  
  # Unnormalised "membership weight" of each pixel in each zone (one column per zone)
  w <- cbind(
    # ~1 when more than 2 px above the junction, fades to 0 towards it
    suprabasal = sig((-s - 2.0) / tau),
    # Gaussian band centred 0.5 px above the junction, SD 1.5 px
    basal      = exp(-0.5 * ((s + 0.5) / 1.5)^2),
    # Gaussian band centred 4 px below the junction, SD 3 px
    papillary  = exp(-0.5 * ((s - 4.0) / 3.0)^2),
    # ~1 when more than 8 px below the junction (deeper, wider transition)
    reticular  = sig((s - 8.0) / (2 * tau))
  )
  # Normalise each row so the zone weights of a pixel sum to 1
  w <- w / rowSums(w)
  
  # Cell-type proportions per pixel = weighted mix of the zone compositions
  # (pixels x zones) %*% (zones x cell types) -> (pixels x cell types)
  P <- w %*% zone_means
  colnames(P) <- colnames(zone_means)
  
  # Same information reshaped as a 3D array [row (y), column (x), cell type]
  P_array <- array(0, dim = c(cfg$n_rows, cfg$n_cols, ncol(P)),
                   dimnames = list(NULL, NULL, colnames(P)))
  # For each cell type k, fill the layer by matrix indexing with (y, x, k) triplets
  for (k in seq_len(ncol(P))) P_array[cbind(coords$y, coords$x, k)] <- P[, k]
  
  # Return the ground truth ("gt") as a list
  list(
    condition  = cfg$condition,   # label of the simulated condition
    coords     = coords,          # pixel coordinates
    P          = P,               # long format: pixels x cell types
    P_array    = P_array,         # image format: y x x x cell types
    cell_types = colnames(P),
    config     = cfg              # keep the settings for reproducibility
  )
}

# Build the ground truth with the given settings and zone compositions
gt <- build_gt(cfg, zone_means)
P <- gt$P

# Sanity checks (script stops if any fails):
stopifnot(
  all(P >= 0),                                         # no negative proportions
  all(abs(rowSums(P) - 1) < 1e-8),                     # each pixel's proportions sum to 1
  all(abs(apply(gt$P_array, c(1, 2), sum) - 1) < 1e-8) # same holds in the array (also verifies it was filled completely)
)

dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(gt, file.path(cfg$out_dir, sprintf("GT_%s.rds", cfg$condition)))





# ---- 3. Visualisation (print only) ------------------------------------------
base_plot <- function(df) {
  ggplot(df, aes(x, y)) +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +
    coord_fixed() +
    labs(x = "lateral position", y = "depth") +
    theme_minimal(base_size = 11)
}

long <- do.call(rbind, lapply(cell_types, function(ct) {
  data.frame(gt$coords, cell_type = factor(ct, levels = cell_types),
             proportion = P[, ct])
}))
print(
  base_plot(long) +
    geom_tile(aes(fill = proportion)) +
    scale_fill_viridis_c(limits = c(0, 1)) +
    facet_wrap(~cell_type, ncol = 3) +
    labs(title = "GT design (skin): proportion per cell type")
)

dom <- data.frame(
  gt$coords,
  dominant = factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
)
print(
  base_plot(dom) +
    geom_tile(aes(fill = dominant)) +
    scale_fill_brewer(palette = "Set2", name = NULL, drop = FALSE) +
    labs(title = "GT design (skin): dominant cell type")
)

# ---- 4. Summary -------------------------------------------------------------
cat("Grid:", cfg$n_rows, "x", cfg$n_cols, "=", nrow(P), "spots\n")
cat("\nMean proportion per cell type (design):\n")
print(round(colMeans(P), 3))

