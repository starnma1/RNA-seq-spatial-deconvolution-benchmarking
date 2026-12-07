# Deterministic ground-truth (GT) simulation: HIGH-complexity tumor (minor cell types)
# Uses multiple distinct, irregularly lobed tumor nests with subtype shifts across foci.
# Output: saves outputs/GT_tumor_high.rds only; prints proportion and dominant-type maps.
suppressPackageStartupMessages(library(ggplot2))

# ---- 1. Config & zone compositions ------------------------------------------
cfg <- list(
  condition = "tumor_high",
  n_rows    = 50,
  n_cols    = 60,
  epi_depth = 6,
  smooth    = 0.7,
  out_dir   = "data/GT"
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
stopifnot(all(abs(rowSums(zone_means) - 1) < 1e-8))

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

build_gt <- function(cfg, zone_means) {
  coords <- expand.grid(x = seq_len(cfg$n_cols), y = seq_len(cfg$n_rows))
  epi_y <- cfg$epi_depth + 1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)
  keep_top <- coords$y <= 3
  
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
  
  epi_w <- ifelse(keep_top, 1, sig((epi_y - coords$y) / tau))
  luma_nest_w  <- ifelse(keep_top, 0, sig((1.0 - d_luma_min) / (0.22 * tau)))
  basal_nest_w <- ifelse(keep_top, 0, sig((1.0 - d_basal_min) / (0.22 * tau)))
  front_w <- ifelse(keep_top, 0, exp(-0.5 * ((d_any_min - 1.18) / 0.18)^2))
  quiet_w <- pmax(0, 1 - pmax(epi_w, luma_nest_w, basal_nest_w, front_w))
  
  w <- cbind(
    luminal_epi        = epi_w,
    stroma_quiet       = quiet_w,
    invasive_front     = front_w,
    luma_nest          = luma_nest_w,
    basal_cycling_nest = basal_nest_w
  )
  w <- w / rowSums(w)
  
  P <- w %*% zone_means
  colnames(P) <- colnames(zone_means)
  
  P_array <- array(0, dim = c(cfg$n_rows, cfg$n_cols, ncol(P)),
                   dimnames = list(NULL, NULL, colnames(P)))
  for (k in seq_len(ncol(P))) P_array[cbind(coords$y, coords$x, k)] <- P[, k]
  
  list(
    condition  = cfg$condition,
    coords     = coords,
    P          = P,
    P_array    = P_array,
    cell_types = colnames(P),
    config     = cfg
  )
}

gt <- build_gt(cfg, zone_means)
P <- gt$P
stopifnot(all(P >= 0),
          all(abs(rowSums(P) - 1) < 1e-8),
          all(abs(apply(gt$P_array, c(1, 2), sum) - 1) < 1e-8))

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
  data.frame(gt$coords, cell_type = factor(ct, levels = cell_types), proportion = P[, ct])
}))
print(
  base_plot(long) +
    geom_tile(aes(fill = proportion)) +
    scale_fill_viridis_c(limits = c(0, 1)) +
    facet_wrap(~cell_type, ncol = 3) +
    labs(title = "GT design (high-complexity tumor): proportion per cell type")
)

dom <- data.frame(
  gt$coords,
  dominant = factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
)
print(
  base_plot(dom) +
    geom_tile(aes(fill = dominant)) +
    scale_fill_brewer(palette = "Set3", name = NULL, drop = FALSE) +
    labs(title = "GT design (high-complexity tumor): dominant cell type")
)

# ---- 4. Summary -------------------------------------------------------------
cat("Grid:", cfg$n_rows, "x", cfg$n_cols, "=", nrow(P), "spots\n")
cat("\nMean proportion per cell type (design):\n")
print(round(colMeans(P), 3))