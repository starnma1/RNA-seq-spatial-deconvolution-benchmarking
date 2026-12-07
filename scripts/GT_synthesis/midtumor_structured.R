# Deterministic ground-truth (GT) simulation: MID-complexity tumor (major cell types)
# Uses a single irregular, multi-lobed tumor mass instead of a clean ellipse.
# Output: saves outputs/GT_tumor_mid.rds only; prints proportion and dominant-type maps.
suppressPackageStartupMessages(library(ggplot2))

# ---- 1. Config & zone compositions ------------------------------------------
cfg <- list(
  condition = "tumor_mid",
  n_rows    = 50,
  n_cols    = 60,
  epi_depth = 6,
  smooth    = 0.8,
  tumor_cx  = 34,
  tumor_cy  = 25,
  tumor_r0  = 9.5,
  out_dir   = "data/GT"
)

cell_types <- c("Cancer Epithelial", "Normal Epithelial", "CAFs",
                "T-cells", "Myeloid", "Endothelial")

# Rows: normal_epi, stroma_bg, peritumoral, tumor_core (sum to 1)
zone_means <- rbind(
  normal_epi  = c(0.00, 0.86, 0.04, 0.05, 0.03, 0.02),
  stroma_bg   = c(0.00, 0.02, 0.58, 0.14, 0.12, 0.14),
  peritumoral = c(0.18, 0.02, 0.34, 0.20, 0.16, 0.10),
  tumor_core  = c(0.76, 0.00, 0.10, 0.05, 0.06, 0.03)
)
colnames(zone_means) <- cell_types
stopifnot(all(abs(rowSums(zone_means) - 1) < 1e-8))

# ---- 2. Geometry & GT construction ------------------------------------------
# Organic lobed radius: varies smoothly with angle theta around (cx, cy)
lobed_radius <- function(dx, dy, r0, amp1 = 0.22, amp2 = 0.14, amp3 = 0.08) {
  theta <- atan2(dy, dx)
  r0 * (1 +
          amp1 * sin(3 * theta + 0.6) +
          amp2 * cos(5 * theta - 1.1) +
          amp3 * sin(7 * theta + 2.0))
}

build_gt <- function(cfg, zone_means) {
  coords <- expand.grid(x = seq_len(cfg$n_cols), y = seq_len(cfg$n_rows))
  epi_y <- cfg$epi_depth + 1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)
  
  # Slight vertical stretch (1.15x on y) + angular lobing for an irregular contour
  dx <- coords$x - cfg$tumor_cx
  dy <- (coords$y - cfg$tumor_cy) / 1.15
  dist <- sqrt(dx^2 + dy^2)
  r_bound <- lobed_radius(dx, dy, cfg$tumor_r0)
  d_norm <- dist / pmax(r_bound, 1e-6)
  
  keep_top <- coords$y <= 3
  tau <- max(cfg$smooth, 1e-6)
  sig <- function(z) 1 / (1 + exp(-z))
  
  epi_w <- ifelse(keep_top, 1, sig((epi_y - coords$y) / tau))
  tumor_core_w <- ifelse(keep_top, 0, sig((1.0 - d_norm) / (0.25 * tau)))
  rim_w <- ifelse(keep_top, 0, exp(-0.5 * ((d_norm - 1.16) / 0.20)^2))
  bg_w <- pmax(0, 1 - pmax(epi_w, tumor_core_w, rim_w))
  
  w <- cbind(
    normal_epi  = epi_w,
    stroma_bg   = bg_w,
    peritumoral = rim_w,
    tumor_core  = tumor_core_w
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
    labs(title = "GT design (mid-complexity tumor): proportion per cell type")
)

dom <- data.frame(
  gt$coords,
  dominant = factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
)
print(
  base_plot(dom) +
    geom_tile(aes(fill = dominant)) +
    scale_fill_brewer(palette = "Set2", name = NULL, drop = FALSE) +
    labs(title = "GT design (mid-complexity tumor): dominant cell type")
)

# ---- 4. Summary -------------------------------------------------------------
cat("Grid:", cfg$n_rows, "x", cfg$n_cols, "=", nrow(P), "spots\n")
cat("\nMean proportion per cell type (design):\n")
print(round(colMeans(P), 3))