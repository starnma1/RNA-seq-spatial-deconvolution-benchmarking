# Deterministic ground-truth (GT) simulation: baseline skin (50x60 grid, 3,000 spots)
# Output: saves rds only; prints proportion and dominant-type maps.
suppressPackageStartupMessages(library(ggplot2))

# ---- 1. Config & zone compositions ------------------------------------------
cfg <- list(
  condition = "skin",
  n_rows    = 50,        # depth (row 1 = skin surface)
  n_cols    = 60,        # lateral position
  epi_depth = 6,         # mean epidermis depth (rows)
  smooth    = 0.8,       # transition width (rows)
  out_dir   = "data/GT"
)

cell_types <- c("Suprabasal keratinocytes", "Basal keratinocytes",
                "Fibroblasts", "T cells", "VEC")

zone_means <- rbind(
  suprabasal = c(0.90, 0.08, 0.00, 0.02, 0.00),
  basal      = c(0.25, 0.60, 0.08, 0.04, 0.03),
  papillary  = c(0.00, 0.02, 0.55, 0.20, 0.23),
  reticular  = c(0.00, 0.00, 0.80, 0.10, 0.10)
)
colnames(zone_means) <- cell_types
stopifnot(all(abs(rowSums(zone_means) - 1) < 1e-8))

# ---- 2. Geometry & GT construction ------------------------------------------
build_gt <- function(cfg, zone_means) {
  coords <- expand.grid(x = seq_len(cfg$n_cols), y = seq_len(cfg$n_rows))
  junction <- cfg$epi_depth + 1.2 * sin(2 * pi * coords$x / 9) +
    0.6 * sin(2 * pi * coords$x / 23 + 1)
  s <- coords$y - junction # < 0: above junction; > 0: below junction
  
  tau <- max(cfg$smooth, 1e-6)
  sig <- function(z) 1 / (1 + exp(-z))
  
  w <- cbind(
    suprabasal = sig((-s - 2.0) / tau),
    basal      = exp(-0.5 * ((s + 0.5) / 1.5)^2),
    papillary  = exp(-0.5 * ((s - 4.0) / 3.0)^2),
    reticular  = sig((s - 8.0) / (2 * tau))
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

