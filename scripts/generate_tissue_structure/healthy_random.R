# Spatially randomized baseline simulation for sagittal skin section
# Preserves the spot proportion pool from simulate_skin.R, but permutes spot locations
# so spatial structure is removed while global cell-type composition stays matched.
# Output: displayed heatmaps and console summary only (no files saved).
library(ggplot2)

# ---- 1. Parameters ----------------------------------------------------------
set.seed(42)
n_rows <- 30            # depth (row 1 = skin surface), in grid units
n_cols <- 40            # lateral position
concentration <- 30     # Dirichlet concentration: higher = less spot-to-spot noise

cell_types <- c("Keratinocyte", "Fibroblast", "Endothelial", "Immune", "Adipocyte")
layers     <- c("Epidermis", "Dermis", "Subcutis")

layer_means <- rbind(
  Epidermis = c(0.92, 0.00, 0.00, 0.08, 0.00),
  Dermis    = c(0.03, 0.65, 0.17, 0.13, 0.02),
  Subcutis  = c(0.00, 0.10, 0.08, 0.04, 0.78))
colnames(layer_means) <- cell_types
stopifnot(all(abs(rowSums(layer_means) - 1) < 1e-8))

# ---- 2. Tissue geometry (reference layers before randomization) ---------------
coords <- expand.grid(x = seq_len(n_cols), y = seq_len(n_rows))

b_epi <- 4  + 1.2 * sin(2 * pi * coords$x / 9)
b_sub <- 22 + 1.5 * sin(2 * pi * coords$x / 25 + 1)

ref_layer <- factor(
  ifelse(coords$y <= b_epi, layers[1],
         ifelse(coords$y <= b_sub, layers[2], layers[3])),
  levels = layers)

# ---- 3. Cell type proportions + spatial permutation -------------------------
rdirichlet1 <- function(alpha) {
  g <- rgamma(length(alpha), shape = alpha)
  g / sum(g)
}

P_structured <- t(sapply(as.character(ref_layer),
                         function(l) rdirichlet1(concentration * layer_means[l, ])))
dimnames(P_structured) <- list(NULL, cell_types)

# Randomly permute spot rows across the (x, y) grid
perm_idx <- sample.int(nrow(coords))
P <- P_structured[perm_idx, , drop = FALSE]
rownames(P) <- NULL
coords$source_layer <- ref_layer[perm_idx]

P_array <- array(0, dim = c(n_rows, n_cols, length(cell_types)),
                 dimnames = list(NULL, NULL, cell_types))
for (k in seq_along(cell_types)) P_array[cbind(coords$y, coords$x, k)] <- P[, k]

# ---- 4. Checks --------------------------------------------------------------
stopifnot(all(P >= 0),
          all(abs(rowSums(P) - 1) < 1e-8),
          all(abs(apply(P_array, c(1, 2), sum) - 1) < 1e-8),
          all(abs(colSums(P) - colSums(P_structured)) < 1e-8))

# ---- 5. Visualisation (display only) ----------------------------------------
base_plot <- function(df) {
  ggplot(df, aes(x, y)) +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +
    coord_fixed() +
    labs(x = "lateral position", y = "depth") +
    theme_minimal(base_size = 11)
}

long <- do.call(rbind, lapply(cell_types, function(ct)
  data.frame(coords[, c("x", "y")], cell_type = ct, proportion = P[, ct])))
long$cell_type <- factor(long$cell_type, levels = cell_types)

p_types <- base_plot(long) +
  geom_tile(aes(fill = proportion)) +
  scale_fill_viridis_c(limits = c(0, 1)) +
  facet_wrap(~cell_type, ncol = 2)
print(p_types)

dominant <- factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
overview <- rbind(
  data.frame(coords[, c("x", "y")], panel = "Source layer (permuted)", class = as.character(coords$source_layer)),
  data.frame(coords[, c("x", "y")], panel = "Dominant cell type", class = as.character(dominant)))
overview$class <- factor(overview$class, levels = c(layers, cell_types))
overview$panel <- factor(overview$panel, levels = c("Source layer (permuted)", "Dominant cell type"))

cols <- c(Epidermis = "#7b3294", Dermis = "#f4a6b8", Subcutis = "#ffe08a",
          Keratinocyte = "#8c2d78", Fibroblast = "#e7718d", Endothelial = "#c0392b",
          Immune = "#2c7fb8", Adipocyte = "#f2c14e")
p_over <- base_plot(overview) +
  geom_tile(aes(fill = class)) +
  scale_fill_manual(values = cols, name = NULL) +
  facet_wrap(~panel)
print(p_over)

# ---- 6. Summary -------------------------------------------------------------
cat("Global mean proportions (identical to structured run):\n")
print(round(colMeans(P), 3))
cat("\nMean proportions by y-depth tercile (flattened by randomization):\n")
depth_band <- cut(coords$y, breaks = 3, labels = c("Top", "Middle", "Bottom"))
print(round(rowsum(P, depth_band) / as.vector(table(depth_band)), 3))
