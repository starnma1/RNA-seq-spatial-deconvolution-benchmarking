# Baseline simulation of cell type proportions in a sagittal (vertical) skin section
# Output: ground truth per spot + heatmaps. Run with: Rscript simulate_skin.R


# ---- 0. Setup ---------------------------------------------------------------
library(ggplot2)
  
  # timo: load more packages if needed
  # timo: once structures look good, define output dir and export structures (section 5)



# ---- 1. Parameters ----------------------------------------------------------
set.seed(42)
n_rows <- 30            # depth (row 1 = skin surface), in grid units
n_cols <- 40            # lateral position
concentration <- 30     # Dirichlet concentration: higher = less spot-to-spot noise

cell_types <- c("Keratinocyte", "Fibroblast", "Endothelial", "Immune", "Adipocyte")
layers     <- c("Epidermis", "Dermis", "Subcutis")

# Mean proportions per layer (rows sum to 1). Hand-chosen, not fitted to data.
layer_means <- rbind(
  Epidermis = c(0.92, 0.00, 0.00, 0.08, 0.00),
  Dermis    = c(0.03, 0.65, 0.17, 0.13, 0.02),
  Subcutis  = c(0.00, 0.10, 0.08, 0.04, 0.78))
colnames(layer_means) <- cell_types
stopifnot(all(abs(rowSums(layer_means) - 1) < 1e-8))

# ---- 2. Tissue geometry -----------------------------------------------------
# One row per spot; x = column, y = depth
coords <- expand.grid(x = seq_len(n_cols), y = seq_len(n_rows))

# Wavy layer boundaries (depth as a function of x)
b_epi <- 4  + 1.2 * sin(2 * pi * coords$x / 9)       # epidermis / dermis
b_sub <- 22 + 1.5 * sin(2 * pi * coords$x / 25 + 1)  # dermis / subcutis

coords$layer <- factor(
  ifelse(coords$y <= b_epi, layers[1],
         ifelse(coords$y <= b_sub, layers[2], layers[3])),
  levels = layers)

# ---- 3. Cell type proportions -----------------------------------------------
# Dirichlet draw via normalised gamma variables; a mean of 0 stays exactly 0
rdirichlet1 <- function(alpha) {
  g <- rgamma(length(alpha), shape = alpha)
  g / sum(g)
}

# P: spots x cell types, each row sums to 1
P <- t(sapply(as.character(coords$layer),
              function(l) rdirichlet1(concentration * layer_means[l, ])))
dimnames(P) <- list(NULL, cell_types)

# Same data as a 3D array [depth, lateral, cell type]
P_array <- array(0, dim = c(n_rows, n_cols, length(cell_types)),
                 dimnames = list(NULL, NULL, cell_types))
for (k in seq_along(cell_types)) P_array[cbind(coords$y, coords$x, k)] <- P[, k]

# ---- 4. Checks --------------------------------------------------------------
stopifnot(all(P >= 0),
          all(abs(rowSums(P) - 1) < 1e-8),
          all(abs(apply(P_array, c(1, 2), sum) - 1) < 1e-8))



# ---- 5. Visualisation -------------------------------------------------------
base_plot <- function(df) {
  ggplot(df, aes(x, y)) +
    scale_y_reverse(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +
    coord_fixed() +
    labs(x = "lateral position", y = "depth") +
    theme_minimal(base_size = 11)
}

long <- do.call(rbind, lapply(cell_types, function(ct)
  data.frame(coords, cell_type = ct, proportion = P[, ct])))
long$cell_type <- factor(long$cell_type, levels = cell_types)

p_types <- base_plot(long) +
  geom_tile(aes(fill = proportion)) +
  scale_fill_viridis_c(limits = c(0, 1)) +
  facet_wrap(~cell_type, ncol = 2)
print(p_types)

dominant <- factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
overview <- rbind(
  data.frame(coords[, c("x", "y")], panel = "Layer", class = as.character(coords$layer)),
  data.frame(coords[, c("x", "y")], panel = "Dominant cell type", class = as.character(dominant)))
overview$class <- factor(overview$class, levels = c(layers, cell_types))
overview$panel <- factor(overview$panel, levels = c("Layer", "Dominant cell type"))

cols <- c(Epidermis = "#7b3294", Dermis = "#f4a6b8", Subcutis = "#ffe08a",
          Keratinocyte = "#8c2d78", Fibroblast = "#e7718d", Endothelial = "#c0392b",
          Immune = "#2c7fb8", Adipocyte = "#f2c14e")
p_over <- base_plot(overview) +
  geom_tile(aes(fill = class)) +
  scale_fill_manual(values = cols, name = NULL) +
  facet_wrap(~panel)
print(p_over)


# ---- 7. Summary -------------------------------------------------------------
cat("Spots per layer:\n"); print(table(coords$layer))
cat("\nObserved mean proportions per layer:\n")
print(round(rowsum(P, coords$layer) / as.vector(table(coords$layer)), 3))


base_plot <- function(df) {
  ggplot(df, aes(x, y)) +
    scale_y_reverse(expand = c(0, 0)) +   # surface at the top
    scale_x_continuous(expand = c(0, 0)) +
    coord_fixed() +
    labs(x = "lateral position", y = "depth") +
    theme_minimal(base_size = 11)
}


