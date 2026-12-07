# Cancer biopsy simulation: sagittal skin section with a nodular tumor (BCC-like)
# Extends simulate_skin.R: + Tumor cell type, + peritumoral stroma, + mixed boundary spots
# (layers are drawn on a fine pixel grid, then averaged into spots).
# Output: displayed heatmaps and console summary only (no files saved).
library(ggplot2)

# ---- 1. Parameters ----------------------------------------------------------
set.seed(7)
n_rows <- 30; n_cols <- 40     # spot grid (row 1 = skin surface), grid units
f <- 4                         # fine pixels per spot side (for boundary mixing)
concentration <- 30            # Dirichlet concentration (higher = less spot noise)

cell_types <- c("Keratinocyte", "Fibroblast", "Endothelial", "Immune", "Adipocyte", "Tumor")
classes    <- c("Epidermis", "Dermis", "Subcutis", "Tumor region", "Stroma")

# Mean composition per fine-pixel class (rows sum to 1); hand-chosen assumptions
class_means <- rbind(
  Epidermis = c(0.92, 0.00, 0.00, 0.08, 0.00, 0.00),
  Dermis    = c(0.03, 0.65, 0.17, 0.13, 0.02, 0.00),
  Subcutis  = c(0.00, 0.10, 0.08, 0.04, 0.78, 0.00),
  `Tumor region` = c(0.05, 0.05, 0.04, 0.10, 0.00, 0.76),
  Stroma    = c(0.00, 0.42, 0.20, 0.33, 0.02, 0.03))   # peritumoral: CAFs, immune infiltrate, vessels
colnames(class_means) <- cell_types
stopifnot(abs(rowSums(class_means) - 1) < 1e-8)

# ---- 2. Fine-grid geometry --------------------------------------------------
fine <- expand.grid(fx = seq_len(n_cols * f), fy = seq_len(n_rows * f))
u <- (fine$fx - 0.5) / f       # lateral position in spot units
v <- (fine$fy - 0.5) / f       # depth in spot units

# Layer boundaries: sine waves plus a smaller second harmonic (less regular)
b_epi <- 4  + 1.2 * sin(2 * pi * u / 9) + 0.4 * sin(2 * pi * u / 4.3 + 2)
b_sub <- 22 + 1.5 * sin(2 * pi * u / 25 + 1) + 0.6 * sin(2 * pi * u / 7 + 0.5)

# Tumor nodule: irregular ellipse that buds down from the epidermis.
# r < 1 inside tumor; stroma = ring around it (r between 1 and `stroma_r`).
tc <- c(x = 20, y = 9); tr <- c(x = 9, y = 7); stroma_r <- 1.35
theta <- atan2((v - tc["y"]) / tr["y"], (u - tc["x"]) / tr["x"])
r <- sqrt(((u - tc["x"]) / tr["x"])^2 + ((v - tc["y"]) / tr["y"])^2) /
  (1 + 0.15 * sin(3 * theta) + 0.10 * sin(5 * theta + 1))

fine_class <- ifelse(v <= b_epi, "Epidermis", ifelse(v <= b_sub, "Dermis", "Subcutis"))
in_dermis_or_lower_epi <- v > 2                                   # keep top 2 rows as intact epidermis
fine_class[r < stroma_r & fine_class %in% c("Dermis", "Epidermis") & in_dermis_or_lower_epi] <- "Stroma"
fine_class[r < 1 & in_dermis_or_lower_epi] <- "Tumor region"

# ---- 3. Aggregate to spots (mixed boundary spots) ---------------------------
fine$spot <- (ceiling(fine$fy / f) - 1) * n_cols + ceiling(fine$fx / f)  # spot index
fine_mean <- class_means[fine_class, ]
spot_mean <- rowsum(fine_mean, fine$spot) / (f * f)                      # N x K, rows sum to 1

coords <- expand.grid(x = seq_len(n_cols), y = seq_len(n_rows))          # same ordering as spot index
# Majority class per spot (for the overview plot)
maj <- tapply(fine_class, fine$spot, function(z) names(which.max(table(z))))
coords$class <- factor(maj[as.character(seq_len(nrow(coords)))], levels = classes)

# ---- 4. Spot-level noise ----------------------------------------------------
# Dirichlet around the spot mean (normalised gammas; a mean of 0 stays exactly 0)
rdirichlet1 <- function(alpha) { g <- rgamma(length(alpha), shape = alpha); g / sum(g) }
P <- t(apply(spot_mean, 1, function(m) rdirichlet1(concentration * m)))
dimnames(P) <- list(NULL, cell_types)

P_array <- array(0, dim = c(n_rows, n_cols, length(cell_types)),
                 dimnames = list(NULL, NULL, cell_types))
for (k in seq_along(cell_types)) P_array[cbind(coords$y, coords$x, k)] <- P[, k]

# ---- 5. Checks --------------------------------------------------------------
stopifnot(all(P >= 0), all(abs(rowSums(P) - 1) < 1e-8),
          all(abs(apply(P_array, c(1, 2), sum) - 1) < 1e-8))

# ---- 6. Visualisation (display only) ----------------------------------------
base_plot <- function(df) ggplot(df, aes(x, y)) +
  scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_fixed() + labs(x = "lateral position", y = "depth") + theme_minimal(base_size = 11)

# 6a. One heatmap per cell type (shared 0-1 scale)
long <- do.call(rbind, lapply(cell_types, function(ct)
  data.frame(coords[, c("x", "y")], cell_type = factor(ct, levels = cell_types), proportion = P[, ct])))
p_types <- base_plot(long) + geom_tile(aes(fill = proportion)) +
  scale_fill_viridis_c(limits = c(0, 1)) + facet_wrap(~cell_type, ncol = 2)
print(p_types)

# 6b. Majority class and dominant cell type
dominant <- factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
ov <- rbind(
  data.frame(coords[, c("x", "y")], panel = "Majority tissue class", cls = as.character(coords$class)),
  data.frame(coords[, c("x", "y")], panel = "Dominant cell type",   cls = as.character(dominant)))
ov$panel <- factor(ov$panel, levels = c("Majority tissue class", "Dominant cell type"))
ov$cls <- factor(ov$cls, levels = c(classes, cell_types))
cols <- c(Epidermis = "#7b3294", Dermis = "#f4a6b8", Subcutis = "#ffe08a", `Tumor region` = "#1b7837", Stroma = "#9ecae1",
          Keratinocyte = "#8c2d78", Fibroblast = "#e7718d", Endothelial = "#c0392b",
          Immune = "#2c7fb8", Adipocyte = "#f2c14e", Tumor = "#4d9221")
p_over <- base_plot(ov) + geom_tile(aes(fill = cls)) +
  scale_fill_manual(values = cols, name = NULL, breaks = names(cols)) + facet_wrap(~panel)
print(p_over)

# ---- 7. Summary -------------------------------------------------------------
cat("Spots per majority class:\n"); print(table(coords$class))
cat("\nSpots with tumor proportion > 0.5:", sum(P[, "Tumor"] > 0.5),
    "| mixed spots (max proportion < 0.6):", sum(apply(P, 1, max) < 0.6), "of", nrow(P), "\n")

