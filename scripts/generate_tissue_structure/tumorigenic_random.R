# Spatially randomized cancer biopsy simulation (BCC-like setup)
# Preserves fine-grid boundary mixing and Dirichlet spot compositions from
# simulate_skin_tumor.R, but permutes spot locations across the grid.
# Output: displayed heatmaps and console summary only (no files saved).
library(ggplot2)

# ---- 1. Parameters ----------------------------------------------------------
set.seed(7)
n_rows <- 30; n_cols <- 40     # spot grid (row 1 = skin surface), grid units
f <- 4                         # fine pixels per spot side (for boundary mixing)
concentration <- 30            # Dirichlet concentration (higher = less spot noise)

cell_types <- c("Keratinocyte", "Fibroblast", "Endothelial", "Immune", "Adipocyte", "Tumor")
classes    <- c("Epidermis", "Dermis", "Subcutis", "Tumor region", "Stroma")

class_means <- rbind(
  Epidermis      = c(0.92, 0.00, 0.00, 0.08, 0.00, 0.00),
  Dermis         = c(0.03, 0.65, 0.17, 0.13, 0.02, 0.00),
  Subcutis       = c(0.00, 0.10, 0.08, 0.04, 0.78, 0.00),
  `Tumor region` = c(0.05, 0.05, 0.04, 0.10, 0.00, 0.76),
  Stroma         = c(0.00, 0.42, 0.20, 0.33, 0.02, 0.03))
colnames(class_means) <- cell_types
stopifnot(abs(rowSums(class_means) - 1) < 1e-8)

# ---- 2. Fine-grid geometry (reference before randomization) -----------------
fine <- expand.grid(fx = seq_len(n_cols * f), fy = seq_len(n_rows * f))
u <- (fine$fx - 0.5) / f
v <- (fine$fy - 0.5) / f

b_epi <- 4  + 1.2 * sin(2 * pi * u / 9) + 0.4 * sin(2 * pi * u / 4.3 + 2)
b_sub <- 22 + 1.5 * sin(2 * pi * u / 25 + 1) + 0.6 * sin(2 * pi * u / 7 + 0.5)

tc <- c(x = 20, y = 9); tr <- c(x = 9, y = 7); stroma_r <- 1.35
theta <- atan2((v - tc["y"]) / tr["y"], (u - tc["x"]) / tr["x"])
r <- sqrt(((u - tc["x"]) / tr["x"])^2 + ((v - tc["y"]) / tr["y"])^2) /
  (1 + 0.15 * sin(3 * theta) + 0.10 * sin(5 * theta + 1))

fine_class <- ifelse(v <= b_epi, "Epidermis", ifelse(v <= b_sub, "Dermis", "Subcutis"))
in_dermis_or_lower_epi <- v > 2
fine_class[r < stroma_r & fine_class %in% c("Dermis", "Epidermis") & in_dermis_or_lower_epi] <- "Stroma"
fine_class[r < 1 & in_dermis_or_lower_epi] <- "Tumor region"

# ---- 3. Aggregate to spots + spot-level noise -------------------------------
fine$spot <- (ceiling(fine$fy / f) - 1) * n_cols + ceiling(fine$fx / f)
fine_mean <- class_means[fine_class, ]
spot_mean <- rowsum(fine_mean, fine$spot) / (f * f)

coords <- expand.grid(x = seq_len(n_cols), y = seq_len(n_rows))
maj <- tapply(fine_class, fine$spot, function(z) names(which.max(table(z))))
ref_class <- factor(maj[as.character(seq_len(nrow(coords)))], levels = classes)

rdirichlet1 <- function(alpha) { g <- rgamma(length(alpha), shape = alpha); g / sum(g) }
P_structured <- t(apply(spot_mean, 1, function(m) rdirichlet1(concentration * m)))
dimnames(P_structured) <- list(NULL, cell_types)

# Randomly permute spot compositions across the grid
perm_idx <- sample.int(nrow(coords))
P <- P_structured[perm_idx, , drop = FALSE]
rownames(P) <- NULL
coords$source_class <- ref_class[perm_idx]

P_array <- array(0, dim = c(n_rows, n_cols, length(cell_types)),
                 dimnames = list(NULL, NULL, cell_types))
for (k in seq_along(cell_types)) P_array[cbind(coords$y, coords$x, k)] <- P[, k]

# ---- 4. Checks --------------------------------------------------------------
stopifnot(all(P >= 0),
          all(abs(rowSums(P) - 1) < 1e-8),
          all(abs(apply(P_array, c(1, 2), sum) - 1) < 1e-8),
          all(abs(colSums(P) - colSums(P_structured)) < 1e-8))

# ---- 5. Visualisation (display only) ----------------------------------------
base_plot <- function(df) ggplot(df, aes(x, y)) +
  scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_fixed() + labs(x = "lateral position", y = "depth") + theme_minimal(base_size = 11)

long <- do.call(rbind, lapply(cell_types, function(ct)
  data.frame(coords[, c("x", "y")], cell_type = factor(ct, levels = cell_types), proportion = P[, ct])))
p_types <- base_plot(long) + geom_tile(aes(fill = proportion)) +
  scale_fill_viridis_c(limits = c(0, 1)) + facet_wrap(~cell_type, ncol = 2)
print(p_types)

dominant <- factor(cell_types[max.col(P, ties.method = "first")], levels = cell_types)
ov <- rbind(
  data.frame(coords[, c("x", "y")], panel = "Source class (permuted)", cls = as.character(coords$source_class)),
  data.frame(coords[, c("x", "y")], panel = "Dominant cell type",      cls = as.character(dominant)))
ov$panel <- factor(ov$panel, levels = c("Source class (permuted)", "Dominant cell type"))
ov$cls <- factor(ov$cls, levels = c(classes, cell_types))
cols <- c(Epidermis = "#7b3294", Dermis = "#f4a6b8", Subcutis = "#ffe08a", `Tumor region` = "#1b7837", Stroma = "#9ecae1",
          Keratinocyte = "#8c2d78", Fibroblast = "#e7718d", Endothelial = "#c0392b",
          Immune = "#2c7fb8", Adipocyte = "#f2c14e", Tumor = "#4d9221")
p_over <- base_plot(ov) + geom_tile(aes(fill = cls)) +
  scale_fill_manual(values = cols, name = NULL, breaks = names(cols)) + facet_wrap(~panel)
print(p_over)

# ---- 6. Summary -------------------------------------------------------------
cat("Global mean proportions (identical to structured tumor run):\n")
print(round(colMeans(P), 3))
cat("\nSpots with tumor proportion > 0.5:", sum(P[, "Tumor"] > 0.5),
    "| mixed spots (max proportion < 0.6):", sum(apply(P, 1, max) < 0.6), "of", nrow(P), "\n")