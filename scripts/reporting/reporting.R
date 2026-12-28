# =============================================================================
# reporting.R
# Summarises all method runs into figures and one file with the plot data.
#
# Arguments (passed by omnibenchmark):
#   --from-files <lineage.json>   list of all gathered metrics.rds files
#   --output <id>=<path>          one per output declared in benchmark.yaml
#
# Structure:
#   1. Input          arguments, files
#   2. Data tables    per run, per cell type, summary
#   3. Helpers        lookup, statistical tests, plotting
#   4. Figures        runtime, accuracy, abundance, spatial sensitivity, maps
#   5. Save data
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(ggplot2)
  library(patchwork)
})

# 1. Input ====================================================================

## 1.1 Command line arguments -------------------------------------------------
args       <- commandArgs(trailingOnly = TRUE)
from_files <- args[which(args == "--from-files") + 1]
kv         <- args[which(args == "--output") + 1]
outputs    <- setNames(sub("^[^=]*=", "", kv), sub("=.*", "", kv))
stopifnot(length(from_files) == 1, "reporting.data" %in% names(outputs))

## 1.2 Locate and read files --------------------------------------------------
# ob nests output folders by lineage: <data>/<method>/<metrics>/metrics.rds
manifest      <- fromJSON(from_files, simplifyVector = FALSE)
metrics_files <- vapply(manifest$members,
                        function(m) m$files[["metrics.detail"]], character(1))
method_dirs   <- dirname(dirname(metrics_files))
pred_files    <- file.path(method_dirs, "proportions.rds")
gt_files      <- file.path(dirname(method_dirs), "GT.rds")
stopifnot(length(metrics_files) > 0,
          file.exists(c(metrics_files, pred_files, gt_files)))

metrics <- lapply(metrics_files, readRDS)
gts     <- lapply(gt_files, readRDS)

# 2. Data tables ==============================================================

dataset_order <- c("baseline", "shuffled", "complex")
method_order  <- c("CARD", "SPADE")
as_dataset    <- function(x) factor(x, levels = dataset_order)
as_method     <- function(x) factor(x, levels = method_order)

## 2.1 One row per run --------------------------------------------------------
# spot_jsd = base-2 Jensen-Shannon divergence per spot (bits, range 0 to 1)
scalar_df <- do.call(rbind, lapply(metrics, function(m) data.frame(
  dataset    = as_dataset(m$dataset),
  method     = as_method(toupper(m$method)),
  seed       = as.integer(m$seed),
  runtime    = as.numeric(m$runtime_sec),
  global_mae = as.numeric(m$global_mae),
  mean_jsd   = mean(m$spot_jsd, na.rm = TRUE)
)))
if (anyNA(scalar_df$global_mae)) {
  warning("Some runs have NA global MAE (spots without estimate)")
}

## 2.2 One row per run and cell type ------------------------------------------
celltype_df <- do.call(rbind, Map(function(m, gt) {
  cts <- names(m$celltype_mae)
  data.frame(
    dataset    = as_dataset(m$dataset),
    method     = as_method(toupper(m$method)),
    seed       = as.integer(m$seed),
    cell_type  = cts,
    mae        = as.numeric(m$celltype_mae[cts]),
    true_abund = as.numeric(colMeans(as.matrix(gt$P))[cts])
  )
}, metrics, gts))

## 2.3 Mean and SD over seeds -------------------------------------------------
summary_df <- do.call(rbind, lapply(
  split(scalar_df, ~ dataset + method, drop = TRUE),
  function(d) data.frame(
    dataset         = d$dataset[1],
    method          = d$method[1],
    n_seeds         = nrow(d),
    runtime_mean    = mean(d$runtime),
    runtime_sd      = sd(d$runtime),
    global_mae_mean = mean(d$global_mae),
    global_mae_sd   = sd(d$global_mae),
    mean_jsd_mean   = mean(d$mean_jsd),
    mean_jsd_sd     = sd(d$mean_jsd)
  )
))

# 3. Helpers ==================================================================

## 3.1 Lookup -----------------------------------------------------------------
# Index of the run(s) for a dataset and method
runs_of <- function(ds, m) which(scalar_df$dataset == ds & scalar_df$method == m)

# Index of the seed-1 run (used for all spatial maps)
seed1 <- function(ds, m) {
  i <- intersect(runs_of(ds, m), which(scalar_df$seed == 1))
  stopifnot(length(i) == 1)
  i
}

# JSD per spot, averaged over all seeds (vector named by spot)
spot_mean <- function(ds, m) {
  runs  <- metrics[runs_of(ds, m)]
  spots <- names(runs[[1]]$spot_jsd)
  rowMeans(sapply(runs, function(r) r$spot_jsd[spots]), na.rm = TRUE)
}

## 3.2 Statistical tests ------------------------------------------------------
# Runtime, CARD vs SPADE: rank-sum test across seeds (unpaired, because
# seeds only affect the methods' internal randomness)
test_runtime <- function(ds) {
  wilcox.test(scalar_df$runtime[runs_of(ds, "CARD")],
              scalar_df$runtime[runs_of(ds, "SPADE")])$p.value
}

# JSD, CARD vs SPADE: signed-rank test across spots (paired by spot name)
test_jsd <- function(ds) {
  card  <- spot_mean(ds, "CARD")
  spade <- spot_mean(ds, "SPADE")[names(card)]
  message(ds, ": median JSD difference CARD - SPADE = ",
          signif(median(card - spade, na.rm = TRUE), 3))
  wilcox.test(card, spade, paired = TRUE)$p.value
}

# Shuffled vs baseline: one-sided signed-rank test across spots
# (H1: JSD is higher after shuffling)
test_shuffle <- function(m) {
  base <- spot_mean("baseline", m)
  shuf <- spot_mean("shuffled", m)[names(base)]
  message(m, ": median JSD difference shuffled - baseline = ",
          signif(median(shuf - base, na.rm = TRUE), 3))
  wilcox.test(shuf, base, paired = TRUE, alternative = "greater")$p.value
}

## 3.3 Plotting ---------------------------------------------------------------
fmt_p <- function(p) {
  if (is.na(p)) "p = NA" else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
}

# Save a plot only if omnibenchmark requested this output
save_plot <- function(key, plot, width, height) {
  if (key %in% names(outputs)) {
    ggsave(outputs[[key]], plot, width = width, height = height, dpi = 300)
  }
}

# Boxplot per dataset and method (one point per seed) with p-values on top
pvalue_boxplot <- function(y, test_fun, title, ylab, log_y = FALSE) {
  trans <- if (log_y) log10 else identity
  inv   <- if (log_y) function(v) 10^v else identity
  all_v <- trans(scalar_df[[y]])

  # label position (just above the highest point) and text per dataset
  stats <- do.call(rbind, lapply(levels(droplevels(scalar_df$dataset)), function(ds) {
    v <- all_v[scalar_df$dataset == ds]
    data.frame(dataset = as_dataset(ds),
               y       = inv(max(v) + 0.08 * diff(range(v))),
               label   = fmt_p(test_fun(ds)))
  }))

  # axis limits with head room for the labels
  ylim <- if (log_y) {
    10^c(min(all_v) - 0.08 * diff(range(all_v)),
         max(all_v, log10(stats$y)) + 0.18 * diff(range(all_v)))
  } else {
    c(0, 1.18 * max(stats$y))
  }

  p <- ggplot(scalar_df, aes(dataset, .data[[y]], fill = method)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
               size = 1.3, alpha = 0.7) +
    geom_text(data = stats, aes(dataset, y, label = label),
              inherit.aes = FALSE, size = 3.1, vjust = 0) +
    coord_cartesian(ylim = ylim) +
    labs(title = title, x = "Data", y = ylab, fill = "Method") +
    theme_bw()
  if (log_y) p + scale_y_log10() else p
}

# Heatmap of one value per spot
spot_map <- function(coords, values, title, legend, limits) {
  ggplot(data.frame(x = coords[, 1], y = coords[, 2], value = values),
         aes(x, y, fill = value)) +
    geom_tile() +
    coord_equal() +
    scale_fill_viridis_c(limits = limits) +
    labs(title = title, fill = legend) +
    theme_void() +
    theme(plot.title = element_text(size = 9, hjust = 0.5))
}

# 4. Figures ==================================================================

## 4.1 Computational requirements ---------------------------------------------
save_plot("reporting.runtime_plot",
          pvalue_boxplot("runtime", test_runtime, "Computational Requirements",
                         "Runtime (log10(s))", log_y = TRUE),
          7.5, 4.8)

## 4.2 Global accuracy --------------------------------------------------------
save_plot("reporting.spot_jsd_boxplot",
          pvalue_boxplot("mean_jsd", test_jsd, "Global Deconvolution Error",
                         "Mean Spot-Level JSD (bits)"),
          7.5, 4.8)

## 4.3 Sensitivity to cell type abundance -------------------------------------
ct_agg     <- aggregate(cbind(mae, true_abund) ~ dataset + method + cell_type,
                        data = celltype_df, FUN = mean)   # mean over seeds
ct_complex <- subset(ct_agg, dataset == "complex")

# Spearman correlation between abundance and MAE (complex data only)
spearman_df <- do.call(rbind, lapply(method_order, function(m) {
  d    <- subset(ct_complex, method == m)
  test <- suppressWarnings(cor.test(d$true_abund, d$mae, method = "spearman"))
  rho  <- unname(test$estimate)
  data.frame(method = as_method(m), rho = rho, p_val = test$p.value,
             label = sprintf("%s: \u03c1 = %.2f, %s", m, rho, fmt_p(test$p.value)))
}))

abundance_plot <- function(d, title) {
  ggplot(d, aes(true_abund, mae, colour = method)) +
    geom_point(size = 2.6, alpha = 0.9) +
    labs(title = title, x = "Mean Abundance", y = "MAE", colour = "Method") +
    theme_bw()
}

p3_base    <- abundance_plot(subset(ct_agg, dataset == "baseline"),
                             "Baseline (n = 4 cell types)")
p3_complex <- abundance_plot(ct_complex, "Complex (n = 9 cell types)") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              linetype = "dashed", linewidth = 0.7) +
  # header in grey, one line per method in the colour of its points
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, size = 3.1,
           vjust = c(1.5, 3, 4.5),
           colour = c("grey15", scales::hue_pal()(2)),
           label = c("Spearman correlation", spearman_df$label)) +
  labs(y = NULL) +
  guides(colour = "none")

save_plot("reporting.abundance_sensitivity_plot",
          ((p3_base | p3_complex) + plot_layout(guides = "collect")) &
            plot_annotation(title = "Sensitivity to Cell Type Abundance") &
            theme(legend.position = "bottom"),
          11, 5.1)

## 4.4 Sensitivity to spatial information -------------------------------------
# delta JSD = shuffled - baseline

### a) Boxplot: mean delta JSD per seed (seed numbers pair runs for display only)
delta_seed_df <- do.call(rbind, lapply(method_order, function(m) {
  base   <- scalar_df[runs_of("baseline", m), ]
  shuf   <- scalar_df[runs_of("shuffled", m), ]
  seeds  <- sort(intersect(base$seed, shuf$seed))
  data.frame(method = as_method(m), seed = seeds,
             mean_delta_jsd = shuf$mean_jsd[match(seeds, shuf$seed)] -
                              base$mean_jsd[match(seeds, base$seed)])
}))

delta    <- delta_seed_df$mean_delta_jsd
rng      <- diff(range(delta))
label_y  <- max(delta[delta_seed_df$method == "CARD"]) + 0.06 * rng
p4_stats <- data.frame(
  method = as_method(method_order),
  y      = label_y,
  label  = sapply(method_order, function(m) fmt_p(test_shuffle(m)))
)

p_delta_box <- ggplot(delta_seed_df, aes(method, mean_delta_jsd, fill = method)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 1.6, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_text(data = p4_stats, aes(method, y, label = label),
            inherit.aes = FALSE, size = 3, vjust = 0) +
  coord_cartesian(ylim = c(min(delta, 0) - 0.06 * rng,
                           max(delta, label_y) + 0.16 * rng)) +
  labs(x = "Method", y = "Mean \u0394JSD, shuffled \u2212 baseline (bits)", fill = "Method") +
  theme_bw()

### b) Maps: delta JSD per spot (seed 1)
delta_map_df <- do.call(rbind, lapply(method_order, function(m) {
  i_base <- seed1("baseline", m)
  coords <- gts[[i_base]]$coords      # original (unshuffled) positions
  spots  <- rownames(coords)
  data.frame(method = as_method(m), spot = spots,
             x = coords[, 1], y = coords[, 2],
             delta_jsd = as.numeric(metrics[[seed1("shuffled", m)]]$spot_jsd[spots] -
                                    metrics[[i_base]]$spot_jsd[spots]))
}))

d_lim <- max(abs(delta_map_df$delta_jsd), na.rm = TRUE)
p_delta_map <- ggplot(delta_map_df, aes(x, y, fill = delta_jsd)) +
  geom_tile() +
  coord_equal() +
  facet_wrap(~ method, ncol = 2) +
  scale_fill_viridis_c(option = "cividis", limits = c(-d_lim, d_lim),
                       name = "\u0394JSD (bits)") +
  theme_void() +
  theme(strip.text = element_text(face = "bold"))

save_plot("reporting.spatial_sensitivity_plot",
          ((p_delta_box | p_delta_map) + plot_layout(widths = c(1, 1.8))) &
            plot_annotation(title = "Sensitivity to Spatial Information"),
          11.5, 5.1)

## 4.5 Spatial maps of JSD (seed 1; rows = datasets, columns = methods) -------
datasets <- levels(droplevels(scalar_df$dataset))
jsd_runs <- expand.grid(method = method_order, dataset = datasets,
                        stringsAsFactors = FALSE)

jsd_tables <- Map(function(ds, m) {
  i      <- seed1(ds, m)
  coords <- gts[[i]]$coords
  data.frame(dataset = ds, method = m, spot = rownames(coords),
             x = coords[, 1], y = coords[, 2],
             jsd = unname(metrics[[i]]$spot_jsd[rownames(coords)]))
}, jsd_runs$dataset, jsd_runs$method)
jsd_data <- do.call(rbind, unname(jsd_tables))

panels <- lapply(jsd_tables, function(d) {
  spot_map(d[, c("x", "y")], d$jsd, paste(d$dataset[1], d$method[1], sep = " - "),
           "JSD", c(0, max(jsd_data$jsd, na.rm = TRUE)))
})
save_plot("reporting.spot_jsd_maps_plot",
          wrap_plots(unname(panels), ncol = 2) + plot_layout(guides = "collect"),
          7, 9)

## 4.6 Spatial maps of proportions (seed 1; rows = GT, CARD, SPADE) -----------
prop_data <- list()
for (ds in datasets) {
  gt    <- gts[[seed1(ds, "CARD")]]
  spots <- rownames(gt$P)
  types <- colnames(gt$P)

  # list of spot x cell type matrices: ground truth and both predictions
  props <- c(list(GT = gt$P), lapply(setNames(method_order, method_order), function(m) {
    readRDS(pred_files[seed1(ds, m)])$proportions[spots, types]
  }))

  panels <- list()
  for (src in names(props)) {
    values <- props[[src]][spots, types]
    prop_data[[paste(ds, src)]] <- data.frame(
      dataset = ds, method = src, spot = spots,
      x = gt$coords[spots, 1], y = gt$coords[spots, 2],
      cell_type = rep(types, each = length(spots)),
      proportion = as.vector(values), row.names = NULL
    )
    panels <- c(panels, lapply(types, function(ct) {
      spot_map(gt$coords[spots, ], values[, ct], paste(src, ct, sep = ": "),
               "Proportion", c(0, 1))
    }))
  }

  save_plot(paste0("reporting.proportions_", ds),
            wrap_plots(panels, ncol = length(types)) + plot_layout(guides = "collect"),
            2.6 * length(types), 7.5)
}

# 5. Save the data behind all figures =========================================
saveRDS(list(
  per_run        = scalar_df,
  per_celltype   = celltype_df,
  summary        = summary_df,
  abundance_agg  = ct_agg,
  spearman_stats = spearman_df,
  delta_seed     = delta_seed_df,
  delta_map      = delta_map_df,
  spot_jsd       = jsd_data,
  spot_props     = do.call(rbind, c(prop_data, make.row.names = FALSE))
), outputs[["reporting.data"]])