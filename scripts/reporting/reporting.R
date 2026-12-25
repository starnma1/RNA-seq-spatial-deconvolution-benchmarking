# =============================================================================
# reporting.R
# Summarises all method runs into figures and one file with the plot data.
#
# Arguments (passed by omnibenchmark):
#   --from-files <lineage.json>   list of all gathered metrics.rds files
#   --output <id>=<path>          one per output declared in benchmark.yaml
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(ggplot2)
  library(patchwork)
})

# 1. Arguments ----------------------------------------------------------------
args       <- commandArgs(trailingOnly = TRUE)
from_idx   <- which(args == "--from-files") + 1L
from_idx   <- from_idx[from_idx <= length(args)]
stopifnot(length(from_idx) == 1L)
from_files <- args[from_idx[1L]]

out_idx    <- which(args == "--output") + 1L
out_idx    <- out_idx[out_idx <= length(args)]
kv         <- args[out_idx]
stopifnot(length(kv) > 0L)
outputs    <- setNames(sub("^[^=]*=", "", kv), sub("=.*", "", kv))

# 2. Find the input files -----------------------------------------------------
manifest      <- fromJSON(from_files, simplifyVector = FALSE)
metrics_files <- vapply(manifest$members,
                        function(m) m$files[["metrics.detail"]], character(1))

# ob nests output folders by lineage: <data>/<method>/<metrics>/metrics.rds
method_dirs <- dirname(dirname(metrics_files))
pred_files  <- file.path(method_dirs, "proportions.rds")
gt_files    <- file.path(dirname(method_dirs), "GT.rds")
stopifnot(
  length(metrics_files) > 0L,
  all(file.exists(metrics_files)),
  all(file.exists(pred_files)),
  all(file.exists(gt_files))
)

# 3. Collect the numbers ------------------------------------------------------
metrics <- lapply(metrics_files, readRDS)
gts     <- lapply(gt_files, readRDS)

# Mean spot_jsd is in bits (base-2 JSD, bounded in [0, 1] regardless of cell-type
# count), putting baseline, shuffled, and complex on a comparable scale.
scalar_df <- do.call(rbind, lapply(metrics, function(m) data.frame(
  dataset          = m$dataset,
  method           = toupper(m$method),
  seed             = as.integer(m$seed),
  runtime          = as.numeric(m$runtime_sec),
  global_mae       = as.numeric(m$global_mae),
  mean_jsd         = mean(as.numeric(m$spot_jsd), na.rm = TRUE),
  stringsAsFactors = FALSE
)))

celltype_df <- do.call(rbind, lapply(seq_along(metrics), function(i) {
  m          <- metrics[[i]]
  true_abund <- colMeans(as.matrix(gts[[i]]$P))
  cts        <- names(m$celltype_mae)
  data.frame(
    dataset          = m$dataset,
    method           = toupper(m$method),
    seed             = as.integer(m$seed),
    cell_type        = cts,
    mae              = as.numeric(m$celltype_mae[cts]),
    true_abund       = as.numeric(true_abund[cts]),
    stringsAsFactors = FALSE
  )
}))

dataset_order       <- c("baseline", "shuffled", "complex")
method_order        <- c("CARD", "SPADE")
scalar_df$dataset   <- factor(scalar_df$dataset, levels = dataset_order)
scalar_df$method    <- factor(scalar_df$method,  levels = method_order)
celltype_df$dataset <- factor(celltype_df$dataset, levels = dataset_order)
celltype_df$method  <- factor(celltype_df$method,  levels = method_order)

if (anyNA(scalar_df$global_mae)) {
  warning("Some runs have NA global MAE (spots without estimate)")
}

# 4. Summary: mean and SD over seeds ------------------------------------------
summary_df <- do.call(rbind, lapply(
  split(scalar_df, list(scalar_df$dataset, scalar_df$method), drop = TRUE),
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

# Helpers for formatting p-values and paired Wilcoxon labels above boxes
fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
}

paired_wilcox_df <- function(df, y_col, use_log10 = FALSE) {
  datasets_present <- intersect(dataset_order, as.character(unique(df$dataset)))
  out <- lapply(datasets_present, function(ds) {
    sub_df  <- df[as.character(df$dataset) == ds, ]
    vals    <- if (use_log10) log10(sub_df[[y_col]]) else sub_df[[y_col]]
    seeds_c <- sub_df$seed[as.character(sub_df$method) == "CARD"]
    seeds_s <- sub_df$seed[as.character(sub_df$method) == "SPADE"]
    common  <- intersect(seeds_c, seeds_s)
    pval    <- if (length(common) >= 2) {
      suppressWarnings(wilcox.test(
        vals[as.character(sub_df$method) == "CARD"][match(common, seeds_c)],
        vals[as.character(sub_df$method) == "SPADE"][match(common, seeds_s)],
        paired = TRUE
      )$p.value)
    } else {
      NA_real_
    }
    rng   <- diff(range(vals, na.rm = TRUE))
    y_top <- max(vals, na.rm = TRUE)
    data.frame(
      dataset   = factor(ds, levels = dataset_order),
      y_label   = if (use_log10) 10^(y_top + 0.08 * rng) else y_top + 0.08 * rng,
      y_log10   = y_top + 0.08 * rng,
      label     = fmt_p(pval),
      p_value   = pval,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

boxplot_by_method <- function(df, x, y, xlab, ylab, title) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = method)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
               size = 1.3, alpha = 0.7) +
    labs(title = title, x = xlab, y = ylab, fill = "Method") +
    theme_bw()
}

add_wilcox_labels_log10 <- function(p, df, y_col, stats_df) {
  log_vals <- log10(df[[y_col]][is.finite(df[[y_col]]) & df[[y_col]] > 0])
  y_min    <- 10^(min(log_vals) - 0.08 * diff(range(log_vals)))
  y_max    <- 10^(max(c(log_vals, stats_df$y_log10)) + 0.18 * diff(range(log_vals)))
  p +
    annotate("text", x = -Inf, y = Inf, label = "Wilcoxon",
             hjust = -0.15, vjust = 1.6, size = 3.1, fontface = "italic", color = "grey25") +
    geom_text(
      data = stats_df,
      aes(x = as.numeric(dataset), y = y_label, label = label),
      inherit.aes = FALSE, size = 3.1, vjust = 0
    ) +
    coord_cartesian(ylim = c(y_min, y_max))
}

add_wilcox_labels_linear <- function(p, stats_df, y_floor = 0) {
  y_max <- max(stats_df$y_label, na.rm = TRUE) * 1.18
  p +
    annotate("text", x = -Inf, y = Inf, label = "Wilcoxon",
             hjust = -0.15, vjust = 1.6, size = 3.1, fontface = "italic", color = "grey25") +
    geom_text(
      data = stats_df,
      aes(x = as.numeric(dataset), y = y_label, label = label),
      inherit.aes = FALSE, size = 3.1, vjust = 0
    ) +
    coord_cartesian(ylim = c(y_floor, y_max))
}

# 5. Parts 1-4: Complexity, Global Accuracy, Abundance, Spatial Sensitivity ---

# Part 1: Computational complexity (log10 runtime + paired Wilcoxon p-values)
p1_stats  <- paired_wilcox_df(scalar_df, "runtime", use_log10 = TRUE)
p_runtime <- add_wilcox_labels_log10(
  boxplot_by_method(
    scalar_df, "dataset", "runtime",
    xlab = "Data", ylab = "Runtime (log10(s))", title = "Computational Requirements"
  ) + scale_y_log10(),
  scalar_df, "runtime", p1_stats
)
if (!is.null(outputs[["reporting.runtime_plot"]])) {
  ggsave(outputs[["reporting.runtime_plot"]], p_runtime, width = 7.5, height = 4.8, dpi = 300)
}

# Part 2: Global accuracy (mean spot_jsd in bits + paired Wilcoxon p-values)
p2_stats  <- paired_wilcox_df(scalar_df, "mean_jsd", use_log10 = FALSE)
p_jsd_box <- add_wilcox_labels_linear(
  boxplot_by_method(
    scalar_df, "dataset", "mean_jsd",
    xlab = "Data", ylab = "Mean Spot-Level JSD (bits)", title = "Global Deconvolution Error"
  ),
  p2_stats, y_floor = 0
)
if (!is.null(outputs[["reporting.spot_jsd_boxplot"]])) {
  ggsave(outputs[["reporting.spot_jsd_boxplot"]], p_jsd_box, width = 7.5, height = 4.8, dpi = 300)
}

# Part 3: Abundance sensitivity (seed-aggregated cell-type MAE vs true abundance)
ct_agg     <- aggregate(cbind(mae, true_abund) ~ dataset + method + cell_type,
                        data = celltype_df, FUN = mean)
ct_base    <- subset(ct_agg, dataset == "baseline")
ct_complex <- subset(ct_agg, dataset == "complex")

spearman_df <- do.call(rbind, lapply(method_order, function(m) {
  sub_m <- subset(ct_complex, method == m)
  tst   <- suppressWarnings(cor.test(sub_m$true_abund, sub_m$mae, method = "spearman"))
  data.frame(
    method = factor(m, levels = method_order),
    rho    = unname(tst$estimate),
    p_val  = tst$p.value,
    label  = sprintf("%s: \u03c1 = %.2f, %s", m, unname(tst$estimate), fmt_p(tst$p.value)),
    stringsAsFactors = FALSE
  )
}))

spearman_header <- "Spearman correlation"
spearman_lines  <- paste(c(spearman_header, spearman_df$label), collapse = "\n")

p3_base <- ggplot(ct_base, aes(x = true_abund, y = mae, color = method)) +
  geom_point(size = 2.6, alpha = 0.9) +
  labs(title = "Baseline (n = 4 cell types)", x = "Mean Abundance", y = "MAE", color = "Method") +
  theme_bw()

p3_complex <- ggplot(ct_complex, aes(x = true_abund, y = mae, color = method)) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", linewidth = 0.7) +
  annotate(
    "text", x = -Inf, y = Inf, label = spearman_lines,
    hjust = -0.05, vjust = 1.15, size = 3.1, color = "grey15"
  ) +
  labs(title = "Complex (n = 9 cell types)", x = "Mean Abundance", y = NULL) +
  guides(color = "none") +
  theme_bw()

p_abundance <- ((p3_base | p3_complex) + plot_layout(guides = "collect")) &
  plot_annotation(title = "Sensitivity to Cell Type Abundance") &
  theme(legend.position = "bottom")
if (!is.null(outputs[["reporting.abundance_sensitivity_plot"]])) {
  ggsave(outputs[["reporting.abundance_sensitivity_plot"]], p_abundance,
         width = 11, height = 5.1, dpi = 300)
}

# Part 4: Spatial sensitivity (delta JSD = shuffled - baseline)
methods  <- c("CARD", "SPADE")
datasets <- intersect(dataset_order, as.character(unique(scalar_df$dataset)))

seed1 <- function(ds, method) {
  i <- which(as.character(scalar_df$dataset) == ds &
               as.character(scalar_df$method) == method &
               scalar_df$seed == 1L)
  stopifnot(length(i) == 1L)
  i
}

seeds_both <- sort(intersect(
  unique(scalar_df$seed[as.character(scalar_df$dataset) == "baseline"]),
  unique(scalar_df$seed[as.character(scalar_df$dataset) == "shuffled"])
))

delta_seed_df <- do.call(rbind, lapply(method_order, function(m) {
  do.call(rbind, lapply(seeds_both, function(s) {
    i_base <- which(as.character(scalar_df$dataset) == "baseline" &
                      as.character(scalar_df$method) == m & scalar_df$seed == s)
    i_shuf <- which(as.character(scalar_df$dataset) == "shuffled" &
                      as.character(scalar_df$method) == m & scalar_df$seed == s)
    if (length(i_base) != 1L || length(i_shuf) != 1L) return(NULL)
    spots <- names(metrics[[i_base]]$spot_jsd)
    d_jsd <- as.numeric(metrics[[i_shuf]]$spot_jsd[spots]) -
             as.numeric(metrics[[i_base]]$spot_jsd[spots])
    data.frame(
      method         = factor(m, levels = method_order),
      seed           = s,
      mean_delta_jsd = mean(d_jsd, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
}))

# Primary test: one-sided Wilcoxon vs 0 (H1: median > 0) per method
p4_vs0 <- do.call(rbind, lapply(method_order, function(m) {
  vals <- delta_seed_df$mean_delta_jsd[as.character(delta_seed_df$method) == m]
  pval <- suppressWarnings(wilcox.test(vals, mu = 0, alternative = "greater")$p.value)
  data.frame(
    method = factor(m, levels = method_order),
    p_val  = pval,
    label  = paste0("Wilcoxon vs 0\n", fmt_p(pval)),
    y_pos  = NA_real_,
    stringsAsFactors = FALSE
  )
}))
rng_delta <- diff(range(delta_seed_df$mean_delta_jsd, na.rm = TRUE))
card_max  <- max(delta_seed_df$mean_delta_jsd[delta_seed_df$method == "CARD"], na.rm = TRUE)
shared_y  <- card_max + 0.06 * rng_delta
p4_vs0$y_pos <- shared_y
y_min_delta <- min(c(delta_seed_df$mean_delta_jsd, 0), na.rm = TRUE) - 0.06 * rng_delta
y_max_delta <- max(c(delta_seed_df$mean_delta_jsd, shared_y), na.rm = TRUE) + 0.16 * rng_delta

p_delta_box <- ggplot(delta_seed_df, aes(x = method, y = mean_delta_jsd, fill = method)) +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, size = 1.6, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_text(data = p4_vs0, aes(x = method, y = y_pos, label = label),
            inherit.aes = FALSE, size = 3.0, vjust = 0) +
  coord_cartesian(ylim = c(y_min_delta, y_max_delta)) +
  labs(x = "Method", y = "Mean Spot-Level \u0394JSD (bits)", fill = "Method") +
  theme_bw()

# Seed-1 spatial delta-JSD maps (CARD vs SPADE)
delta_map_df <- do.call(rbind, lapply(method_order, function(m) {
  i_base <- seed1("baseline", m)
  i_shuf <- seed1("shuffled", m)
  coords <- gts[[i_base]]$coords
  spots  <- rownames(coords)
  d_jsd  <- as.numeric(metrics[[i_shuf]]$spot_jsd[spots]) -
            as.numeric(metrics[[i_base]]$spot_jsd[spots])
  data.frame(
    method    = factor(m, levels = method_order),
    spot      = spots,
    x         = coords[, 1],
    y         = coords[, 2],
    delta_jsd = d_jsd,
    stringsAsFactors = FALSE
  )
}))
d_lim <- max(abs(delta_map_df$delta_jsd), na.rm = TRUE)

p_delta_map <- ggplot(delta_map_df, aes(x, y, fill = delta_jsd)) +
  geom_tile() +
  coord_equal() +
  facet_wrap(~ method, ncol = 2) +
  scale_fill_viridis_c(option = "cividis", limits = c(-d_lim, d_lim), name = "\u0394JSD (bits)") +
  theme_void() +
  theme(strip.text = element_text(face = "bold"))

if (!is.null(outputs[["reporting.spatial_sensitivity_plot"]])) {
  ggsave(outputs[["reporting.spatial_sensitivity_plot"]],
         ((p_delta_box | p_delta_map) + plot_layout(widths = c(1, 1.8))) &
           plot_annotation(title = "Sensitivity to Spatial Information"),
         width = 11.5, height = 5.1, dpi = 300)
}

# 6. Part 5: Spatial maps (seed 1 only, kept in original structure) ----------
spot_map <- function(coords, values, title, legend, limits) {
  df <- data.frame(x = coords[, 1], y = coords[, 2], value = values)
  ggplot(df, aes(x, y, fill = value)) +
    geom_tile() +
    coord_equal() +
    scale_fill_viridis_c(limits = limits) +
    labs(title = title, fill = legend) +
    theme_void() +
    theme(plot.title = element_text(size = 9, hjust = 0.5))
}

# 6a. JSD per spot: one row per dataset, one column per method
jsd_runs <- expand.grid(method = methods, dataset = datasets, stringsAsFactors = FALSE)
jsd_runs$i <- mapply(seed1, jsd_runs$dataset, jsd_runs$method)
jsd_max <- max(unlist(lapply(metrics[jsd_runs$i], `[[`, "spot_jsd")), na.rm = TRUE)

jsd_data <- do.call(rbind, lapply(seq_len(nrow(jsd_runs)), function(k) {
  i      <- jsd_runs$i[k]
  coords <- gts[[i]]$coords
  data.frame(dataset = jsd_runs$dataset[k], method = jsd_runs$method[k],
             spot = rownames(coords), x = coords[, 1], y = coords[, 2],
             jsd = unname(metrics[[i]]$spot_jsd[rownames(coords)]))
}))

panels <- lapply(seq_len(nrow(jsd_runs)), function(k) {
  i      <- jsd_runs$i[k]
  coords <- gts[[i]]$coords
  spot_map(coords, metrics[[i]]$spot_jsd[rownames(coords)],
           paste(jsd_runs$dataset[k], jsd_runs$method[k], sep = " - "),
           "JSD", c(0, jsd_max))
})
p <- wrap_plots(panels, ncol = length(methods)) + plot_layout(guides = "collect")
if (!is.null(outputs[["reporting.spot_jsd_maps_plot"]])) {
  ggsave(outputs[["reporting.spot_jsd_maps_plot"]], p, width = 7, height = 9, dpi = 300)
}

# 6b. Proportions: rows = truth, CARD, SPADE; one column per cell type
prop_data <- list()
for (ds in datasets) {
  gt    <- gts[[seed1(ds, methods[1])]]
  spots <- rownames(gt$P)
  types <- colnames(gt$P)

  props <- list(GT = gt$P)
  for (m in methods) {
    pred <- readRDS(pred_files[seed1(ds, m)])$proportions
    props[[m]] <- pred[spots, types]
  }

  for (row in names(props)) {
    prop_data[[paste(ds, row)]] <- data.frame(
      dataset = ds, method = row, spot = spots,
      x = gt$coords[spots, 1], y = gt$coords[spots, 2],
      cell_type = rep(types, each = length(spots)),
      proportion = as.vector(props[[row]][spots, types]), row.names = NULL
    )
  }

  panels <- list()
  for (row in names(props)) {
    for (ct in types) {
      panels <- c(panels, list(spot_map(gt$coords, props[[row]][spots, ct],
                                        paste(row, ct, sep = ": "),
                                        "Proportion", c(0, 1))))
    }
  }
  p <- wrap_plots(panels, ncol = length(types)) + plot_layout(guides = "collect")
  out_key <- paste0("reporting.proportions_", ds)
  if (!is.null(outputs[[out_key]])) {
    ggsave(outputs[[out_key]], p, width = 2.6 * length(types), height = 7.5, dpi = 300)
  }
}

# 7. Save the data behind all figures -----------------------------------------
stopifnot(!is.null(outputs[["reporting.data"]]))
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