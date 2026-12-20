# =============================================================================
# reporting.R
#
# 1. Reads 4x2 metrics TSV files (metric, value) from all runs
# 2. Aggregates runtime and error metrics across seeds (mean, SD, 95% CI)
# 3. Saves summary tables (.tsv) and plots (.png)
# 4. Plots seed-1 GT heatmaps, prediction (Phat) heatmaps, and spatial JSD maps
# =============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(tidyr)
  library(dplyr)
})

# ---- 1. CLI arguments -------------------------------------------------------
# Expects comma-separated file lists so the script can be called from CLI or YAML.
opt <- parse_args(OptionParser(
  option_list = list(
    make_option("--metrics_files", type = "character", default = "",
                help = "Comma-separated 4x2 TSV paths (named <dataset>__<method>__seed<N>.metrics.tsv)"),
    make_option("--gt_files",      type = "character", default = "",
                help = "Comma-separated GT RDS paths (named <dataset>_GT.rds)"),
    make_option("--pred_files",    type = "character", default = "",
                help = "Comma-separated prediction RDS paths (named <dataset>__<method>__seed<N>.proportions.rds)"),
    make_option("--out_dir",       type = "character", default = "output/reporting",
                help = "Directory for output tables and plots"),
    make_option("--heatmap_seed",  type = "integer",   default = 1,
                help = "Which seed to use for spatial heatmaps")
  )
))

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Helper functions ----------------------------------------------------

# Split a semicolon-separated string into numbers.
# Supports both plain numbers ("0.1;0.2") and spot-keyed values ("spot_1:0.1;spot_2:0.2").
parse_vec <- function(txt) {
  parts <- strsplit(txt, ";", fixed = TRUE)[[1]]
  
  if (grepl(":", parts[1], fixed = TRUE)) {
    pairs <- strsplit(parts, ":", fixed = TRUE)
    vals  <- as.numeric(vapply(pairs, function(x) x[2], character(1)))
    names(vals) <- vapply(pairs, function(x) x[1], character(1))
    return(vals)
  }
  
  as.numeric(parts)
}

# Read one 4x2 metrics TSV into scalar summary, per-cell-type MAE, and spot JSD.
read_one_metrics_tsv <- function(path, dataset, method, seed) {
  df   <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  vals <- setNames(df$value, df$metric) # turn rows into a named lookup
  
  ct_mae   <- parse_vec(vals[["celltype_mae"]])
  spot_jsd <- parse_vec(vals[["spot_jsd"]])
  
  # Scalar metrics for this single run
  scalar <- data.frame(
    dataset         = dataset,
    method          = method,
    seed            = seed,
    runtime_sec     = as.numeric(vals[["runtime_sec"]]),
    global_mae      = as.numeric(vals[["global_mae"]]),
    global_rmse     = if ("global_rmse" %in% names(vals)) as.numeric(vals[["global_rmse"]]) else NA_real_,
    mean_spot_jsd   = mean(spot_jsd, na.rm = TRUE),
    median_spot_jsd = median(spot_jsd, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  
  # Long table of cell-type MAEs for this run
  ct_names <- if (!is.null(names(ct_mae))) names(ct_mae) else paste0("ct_", seq_along(ct_mae))
  celltype <- data.frame(
    dataset   = dataset,
    method    = method,
    seed      = seed,
    cell_type = ct_names,
    mae       = as.numeric(ct_mae),
    stringsAsFactors = FALSE
  )
  
  list(scalar = scalar, celltype = celltype, spot_jsd = spot_jsd)
}

# Reusable faceted heatmap helper for GT, Phat, or a single spot_jsd vector.
make_heatmap <- function(coords_df, data_obj, title, fill_label, limits = NULL, diverging = FALSE) {
  if (is.null(dim(data_obj))) {
    # 1D vector (e.g., spot_jsd) -> single panel
    plot_df <- cbind(coords_df, panel = fill_label, value = as.numeric(data_obj))
  } else {
    # Matrix (e.g., P or Phat) -> one facet per cell type
    wide_df <- cbind(coords_df, as.data.frame(data_obj, check.names = FALSE))
    plot_df <- pivot_longer(wide_df, cols = -c(x, y), names_to = "panel", values_to = "value")
  }
  
  p <- ggplot(plot_df, aes(x = x, y = y, fill = value)) +
    geom_tile() +
    facet_wrap(~ panel) +
    coord_equal() +
    scale_y_reverse() + # y = 1 at top to match grid depth
    labs(title = title, x = "x", y = "y", fill = fill_label) +
    theme_minimal()
  
  if (diverging) {
    p + scale_fill_gradient2(limits = limits, na.value = "grey90")
  } else {
    p + scale_fill_viridis_c(limits = limits, na.value = "grey90")
  }
}

# ---- 3. Load and aggregate all metrics TSVs ---------------------------------
metric_paths <- strsplit(opt$metrics_files, ",", fixed = TRUE)[[1]]
metric_paths <- metric_paths[nzchar(metric_paths)]
stopifnot(length(metric_paths) > 0)

runs <- vector("list", length(metric_paths))
for (i in seq_along(metric_paths)) {
  p <- metric_paths[i]
  
  # Parse <dataset>__<method>__seed<N>.metrics.tsv from the filename
  stem  <- sub("\\.metrics\\.tsv$", "", basename(p))
  parts <- strsplit(stem, "__", fixed = TRUE)[[1]]
  stopifnot(length(parts) == 3)
  
  dataset <- parts[1]
  method  <- parts[2]
  seed    <- as.integer(sub("^seed", "", parts[3]))
  
  runs[[i]] <- read_one_metrics_tsv(p, dataset, method, seed)
}

scalars_df  <- bind_rows(lapply(runs, `[[`, "scalar"))
celltype_df <- bind_rows(lapply(runs, `[[`, "celltype"))

# Compute mean, SD, and 95% t-interval CI across seeds
summary_df <- scalars_df %>%
  pivot_longer(
    cols = c(runtime_sec, global_mae, global_rmse, mean_spot_jsd, median_spot_jsd),
    names_to = "metric",
    values_to = "value"
  ) %>%
  group_by(dataset, method, metric) %>%
  summarise(
    n    = sum(!is.na(value)),
    mean = mean(value, na.rm = TRUE),
    sd   = sd(value, na.rm = TRUE),
    ci95 = ifelse(n > 1, qt(0.975, df = n - 1) * sd / sqrt(n), NA_real_),
    .groups = "drop"
  )

# Export publication-ready summary TSV
write.table(
  summary_df,
  file = file.path(opt$out_dir, "summary_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---- 4. Summary plots (runtime, global errors, cell-type MAE) --------------

# Runtime: bars (mean + 95% CI) with individual seeds jittered on top
rt_sum <- filter(summary_df, metric == "runtime_sec")
p_rt <- ggplot(rt_sum, aes(x = dataset, y = mean, fill = method)) +
  geom_col(position = position_dodge(0.75), width = 0.65, alpha = 0.8) +
  geom_errorbar(
    aes(ymin = mean - ci95, ymax = mean + ci95),
    position = position_dodge(0.75), width = 0.2
  ) +
  geom_point(
    data = scalars_df,
    aes(x = dataset, y = runtime_sec, color = method),
    position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75),
    size = 1.8
  ) +
  labs(title = "Runtime by dataset and method", y = "Seconds", x = NULL) +
  theme_minimal()
ggsave(file.path(opt$out_dir, "runtime_by_dataset.png"), p_rt, width = 8, height = 5, dpi = 150)

# Global MAE across seeds (mean +/- 95% CI)
mae_sum <- filter(summary_df, metric == "global_mae")

p_mae <- ggplot(mae_sum, aes(x = dataset, y = mean, color = method, group = method)) +
  geom_point(position = position_dodge(0.4), size = 2.5) +
  geom_errorbar(
    aes(ymin = mean - ci95, ymax = mean + ci95),
    position = position_dodge(0.4), width = 0.15
  ) +
  labs(
    title = "Global MAE across seeds (mean +/- 95% CI)",
    y = "MAE",
    x = NULL
  ) +
  theme_minimal()

ggsave(file.path(opt$out_dir, "global_mae.png"), p_mae, width = 7, height = 4.5, dpi = 150)

# Mean cell-type MAE across seeds
ct_sum <- celltype_df %>%
  group_by(dataset, method, cell_type) %>%
  summarise(mean_mae = mean(mae, na.rm = TRUE), .groups = "drop")

p_ct <- ggplot(ct_sum, aes(x = cell_type, y = mean_mae, fill = method)) +
  geom_col(position = position_dodge(0.8)) +
  facet_wrap(~ dataset, scales = "free_x") +
  coord_flip() +
  labs(title = "Mean cell-type MAE across seeds", x = NULL, y = "MAE") +
  theme_minimal()
ggsave(file.path(opt$out_dir, "celltype_mae.png"), p_ct, width = 10, height = 5.5, dpi = 150)

# ---- 5. Spatial heatmaps (GT, Phat, and JSD for one chosen seed) -----------
gt_paths   <- strsplit(opt$gt_files, ",", fixed = TRUE)[[1]]
gt_paths   <- gt_paths[nzchar(gt_paths)]
pred_paths <- strsplit(opt$pred_files, ",", fixed = TRUE)[[1]]
pred_paths <- pred_paths[nzchar(pred_paths)]

for (gp in gt_paths) {
  dataset   <- sub("_GT\\.rds$", "", basename(gp))
  gt_bundle <- readRDS(gp)
  
  coords_df <- as.data.frame(gt_bundle$coords)[, c("x", "y")]
  rownames(coords_df) <- rownames(gt_bundle$coords)
  
  # Ground-truth proportions
  p_gt <- make_heatmap(coords_df, gt_bundle$P,
                       paste0(dataset, " - GT (seed ", opt$heatmap_seed, ")"),
                       "Proportion", limits = c(0, 1))
  ggsave(file.path(opt$out_dir, paste0(dataset, "_GT_heatmap.png")), p_gt, width = 9, height = 6, dpi = 150)
  
  # Matching prediction files for this dataset and heatmap_seed
  tag <- paste0(dataset, "__")
  seed_tag <- paste0("__seed", opt$heatmap_seed, ".proportions.rds")
  matching_preds <- pred_paths[startsWith(basename(pred_paths), tag) & endsWith(basename(pred_paths), seed_tag)]
  
  for (pp in matching_preds) {
    stem   <- sub("\\.proportions\\.rds$", "", basename(pp))
    method <- strsplit(stem, "__", fixed = TRUE)[[1]][2]
    
    pred_obj <- readRDS(pp)
    Phat <- if (is.list(pred_obj) && !is.null(pred_obj$proportions)) pred_obj$proportions else pred_obj
    
    # Align spots and cell types to GT
    spots <- intersect(rownames(coords_df), rownames(Phat))
    cts   <- intersect(colnames(gt_bundle$P), colnames(Phat))
    Phat_aligned <- Phat[spots, cts, drop = FALSE]
    coords_sub   <- coords_df[spots, , drop = FALSE]
    
    p_hat <- make_heatmap(coords_sub, Phat_aligned,
                          paste0(dataset, " - ", method, " Phat (seed ", opt$heatmap_seed, ")"),
                          "Proportion", limits = c(0, 1))
    ggsave(file.path(opt$out_dir, paste0(dataset, "_", method, "_Phat_heatmap.png")), p_hat, width = 9, height = 6, dpi = 150)
    
    # Find matching spot_jsd vector from the parsed runs
    match_idx <- which(
      scalars_df$dataset == dataset &
        scalars_df$method  == method &
        scalars_df$seed    == opt$heatmap_seed
    )
    if (length(match_idx) == 1) {
      jsd_vec <- runs[[match_idx[1]]]$spot_jsd
      if (!is.null(names(jsd_vec))) jsd_vec <- jsd_vec[spots]
      stopifnot(length(jsd_vec) == nrow(coords_sub))
      
      p_jsd <- make_heatmap(coords_sub, jsd_vec,
                            paste0(dataset, " - ", method, " spatial JSD (seed ", opt$heatmap_seed, ")"),
                            "JSD")
      ggsave(file.path(opt$out_dir, paste0(dataset, "_", method, "_JSD_heatmap.png")), p_jsd, width = 9, height = 6, dpi = 150)
    }
  }
}