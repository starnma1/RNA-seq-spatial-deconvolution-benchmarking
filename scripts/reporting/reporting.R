# =============================================================================
# reporting.R
# Inputs:  --metrics_files (comma-separated metrics .rds paths)
#          --gt_files      (comma-separated ground truth .rds paths)
#          --pred_files    (comma-separated prediction .rds paths, seed = 1)
#          --output_dir    (output directory for figures and summary table)
# Outputs: fig_runtime.png, fig_global_mae.png, fig_celltype_mae.png,
#          fig_spot_jsd.png, fig_proportions_<dataset>.png (x3),
#          summary_metrics.csv
# =============================================================================

# 1. Setup & parsing ---------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(patchwork)
})

# Parse comma-separated file lists and output directory
opt <- parse_args(OptionParser(option_list = list(
  make_option("--metrics_files", type = "character", help = "Comma-separated metrics .rds files"),
  make_option("--gt_files",      type = "character", help = "Comma-separated ground truth .rds files"),
  make_option("--pred_files",    type = "character", help = "Comma-separated seed-1 prediction .rds files"),
  make_option("--output_dir",    type = "character", default = "output/report", help = "Output directory")
)))

split_paths <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

metrics_paths <- split_paths(opt$metrics_files)
gt_paths      <- split_paths(opt$gt_files)
pred_paths    <- split_paths(opt$pred_files)

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Load inputs --------------------------------------------------------------
metrics_list <- lapply(metrics_paths, readRDS)

# Index ground-truth objects by dataset name
gt_list <- lapply(gt_paths, readRDS)
names(gt_list) <- vapply(gt_list, function(g) as.character(g$dataset), character(1))

# Index seed-1 predictions by "dataset:method"
pred_list <- lapply(pred_paths, readRDS)
names(pred_list) <- vapply(
  pred_list,
  function(p) paste(p$dataset, p$method, sep = ":"),
  character(1)
)

# Helper to extract coordinates matrix/data.frame from GT object
get_coords <- function(gt) {
  coords <- if (!is.null(gt$coords)) gt$coords else attr(gt, "coords")
  df <- as.data.frame(coords)
  if (ncol(df) < 2) stop("GT coordinates object must have at least 2 columns.")
  colnames(df)[1:2] <- c("x", "y")
  rn <- rownames(coords)
  if (is.null(rn)) stop("GT coordinates object is missing rownames.")
  df$spot <- rn
  df
}

# 3. Aggregate scalar & cell-type metrics -------------------------------------
scalar_df <- do.call(rbind, lapply(metrics_list, function(m) {
  data.frame(
    dataset    = as.character(m$dataset),
    method     = as.character(m$method),
    seed       = as.integer(m$seed),
    runtime    = as.numeric(m$runtime_sec),
    global_mae = as.numeric(m$global_mae),
    stringsAsFactors = FALSE
  )
}))

celltype_df <- do.call(rbind, lapply(metrics_list, function(m) {
  data.frame(
    dataset   = as.character(m$dataset),
    method    = as.character(m$method),
    seed      = as.integer(m$seed),
    cell_type = names(m$celltype_mae),
    mae       = as.numeric(m$celltype_mae),
    stringsAsFactors = FALSE
  )
}))

# 10-seed summary table (mean and SD) for scalar metrics
summary_df <- aggregate(
  cbind(runtime, global_mae) ~ dataset + method,
  data = scalar_df,
  FUN  = function(x) c(mean = mean(x), sd = sd(x))
)
summary_out <- data.frame(
  dataset         = summary_df$dataset,
  method          = summary_df$method,
  runtime_mean    = summary_df$runtime[, "mean"],
  runtime_sd      = summary_df$runtime[, "sd"],
  global_mae_mean = summary_df$global_mae[, "mean"],
  global_mae_sd   = summary_df$global_mae[, "sd"],
  stringsAsFactors = FALSE
)
write.csv(summary_out, file.path(opt$output_dir, "summary_metrics.csv"), row.names = FALSE)

# 4. Scalar & cell-type plots -------------------------------------------------
# Runtime (log-transformed) vs. dataset, grouped by method
p_runtime <- ggplot(scalar_df, aes(x = dataset, y = log10(runtime), fill = method)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
              size = 1.5, alpha = 0.7) +
  labs(y = "log10(runtime, sec)", x = NULL, fill = "Method") +
  theme_bw()
ggsave(file.path(opt$output_dir, "fig_runtime.png"), p_runtime, width = 7, height = 4.5, dpi = 300)

# Global MAE vs. dataset, grouped by method
p_global_mae <- ggplot(scalar_df, aes(x = dataset, y = global_mae, fill = method)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
              size = 1.5, alpha = 0.7) +
  labs(y = "Global MAE", x = NULL, fill = "Method") +
  theme_bw()
ggsave(file.path(opt$output_dir, "fig_global_mae.png"), p_global_mae, width = 7, height = 4.5, dpi = 300)

# Cell-type MAE vs. cell type, grouped by method and faceted by dataset
p_celltype_mae <- ggplot(celltype_df, aes(x = cell_type, y = mae, fill = method)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
              size = 1.2, alpha = 0.65) +
  facet_wrap(~ dataset, scales = "free_x") +
  labs(y = "Cell-type MAE", x = NULL, fill = "Method") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(opt$output_dir, "fig_celltype_mae.png"), p_celltype_mae, width = 12, height = 4.5, dpi = 300)

# 5. Spot-level JSD grid (3 datasets x 2 methods, seed = 1) -----------------
jsd_panels <- list()
datasets <- names(gt_list)
methods  <- c("CARD", "SPADE")

for (ds in datasets) {
  coords <- get_coords(gt_list[[ds]])
  for (m_name in methods) {
    # Match metrics entry for this dataset, method, and seed 1
    match_idx <- which(vapply(metrics_list, function(x) {
      identical(as.character(x$dataset), ds) &&
        identical(as.character(x$method), m_name) &&
        identical(as.integer(x$seed), 1L)
    }, logical(1)))

    if (length(match_idx) == 0) {
      stop(sprintf("Missing metrics entry for dataset=%s, method=%s, seed=1", ds, m_name))
    }

    jsd_vec <- metrics_list[[match_idx[1]]]$spot_jsd
    df <- coords
    df$jsd <- as.numeric(jsd_vec[df$spot])

    jsd_panels[[length(jsd_panels) + 1]] <- ggplot(df, aes(x = x, y = y, fill = jsd)) +
      geom_tile() +
      coord_equal() +
      labs(title = paste(ds, m_name, sep = " - "), fill = "JSD") +
      theme_void() +
      theme(plot.title = element_text(size = 9, hjust = 0.5))
  }
}

p_jsd <- wrap_plots(jsd_panels, nrow = length(datasets), ncol = length(methods))
ggsave(file.path(opt$output_dir, "fig_spot_jsd.png"), p_jsd, width = 7, height = 9, dpi = 300)

# 6. GT vs. prediction spatial grids (1 figure per dataset) -----------------
for (ds in datasets) {
  gt     <- gt_list[[ds]]
  coords <- get_coords(gt)
  P_gt   <- as.matrix(gt$P)
  cts    <- colnames(P_gt)

  rows <- list(GT = P_gt)
  for (m_name in methods) {
    key <- paste(ds, m_name, sep = ":")
    if (is.null(pred_list[[key]])) {
      stop(sprintf("Missing prediction entry for key=%s", key))
    }
    P_hat <- as.matrix(pred_list[[key]]$proportions)
    missing_rows <- setdiff(rownames(P_gt), rownames(P_hat))
    missing_cols <- setdiff(cts, colnames(P_hat))
    if (length(missing_rows) > 0 || length(missing_cols) > 0) {
      stop(sprintf(
        "Prediction dimensions mismatch for %s (missing rows: %d, missing cols: %d)",
        key, length(missing_rows), length(missing_cols)
      ))
    }
    rows[[m_name]] <- P_hat[rownames(P_gt), cts, drop = FALSE]
  }

  # Build panels in row-major order: 3 rows (GT, CARD, SPADE) x nb_celltypes cols
  panels <- list()
  for (row_name in c("GT", "CARD", "SPADE")) {
    mat <- rows[[row_name]]
    for (ct in cts) {
      df <- coords
      df$prop <- as.numeric(mat[df$spot, ct])
      panels[[length(panels) + 1]] <- ggplot(df, aes(x = x, y = y, fill = prop)) +
        geom_tile() +
        coord_equal() +
        labs(title = paste(row_name, ct, sep = ": "), fill = "Prop") +
        theme_void() +
        theme(plot.title = element_text(size = 8, hjust = 0.5))
    }
  }

  p_grid <- wrap_plots(panels, nrow = 3, ncol = length(cts))
  out_file <- file.path(opt$output_dir, paste0("fig_proportions_", ds, ".png"))
  ggsave(out_file, p_grid, width = 2.6 * length(cts), height = 7.5, dpi = 300)
}