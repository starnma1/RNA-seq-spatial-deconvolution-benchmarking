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
from_files <- args[which(args == "--from-files") + 1]
kv         <- args[which(args == "--output") + 1]
outputs    <- setNames(sub("^[^=]*=", "", kv), sub("=.*", "", kv))

# 2. Find the input files -----------------------------------------------------
manifest      <- fromJSON(from_files, simplifyVector = FALSE)
metrics_files <- vapply(manifest$members,
                        function(m) m$files[["metrics.detail"]], character(1))

# ob nests output folders by lineage: <data>/<method>/<metrics>/metrics.rds
method_dirs <- dirname(dirname(metrics_files))
pred_files  <- file.path(method_dirs, "proportions.rds")
gt_files    <- file.path(dirname(method_dirs), "GT.rds")
stopifnot(length(metrics_files) > 0, file.exists(pred_files, gt_files))

# 3. Collect the numbers ------------------------------------------------------
metrics <- lapply(metrics_files, readRDS)

scalar_df <- do.call(rbind, lapply(metrics, function(m) data.frame(
  dataset = m$dataset, method = m$method, seed = m$seed,
  runtime = m$runtime_sec, global_mae = m$global_mae
)))

celltype_df <- do.call(rbind, lapply(metrics, function(m) data.frame(
  dataset = m$dataset, method = m$method, seed = m$seed,
  cell_type = names(m$celltype_mae), mae = unname(m$celltype_mae)
)))

# fixed dataset order for the table and all plots
dataset_order       <- c("baseline", "shuffled", "complex")
scalar_df$dataset   <- factor(scalar_df$dataset, levels = dataset_order)
celltype_df$dataset <- factor(celltype_df$dataset, levels = dataset_order)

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
    global_mae_sd   = sd(d$global_mae)
  )
))

# 5. Boxplots -----------------------------------------------------------------
boxplot_by_method <- function(df, x, y, ylab) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]], fill = method)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.75)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
               size = 1.3, alpha = 0.7) +
    labs(x = NULL, y = ylab, fill = "Method") +
    theme_bw()
}

p <- boxplot_by_method(scalar_df, "dataset", "runtime", "Runtime (s, log scale)") +
  scale_y_log10()
ggsave(outputs[["reporting.runtime_plot"]], p, width = 7, height = 4.5, dpi = 300)

p <- boxplot_by_method(scalar_df, "dataset", "global_mae", "Global MAE")
ggsave(outputs[["reporting.global_mae_plot"]], p, width = 7, height = 4.5, dpi = 300)

p <- boxplot_by_method(celltype_df, "cell_type", "mae", "Cell-type MAE") +
  facet_wrap(~ dataset, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(outputs[["reporting.celltype_mae_plot"]], p, width = 12, height = 4.5, dpi = 300)

# 6. Spatial maps (seed 1 only) -----------------------------------------------
methods  <- c("CARD", "SPADE")
datasets <- intersect(c("baseline", "shuffled", "complex"), scalar_df$dataset)

# position of the seed-1 run of one dataset and method
seed1 <- function(ds, method) {
  i <- which(scalar_df$dataset == ds & scalar_df$method == method & scalar_df$seed == 1)
  stopifnot(length(i) == 1)
  i
}

# one map; 'limits' is shared between panels so that colors are comparable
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
  coords <- readRDS(gt_files[i])$coords
  data.frame(dataset = jsd_runs$dataset[k], method = jsd_runs$method[k],
             spot = rownames(coords), x = coords[, 1], y = coords[, 2],
             jsd = unname(metrics[[i]]$spot_jsd[rownames(coords)]))
}))

panels <- lapply(seq_len(nrow(jsd_runs)), function(k) {
  i      <- jsd_runs$i[k]
  coords <- readRDS(gt_files[i])$coords
  spot_map(coords, metrics[[i]]$spot_jsd[rownames(coords)],
           paste(jsd_runs$dataset[k], jsd_runs$method[k], sep = " - "),
           "JSD", c(0, jsd_max))
})
p <- wrap_plots(panels, ncol = length(methods)) + plot_layout(guides = "collect")
ggsave(outputs[["reporting.spot_jsd_plot"]], p, width = 7, height = 9, dpi = 300)

# 6b. Proportions: rows = truth, CARD, SPADE; one column per cell type
prop_data <- list()
for (ds in datasets) {
  gt    <- readRDS(gt_files[seed1(ds, methods[1])])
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
  ggsave(outputs[[paste0("reporting.proportions_", ds)]], p,
         width = 2.6 * length(types), height = 7.5, dpi = 300)
}

# 7. Save the data behind all figures -----------------------------------------
saveRDS(list(
  per_run      = scalar_df,    # runtime, global MAE: every seed
  per_celltype = celltype_df,  # cell-type MAE: every seed
  summary      = summary_df,   # means and SDs over seeds
  spot_jsd     = jsd_data,     # JSD maps (seed 1)
  spot_props   = do.call(rbind, c(prop_data, make.row.names = FALSE))  # proportion maps (seed 1)
), outputs[["reporting.data"]])