#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 1. CLI contract (Omnibenchmark-aligned) -------------------------------
option_list <- list(
  make_option("--output_dir",          type = "character", default = "reporting"),
  make_option("--name",                type = "character", default = "decon-reporting"),
  make_option("--manifest",            type = "character", default = NULL),
  make_option("--metrics.metrics",     type = "character", default = NULL),
  make_option("--metrics.detail",      type = "character", default = NULL),
  make_option("--data.gt",             type = "character", default = NULL),
  make_option("--methods.proportions", type = "character", default = NULL),
  make_option("--heatmap_seed",        type = "integer",   default = 1L)
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

split_paths <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  trimws(unlist(strsplit(x, "[,;]", perl = TRUE)))
}

# ---- 2. Build provenance table (no basename() guessing) --------------------
load_manifest <- function(manifest_path) {
  ext <- tolower(tools::file_ext(manifest_path))
  df <- if (ext == "json") {
    jsonlite::fromJSON(manifest_path)
  } else {
    read.delim(manifest_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  }
  req <- c("path", "dataset", "method", "seed", "kind")
  missing_cols <- setdiff(req, names(df))
  if (length(missing_cols) > 0) {
    stop("Manifest missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  mutate(df, seed = as.integer(seed))
}

manifest <- if (!is.null(opt$manifest) && nzchar(opt$manifest)) {
  load_manifest(opt$manifest)
} else {
  bind_rows(
    lapply(split_paths(opt[["metrics.metrics"]]), function(p) tibble(path = p, kind = "metrics_tsv")),
    lapply(split_paths(opt[["metrics.detail"]]),  function(p) tibble(path = p, kind = "metrics_rds")),
    lapply(split_paths(opt[["data.gt"]]),         function(p) tibble(path = p, kind = "gt_rds")),
    lapply(split_paths(opt[["methods.proportions"]]), function(p) tibble(path = p, kind = "pred_rds"))
  )
}

# ---- 3. Load metrics (prefer embedded dataset/method/seed columns) --------
read_metrics_entry <- function(row) {
  tbl <- read.delim(row$path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  for (col in c("dataset", "method", "seed")) {
    if (!col %in% names(tbl) && col %in% names(row)) {
      tbl[[col]] <- row[[col]]
    }
  }
  stopifnot(all(c("dataset", "method", "seed", "metric", "value") %in% names(tbl)))
  mutate(tbl, seed = as.integer(seed), value = suppressWarnings(as.numeric(value)))
}

metrics_rows <- manifest %>% filter(kind == "metrics_tsv")
stopifnot(nrow(metrics_rows) > 0)

metrics_long <- bind_rows(lapply(seq_len(nrow(metrics_rows)), function(i) {
  read_metrics_entry(metrics_rows[i, , drop = FALSE])
}))

# ---- 4. Aggregate across seeds (handles n == 1 with NA CI) ---------------
scalar_metrics <- metrics_long %>%
  filter(is.na(cell_type) | cell_type == "" | metric %in% c("runtime_sec", "global_mae"))

summary_df <- scalar_metrics %>%
  group_by(dataset, method, metric) %>%
  summarise(
    n = n(),
    mean = mean(value, na.rm = TRUE),
    sd = if_else(n > 1, sd(value, na.rm = TRUE), NA_real_),
    ci95 = if_else(n > 1, qt(0.975, df = n - 1) * sd / sqrt(n), NA_real_),
    .groups = "drop"
  )

write.table(
  summary_df,
  file = file.path(opt$output_dir, "summary_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---- 5. Summary plots ------------------------------------------------------
p_sum <- ggplot(summary_df, aes(x = method, y = mean, fill = method)) +
  geom_col(position = position_dodge(), width = 0.7) +
  geom_errorbar(
    aes(ymin = mean - ci95, ymax = mean + ci95),
    width = 0.2, na.rm = TRUE
  ) +
  facet_grid(metric ~ dataset, scales = "free_y") +
  theme_bw() +
  theme(legend.position = "none")

ggsave(file.path(opt$output_dir, "summary_metrics.png"), p_sum, width = 10, height = 7, dpi = 150)

# ---- 6. Spatial heatmaps keyed by (dataset, method, seed) -----------------
detail_rows <- manifest %>% filter(kind == "metrics_rds", seed == opt$heatmap_seed)
gt_rows     <- manifest %>% filter(kind == "gt_rds")
pred_rows   <- manifest %>% filter(kind == "pred_rds", seed == opt$heatmap_seed)

if (nrow(detail_rows) > 0 && nrow(gt_rows) > 0 && nrow(pred_rows) > 0) {
  # Join strictly on metadata keys (dataset, method, seed), never filenames
  joined <- detail_rows %>%
    select(dataset, method, seed, detail_path = path) %>%
    inner_join(pred_rows %>% select(dataset, method, seed, pred_path = path), by = c("dataset", "method", "seed")) %>%
    inner_join(gt_rows %>% select(dataset, gt_path = path) %>% distinct(), by = "dataset")
  
  for (i in seq_len(nrow(joined))) {
    rec <- joined[i, ]
    detail <- readRDS(rec$detail_path)
    gt     <- readRDS(rec$gt_path)
    pred   <- readRDS(rec$pred_path)
    # Render spatial JSD / GT / pred panels using rec$dataset, rec$method, rec$seed
    # and write under file.path(opt$output_dir, sprintf("heatmap_%s_%s_seed%d.png", ...))
    invisible(list(detail = detail, gt = gt, pred = pred))
  }
}