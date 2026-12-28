# =============================================================================
# reporting.R
# Collects all method runs, runs the statistical tests and saves every number
# needed for the figures in one .rds file. Plotting is done in the report (.qmd).
#
# Arguments (passed by omnibenchmark):
#   --from-files <lineage.json>   list of all gathered metrics.rds files
#   --output reporting.data=<path>
#
# Saved object (list):
#   per_run         one row per run: runtime, global MAE, mean JSD
#   per_celltype    one row per run and cell type: MAE, true abundance
#   summary         mean and SD over seeds per dataset and method
#   tests           p-values (and median JSD differences) of the Wilcoxon tests
#   abundance_agg   per_celltype averaged over seeds
#   spearman_stats  abundance vs MAE correlation (complex data)
#   delta_seed      mean JSD(shuffled) - JSD(baseline) per seed
#   delta_map       the same difference per spot (seed 1)
#   spot_props      true and predicted proportions per spot (seed 1)
# =============================================================================

suppressPackageStartupMessages(library(jsonlite))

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

# 2. Tables per run ===========================================================

dataset_order <- c("baseline", "shuffled", "complex")
method_order  <- c("CARD", "SPADE")
as_dataset    <- function(x) factor(x, levels = dataset_order)
as_method     <- function(x) factor(x, levels = method_order)

## 2.1 One row per run --------------------------------------------------------
# spot_jsd = base-2 Jensen-Shannon divergence per spot (bits, range 0 to 1)
per_run <- do.call(rbind, lapply(metrics, function(m) data.frame(
  dataset    = as_dataset(m$dataset),
  method     = as_method(toupper(m$method)),
  seed       = as.integer(m$seed),
  runtime    = as.numeric(m$runtime_sec),
  global_mae = as.numeric(m$global_mae),
  mean_jsd   = mean(m$spot_jsd, na.rm = TRUE)
)))
if (anyNA(per_run$global_mae)) {
  warning("Some runs have NA global MAE (spots without estimate)")
}
datasets <- levels(droplevels(per_run$dataset))

## 2.2 One row per run and cell type ------------------------------------------
per_celltype <- do.call(rbind, Map(function(m, gt) {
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
  split(per_run, ~ dataset + method, drop = TRUE),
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

# 3. Lookup helpers ===========================================================
# Index of the run(s) for a dataset and method
runs_of <- function(ds, m) which(per_run$dataset == ds & per_run$method == m)

# Index of the seed-1 run (used for all spatial data)
seed1 <- function(ds, m) {
  i <- intersect(runs_of(ds, m), which(per_run$seed == 1))
  stopifnot(length(i) == 1)
  i
}

# JSD per spot, averaged over all seeds (vector named by spot)
spot_mean <- function(ds, m) {
  runs  <- metrics[runs_of(ds, m)]
  spots <- names(runs[[1]]$spot_jsd)
  rowMeans(sapply(runs, function(r) r$spot_jsd[spots]), na.rm = TRUE)
}

# 4. Statistical tests ========================================================
test_row <- function(comparison, dataset, method, p_value, median_diff = NA_real_) {
  data.frame(comparison, dataset, method, p_value, median_diff)
}

## 4.1 Runtime, CARD vs SPADE -------------------------------------------------
# Rank-sum test across seeds (unpaired: seeds only change method randomness)
runtime_tests <- do.call(rbind, lapply(datasets, function(ds) {
  p <- wilcox.test(per_run$runtime[runs_of(ds, "CARD")],
                   per_run$runtime[runs_of(ds, "SPADE")])$p.value
  test_row("runtime", ds, NA, p)
}))

## 4.2 JSD, CARD vs SPADE -----------------------------------------------------
# Signed-rank test across spots (paired by spot name); difference = CARD - SPADE
jsd_tests <- do.call(rbind, lapply(datasets, function(ds) {
  card  <- spot_mean(ds, "CARD")
  spade <- spot_mean(ds, "SPADE")[names(card)]
  test_row("jsd", ds, NA, wilcox.test(card, spade, paired = TRUE)$p.value,
           median(card - spade, na.rm = TRUE))
}))

## 4.3 Shuffled vs baseline, per method ---------------------------------------
# One-sided signed-rank test across spots (H1: JSD is higher after shuffling)
shuffle_tests <- do.call(rbind, lapply(method_order, function(m) {
  base <- spot_mean("baseline", m)
  shuf <- spot_mean("shuffled", m)[names(base)]
  p    <- wilcox.test(shuf, base, paired = TRUE, alternative = "greater")$p.value
  test_row("shuffle", NA, m, p, median(shuf - base, na.rm = TRUE))
}))

tests <- rbind(runtime_tests, jsd_tests, shuffle_tests)

## 4.4 Cell type abundance vs MAE ---------------------------------------------
abundance_agg <- aggregate(cbind(mae, true_abund) ~ dataset + method + cell_type,
                           data = per_celltype, FUN = mean)   # mean over seeds

# Spearman correlation (complex data only)
spearman_stats <- do.call(rbind, lapply(method_order, function(m) {
  d    <- subset(abundance_agg, dataset == "complex" & method == m)
  test <- suppressWarnings(cor.test(d$true_abund, d$mae, method = "spearman"))
  data.frame(method = as_method(m), rho = unname(test$estimate), p_val = test$p.value)
}))

# 5. Spatial sensitivity data (delta JSD = shuffled - baseline) ===============

## 5.1 Per seed (seed numbers pair runs for display only) ---------------------
delta_seed <- do.call(rbind, lapply(method_order, function(m) {
  base  <- per_run[runs_of("baseline", m), ]
  shuf  <- per_run[runs_of("shuffled", m), ]
  seeds <- sort(intersect(base$seed, shuf$seed))
  data.frame(method = as_method(m), seed = seeds,
             mean_delta_jsd = shuf$mean_jsd[match(seeds, shuf$seed)] -
                              base$mean_jsd[match(seeds, base$seed)])
}))

## 5.2 Per spot (seed 1) ------------------------------------------------------
delta_map <- do.call(rbind, lapply(method_order, function(m) {
  i_base <- seed1("baseline", m)
  coords <- gts[[i_base]]$coords      # original (unshuffled) positions
  spots  <- rownames(coords)
  data.frame(method = as_method(m), spot = spots,
             x = coords[, 1], y = coords[, 2],
             delta_jsd = as.numeric(metrics[[seed1("shuffled", m)]]$spot_jsd[spots] -
                                    metrics[[i_base]]$spot_jsd[spots]))
}))

# 6. Spatial data per spot (seed 1) ===========================================

## 6.1 JSD --------------------------------------------------------------------
spot_jsd <- do.call(rbind, lapply(datasets, function(ds) {
  do.call(rbind, lapply(method_order, function(m) {
    i      <- seed1(ds, m)
    coords <- gts[[i]]$coords
    data.frame(dataset = ds, method = m, spot = rownames(coords),
               x = coords[, 1], y = coords[, 2],
               jsd = unname(metrics[[i]]$spot_jsd[rownames(coords)]))
  }))
}))

## 6.2 Proportions: ground truth (GT), CARD, SPADE ----------------------------
spot_props <- do.call(rbind, lapply(datasets, function(ds) {
  gt    <- gts[[seed1(ds, "CARD")]]
  spots <- rownames(gt$P)
  types <- colnames(gt$P)
  do.call(rbind, lapply(c("GT", method_order), function(src) {
    P <- if (src == "GT") gt$P else readRDS(pred_files[seed1(ds, src)])$proportions
    data.frame(dataset = ds, method = src, spot = spots,
               x = gt$coords[spots, 1], y = gt$coords[spots, 2],
               cell_type = rep(types, each = length(spots)),
               proportion = as.vector(P[spots, types]), row.names = NULL)
  }))
}))

# 7. Save =====================================================================
saveRDS(list(
  per_run        = per_run,
  per_celltype   = per_celltype,
  summary        = summary_df,
  tests          = tests,
  abundance_agg  = abundance_agg,
  spearman_stats = spearman_stats,
  delta_seed     = delta_seed,
  delta_map      = delta_map,
  spot_props     = spot_props
), outputs[["reporting.data"]])