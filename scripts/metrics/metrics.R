#!/usr/bin/env Rscript
# =============================================================================
# metrics.R (Omnibenchmark-ready)
# =============================================================================

suppressPackageStartupMessages({
  library(optparse)
})

# ---- 1. CLI contract -------------------------------------------------------
option_list <- list(
  make_option("--pred",       type = "character", default = NULL),
  make_option("--gt",         type = "character", default = NULL),
  make_option("--output_dir", type = "character", default = "."),
  make_option("--name",       type = "character", default = "metrics"),
  make_option("--dataset",    type = "character", default = NA_character_),
  make_option("--method",     type = "character", default = NA_character_),
  make_option("--seed",       type = "integer",   default = NA_integer_),
  make_option("--write_rds",  type = "logical",   default = TRUE)
)
opt <- parse_args(OptionParser(option_list = option_list))

stopifnot(
  !is.null(opt$pred), nzchar(opt$pred), file.exists(opt$pred),
  !is.null(opt$gt),   nzchar(opt$gt),   file.exists(opt$gt)
)
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Load & align -------------------------------------------------------
gt <- readRDS(opt$gt)
P  <- gt$P
rm(gt)

pred    <- readRDS(opt$pred)
runtime <- pred$runtime_sec
Phat    <- pred$proportions
rm(pred)

stopifnot(
  !is.null(P), !is.null(Phat),
  setequal(colnames(P), colnames(Phat)),
  setequal(rownames(P), rownames(Phat))
)

spots <- rownames(P)
P     <- P[spots, , drop = FALSE]
Phat  <- Phat[spots, colnames(P), drop = FALSE]

stopifnot(
  identical(dim(P), dim(Phat)),
  !anyNA(Phat),
  all(Phat >= 0),
  all(abs(rowSums(P) - 1) < 1e-6),
  all(abs(rowSums(Phat) - 1) < 1e-6)
)

# ---- 3. Metrics ------------------------------------------------------------
runtime_sec  <- as.numeric(runtime)
global_mae   <- mean(abs(P - Phat))
celltype_mae <- colMeans(abs(P - Phat))

jsd <- function(p, q) {
  m  <- (p + q) / 2
  kl <- function(a, b) {
    idx <- a > 0
    sum(a[idx] * log2(a[idx] / b[idx]))
  }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}

spot_jsd <- vapply(
  seq_len(nrow(P)),
  function(i) jsd(P[i, ], Phat[i, ]),
  numeric(1)
)
names(spot_jsd) <- rownames(P)

# ---- 4. Export metrics TSV (4x2 + optional provenance columns) ------------
fmt_num <- function(x) sprintf("%.10g", x)
pack_kv <- function(x) paste(paste0(names(x), ":", fmt_num(x)), collapse = ";")

metrics_tbl <- data.frame(
  metric = c("runtime_sec", "global_mae", "celltype_mae", "spot_jsd"),
  value  = c(
    fmt_num(runtime_sec),
    fmt_num(global_mae),
    pack_kv(celltype_mae),
    pack_kv(spot_jsd)
  ),
  stringsAsFactors = FALSE
)

if (!is.na(opt$dataset) && nzchar(opt$dataset)) metrics_tbl$dataset <- opt$dataset
if (!is.na(opt$method)  && nzchar(opt$method))  metrics_tbl$method  <- opt$method
if (!is.na(opt$seed))                           metrics_tbl$seed    <- opt$seed

out_tsv <- file.path(opt$output_dir, paste0(opt$name, ".metrics.tsv"))
write.table(metrics_tbl, file = out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

if (isTRUE(opt$write_rds)) {
  out_rds <- file.path(opt$output_dir, paste0(opt$name, ".metrics.rds"))
  saveRDS(
    list(
      dataset      = opt$dataset,
      method       = opt$method,
      seed         = opt$seed,
      runtime_sec  = runtime_sec,
      global_mae   = global_mae,
      celltype_mae = celltype_mae,
      spot_jsd     = spot_jsd
    ),
    file = out_rds
  )
}

cat("Wrote metrics to:", out_tsv, "\n")