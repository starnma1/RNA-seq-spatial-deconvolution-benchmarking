# =============================================================================
# CARD_run.R
# Deconvolve simulated spots with CARD.
#
# Omnibenchmark contract (methods stage):
#   --data.spe    path to the SPE bundle from the data-generation stage
#                 list(spe = SpatialExperiment, reference = SCE, cfg = ...)
#                 (the GT is a separate file and is NEVER read here)
#   --output_dir  folder to write into (given by omnibenchmark)
#   --name        dataset name, e.g. "baseline" (given by omnibenchmark)
#   --seed        parameter from the plan
#
# Output: <output_dir>/<name>.proportions.rds
#   list(proportions = spots x cell types, runtime_sec, ...)
#   -> must match the output path declared in benchmark.yaml
#
# The reference is downsampled to at most 500 cells per cell type (as in SPADE),
# both to fit in memory and so that each seed uses a different reference subset.
#
# Manual use (no args) falls back to the defaults below.
# =============================================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(Matrix)
  library(CARD)
  library(optparse)
})

# ---- 1. Arguments & config ------------------------------------------------------

opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.spe",   default = "data/SPE/baseline_SPE.rds",
              help = "input SPE bundle (.rds)"),
  make_option("--output_dir", default = "output/CARD",
              help = "output folder"),
  make_option("--name",       default = "baseline",
              help = "dataset name, used in the output file name"),
  make_option("--seed",       type = "integer", default = 1,
              help = "random seed")
)))

cfg <- list(
  input_file     = opt$data.spe,
  out_file       = file.path(opt$output_dir, paste0(opt$name, ".proportions.rds")),
  seed           = opt$seed,
  max_cells_per_type = 500,      # reference downsampling (same as SPADE)
  
  min_count_gene = 100,          # CARD defaults
  min_count_spot = 5
)

set.seed(cfg$seed)

# ---- 2. Load and reshape inputs -------------------------------------------------
bundle <- readRDS(cfg$input_file)

# Take ONLY what the method may see: counts, coordinates, reference (no truth)
spatial_count <- as(counts(bundle$spe), "CsparseMatrix")
xy            <- spatialCoords(bundle$spe)
spot_names    <- colnames(bundle$spe)
if (is.null(spot_names)) spot_names <- rownames(xy)
stopifnot(!is.null(spot_names), length(spot_names) == ncol(spatial_count))

ref  <- bundle$reference
info <- bundle$cfg                                # simulation settings, for the output
rm(bundle)

# Downsample the reference: at most max_cells_per_type cells per cell type.
# CARD builds dense matrices from the reference, so the full reference runs out
# of memory. The draw depends on the seed, so each seed sees a different subset.
ref_ct <- as.character(colData(ref)$cell_type)
keep <- unlist(lapply(split(seq_along(ref_ct), ref_ct), function(i) {
  if (length(i) > cfg$max_cells_per_type) sample(i, cfg$max_cells_per_type) else i
}), use.names = FALSE)
ref <- ref[, sort(keep)]
message("Reference downsampled to ", ncol(ref), " cells (max ",
        cfg$max_cells_per_type, " per cell type)")

# Spatial: genes x spots counts + spot coordinates, same spot names on both
colnames(spatial_count) <- spot_names
spatial_location <- data.frame(x = xy[, 1], y = xy[, 2], row.names = spot_names)

# Reference: genes x cells counts + one row of metadata per cell
sc_count <- as(counts(ref), "CsparseMatrix")
sc_meta  <- data.frame(
  cellType   = as.character(colData(ref)$cell_type),
  sampleInfo = as.character(colData(ref)$sample),
  row.names  = colnames(sc_count)
)
rm(ref)

cell_types <- sort(unique(sc_meta$cellType))

# ---- 3. Run CARD ----------------------------------------------------------------
t_start <- Sys.time()

CARD_obj <- createCARDObject(
  sc_count         = sc_count,
  sc_meta          = sc_meta,
  spatial_count    = spatial_count,
  spatial_location = spatial_location,
  ct.varname       = "cellType",
  ct.select        = cell_types,
  sample.varname   = "sampleInfo",
  minCountGene     = cfg$min_count_gene,
  minCountSpot     = cfg$min_count_spot
)
CARD_obj <- CARD_deconvolution(CARD_object = CARD_obj)

runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

# ---- 4. Tidy output: all spots x all cell types -----------------------------------
# CARD can drop low-count spots -> those get NA so every run has the same shape
est  <- CARD_obj@Proportion_CARD
prop <- matrix(NA_real_, nrow = length(spot_names), ncol = length(cell_types),
               dimnames = list(spot_names, cell_types))
prop[rownames(est), colnames(est)] <- est

n_dropped <- sum(!complete.cases(prop))
if (n_dropped > 0) message("CARD dropped ", n_dropped, " spot(s): set to NA")

# ---- 5. Save --------------------------------------------------------------------
# Small file: proportions + bookkeeping only (no counts, no reference)
dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)

saveRDS(list(
  method      = "CARD",
  dataset     = opt$name,
  seed        = cfg$seed,
  proportions = prop,          # spots x cell types (rows sum to 1, NA = dropped)
  n_dropped   = n_dropped,
  runtime_sec = runtime_sec,
  info        = info,          # simulation settings
  config      = cfg
), cfg$out_file)

message("Saved: ", cfg$out_file)