# =============================================================================
# CARD_run.R
# Deconvolve simulated spots with CARD.
#
# Input: reference & spe object
# Output: Proportion.rds
#
# The reference is downsampled to at most 500 cells per cell type (as in SPADE),
# both to fit in memory and so that each seed uses a different reference subset.
# =============================================================================

# Load libraries 
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(Matrix)
  library(CARD)
  library(optparse)
})


# Set Configurations -----------------------------------------------------------

# For parsing arguments 
# Omnibenchmark passes one "--output <id>=<path>" per declared output (it can repeat),
# which optparse can't collect -> take those pairs out before parsing.
raw_args <- as.character(unlist(lapply(commandArgs(trailingOnly = TRUE), function(a)
  if (startsWith(a, "--output=")) c("--output", sub("^--output=", "", a)) else a)))
i_out    <- which(raw_args == "--output")
ob_out   <- raw_args[i_out + 1]
ob_out   <- setNames(sub("^[^=]*=", "", ob_out), sub("=.*", "", ob_out))
cli_args <- if (length(i_out)) raw_args[-c(i_out, i_out + 1)] else raw_args

# Output path: the one omnibenchmark gave for this output id, else our own naming
out_path <- function(id, fallback) if (!is.na(ob_out[id])) unname(ob_out[id]) else fallback

opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.spe", default = "data/SPE/baseline_SPE.rds", help = "input SPE bundle (.rds)"),
  make_option("--output_dir", default = "output/CARD", help = "output folder"),
  make_option("--name",       default = "baseline", help = "dataset name, used in the output file name"),
  make_option("--seed",       type = "integer", default = 1, help = "random seed (omni will loop)")
)), args = cli_args)

# Define the configurations
cfg <- list(
  input_file     = opt$data.spe,
  out_file       = out_path("methods.proportions",
                            file.path(opt$output_dir, paste0(opt$name, ".proportions.rds"))),
  seed           = opt$seed,
  max_cells_per_type = 500,      # reference downsampling (same as SPADE)
  min_count_gene = 100,          # CARD defaults
  min_count_spot = 5
)

set.seed(cfg$seed)

# Load and reshape inputs ------------------------------------------------------

# Read in the file (reference + spe)
bundle <- readRDS(cfg$input_file)

# Take ONLY what the method may see: counts, coordinates, reference (no truth)
spatial_count <- as(counts(bundle$spe), "CsparseMatrix")
xy            <- spatialCoords(bundle$spe)
spot_names    <- colnames(bundle$spe)

# Bundle what we need, remove th rest
ref  <- bundle$reference
info <- bundle$cfg
rm(bundle)

# Downsample the reference -----------------------------------------------------

# Each sample depends on the seed, we will obtain diff predictions (!!)
ref_ct <- colData(ref)$cell_type

# Sample 500 cells of each cell type, otherwise just keep all the cells if less then 500
keep <- unlist(lapply(split(seq_along(ref_ct), ref_ct), function(i) {
  if (length(i) > cfg$max_cells_per_type){
    sample(i, cfg$max_cells_per_type)
  }  else {
    i
  }
}), use.names = FALSE)

# Overwrite reference with the cells to keep
ref <- ref[, sort(keep)]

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

# Run CARD ---------------------------------------------------------------------

# Start run time
t_start <- Sys.time()

# Create the CARD Object containing all the necessary info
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

# Run the deconvolution
CARD_obj <- CARD_deconvolution(CARD_object = CARD_obj)

# End timer
runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

# Tidy output -----------------------------------------------------------------

# Grab the estimated proportions
est  <- CARD_obj@Proportion_CARD

# In case CARD dropped some spots, rewrite the object with all 3000 og spots
prop <- matrix(NA_real_, nrow = length(spot_names), ncol = length(cell_types),
               dimnames = list(spot_names, cell_types))
prop[rownames(est), colnames(est)] <- est

# Test how many spots were dropped and report
n_dropped <- sum(!complete.cases(prop))
if (n_dropped > 0) message("CARD dropped ", n_dropped, " spot(s): set to NA")

# Save -------------------------------------------------------------------------

dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)

# Save the entire bundle :=)
saveRDS(list(
  method      = "CARD",
  dataset     = if (!is.null(info$condition)) info$condition else opt$name,
  seed        = cfg$seed,
  proportions = prop,
  n_dropped   = n_dropped,
  runtime_sec = runtime_sec,
  info        = info,
  config      = cfg
), cfg$out_file)
