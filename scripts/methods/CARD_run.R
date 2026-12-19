# =============================================================================
# run_card.R
# Deconvolve simulated spots with CARD.
#
# Input:
#   one SpatialExperiment .rds per simulated dataset:
#     counts(spe)              genes x spots (raw)
#     spatialCoords(spe)       x, y
#     metadata(spe)$reference  SCE of the reference donors (celltype + donor columns)
#     reducedDim(spe, "truth") ground truth  -> NOT used here (only in metrics)
# Output (.rds): list(proportions = spots x cell types, runtime_sec, ...)
# =============================================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(Matrix)
  library(CARD)
  library(tidyverse)
  library(optparse)                                       # NEW
})

# ---- 1. Config ------------------------------------------------------------------

# NEW: for parsing in the CLI
opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.spe", default = "data/SPE/skin_SPE_original.rds",
              help = "input bundle (.rds)"),
  make_option("--output", default = "methods.proportions=output/CARD/CARD_prediction-skin_original.rds",
              help = "output as id=path"),
  make_option("--name"),        # extra flags omnibenchmark may send; ignored
  make_option("--output_dir")
)))

cfg <- list(
  input_file   = opt$data.spe,                          # NEW: from --data.spe
  out_file     = sub("^[^=]*=", "", opt$output),        # NEW: from --output, "id=path" -> path
  
  min_count_gene = 100,          # CARD defaults
  min_count_spot = 5
)

# ---- 2. Load and reshape inputs -------------------------------------------------
spe <- readRDS(cfg$input_file)

# Take ONLY what the method may see: counts, coordinates, reference (no truth)
spatial <- SpatialExperiment(assays = list(counts = counts(spe$spe)),
                             spatialCoords = spatialCoords(spe$spe))

# FIX: keep the spot names from the original SPE (the rebuilt one loses them)
spot_names <- colnames(spe$spe)
if (is.null(spot_names)) spot_names <- rownames(spatialCoords(spe$spe))

# Get the reference
ref <- spe$reference

# FIX: keep the simulation settings for the output
info <- spe$cfg

# Remove the spe object (we have what we need!)
rm(spe)

# Spot coordinates
xy <- spatialCoords(spatial)

# Reference: genes x cells counts + one row of metadata per cell
sc_count <- as(counts(ref), "CsparseMatrix")
sc_meta  <- data.frame(
  cellType   = as.character(colData(ref)$cell_type),
  sampleInfo = as.character(colData(ref)$sample),
  row.names  = colnames(sc_count)
)

# FIX: define the cell types used by CARD
cell_types <- sort(unique(sc_meta$cellType))

# Spatial: genes x spots counts + spot coordinates
spatial_count <- as(counts(spatial), "CsparseMatrix")
xy <- spatialCoords(spatial)

# Add colnames
colnames(spatial_count) <- rownames(xy)

spatial_location <- data.frame(x = xy[, 1], y = xy[, 2])

# FIX: row names of the locations must match the count columns
rownames(spatial_location) <- colnames(spatial_count)


# ---- 3. Run CARD ------------------------------------------------------------------
t_start <- Sys.time()                                     # NEW: start timer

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

runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))   # NEW

# ---- 4. Tidy output: all spots x all cell types ---------------------------------
# CARD can drop low-count spots -> those get NA so every run has the same shape
est <- CARD_obj@Proportion_CARD
prop <- matrix(NA_real_, nrow = ncol(spatial_count), ncol = length(cell_types),
               dimnames = list(colnames(spatial_count), cell_types))
prop[rownames(est), colnames(est)] <- est

# ---- 5. Save ----------------------------------------------------------------------
# FIX: create the output folder if it doesn't exist
dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)   # NEW

saveRDS(list(
  method      = "CARD",
  proportions = prop,          # spots x cell types (rows sum to 1, NA = dropped)
  runtime_sec = runtime_sec,   # NEW
  info        = info,          # design, layout, reference, seed
  config      = cfg
), cfg$out_file)
