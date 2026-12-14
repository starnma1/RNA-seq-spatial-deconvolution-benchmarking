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
})

# ---- 1. Config ------------------------------------------------------------------
cfg <- list(
  input_file   = "data/sim/skin_organized_full_seed1.rds",
  out_file     = "results/CARD/skin_organized_full_seed1_CARD.rds",
  celltype_col = "celltype",     # column in colData(ref)
  donor_col    = "donor",        # column in colData(ref)
  min_count_gene = 100,          # CARD defaults
  min_count_spot = 5
)

# ---- 2. Load and reshape inputs -------------------------------------------------
spe <- readRDS(cfg$input_file)

# Take ONLY what the method may see: counts, coordinates, reference (no truth)
spatial <- SpatialExperiment(assays = list(counts = counts(spe)),
                             spatialCoords = spatialCoords(spe))

colnames(spatial) <- colnames(spe)
ref <- metadata(spe)$reference
info <- metadata(spe)$info
rm(spe)

# Spot coordinates
xy <- spatialCoords(spatial)

# Reference: genes x cells counts + one row of metadata per cell
sc_count <- as(counts(ref), "CsparseMatrix")
sc_meta  <- data.frame(
  cellType   = as.character(ref[[cfg$celltype_col]]),
  sampleInfo = as.character(ref[[cfg$donor_col]]),
  row.names  = colnames(sc_count)
)

# Spatial: genes x spots counts + spot coordinates
spatial_count    <- as(counts(spatial), "CsparseMatrix")
spatial_location <- data.frame(
  x = xy[, 1],
  y = xy[, 2],
  row.names = colnames(spatial_count)
)

cell_types <- sort(unique(sc_meta$cellType))

# ---- 3. Run CARD ------------------------------------------------------------------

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

# ---- 4. Tidy output: all spots x all cell types ---------------------------------
# CARD can drop low-count spots -> those get NA so every run has the same shape
est <- CARD_obj@Proportion_CARD
prop <- matrix(NA_real_, nrow = ncol(spatial_count), ncol = length(cell_types),
               dimnames = list(colnames(spatial_count), cell_types))
prop[rownames(est), colnames(est)] <- est

# ---- 5. Save ----------------------------------------------------------------------
saveRDS(list(
  method      = "CARD",
  proportions = prop,          # spots x cell types (rows sum to 1, NA = dropped)
  info        = info,          # design, layout, reference, seed
  config      = cfg
), cfg$out_file)