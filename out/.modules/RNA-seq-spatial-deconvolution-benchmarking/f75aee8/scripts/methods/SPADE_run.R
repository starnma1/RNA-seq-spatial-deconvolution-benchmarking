# =============================================================================
# SPADE_run.R
# Deconvolve simulated spots with SPADE (Lu, Chen & An 2024).
#
# SPADE has three steps:
#   1. spatial domains with SpaGCN   (Python, SPADEgcn_run.py is called from here)
#   2. per-domain cell-type selection (Lasso per spot + adaptive threshold)
#   3. per-spot proportions with only the selected cell types
#
# The reference is downsampled to at most 500 cells per cell type, with the same
# code and seed as CARD_run.R, so both methods see the same reference per seed.
#
# Output: <output_dir>/<name>.proportions.rds
# =============================================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(Matrix)
  library(Biobase)
  library(SPADE)
  library(Seurat)
  library(optparse)
  library(presto) # faster wilcoxon rank sum test for finding markers
})

# Arguments & config -----------------------------------------------------------

# Parsing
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
  make_option("--data.spe",   default = "data/SPE/complex_SPE.rds", help = "input SPE bundle (.rds)"),
  make_option("--output_dir", default = "output/SPADE", help = "output folder"),
  make_option("--name",       default = "complex", help = "dataset name, used in the output file name"),
  make_option("--seed",       type = "integer", default = 1, help = "random seed"),
  make_option("--n_domains",  type = "integer", default = 4, help = "number of SpaGCN domains"),
  make_option("--python",     default = unname(Sys.which("python")), help = "python with SpaGCN installed (default: python of the active conda env)")
)), args = cli_args)

# Folder this script lives in, so the .py is found wherever omnibenchmark runs us
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else "scripts/methods"

# Set configurations
cfg <- list(
  input_file    = opt$data.spe,
  out_file      = out_path("methods.proportions",
                           file.path(opt$output_dir, paste0(opt$name, ".proportions.rds"))),
  python        = opt$python,
  spagcn_script = file.path(script_dir, "SPADEgcn_run.py"),
  n_domains     = opt$n_domains,
  seed          = opt$seed,
  
  n_markers          = 50,
  max_cells_per_type = 500,
  offset             = NULL
)

set.seed(cfg$seed)

# Load inputs ------------------------------------------------------------------
bundle <- readRDS(cfg$input_file)

# Take ONLY what the method may see
spatial <- SpatialExperiment(assays = list(counts = counts(bundle$spe)),
                             spatialCoords = spatialCoords(bundle$spe))

# Keep the spot names (rebuilding the SPE drops them)
colnames(spatial) <- colnames(bundle$spe)

# Store the sce reference and info from SPE
ref_sce <- bundle$reference
info    <- bundle$cfg

# Remove the GT and other things from session
rm(bundle)

# Downsample the reference: at most max_cells_per_type cells per cell type.
# Same code and seed as CARD_run.R, so for a given seed both methods get the same
# reference cells. Done before Seurat, so the full reference never sits in memory twice.
ref_ct_all <- colData(ref_sce)$cell_type

# Define the sample of 500 cells
keep <- unlist(lapply(split(seq_along(ref_ct_all), ref_ct_all), function(i) {
  if (length(i) > cfg$max_cells_per_type) sample(i, cfg$max_cells_per_type) else i
}), use.names = FALSE)

# Store only the reference of the sampled cells
ref_sce <- ref_sce[, sort(keep)]

# Store the xy
xy <- spatialCoords(spatial)

# Gather all the objects for downstream in the right format
spatial_count <- as(counts(spatial), "CsparseMatrix")
ref_count     <- as(counts(ref_sce), "CsparseMatrix")
ref_ct        <- colData(ref_sce)$cell_type
ref_donor     <- colData(ref_sce)$sample

# FIX: safe internal cell-type IDs (CT01, CT02, ...).
# SPADE's CTperDom() uses model.matrix(), which wraps names with spaces/hyphens
# (e.g. "Cancer Epithelial", "T-cells") in backticks, and scRefer() uses grep().
cell_types <- sort(unique(as.character(ref_ct)))
ct_ids     <- sprintf("CT%02d", seq_along(cell_types))
name_of    <- setNames(cell_types, ct_ids)                 # CT01 -> real name
ref_ct_id  <- ct_ids[match(as.character(ref_ct), cell_types)]   # one CT id per cell

# Start the timer
t_start <- Sys.time()

# Marker genes per cell type (sign_list) ---------------------------------------
seu <- CreateSeuratObject(ref_count)
Idents(seu) <- ref_ct_id
seu <- NormalizeData(seu)

# Find markers
markers      <- FindAllMarkers(seu, only.pos = TRUE)

# Store all the gene markers + then store only the unique ones so that none overlap
sign_list    <- lapply(split(markers$gene, markers$cluster), head, cfg$n_markers)
marker_genes <- intersect(unique(unlist(sign_list)), rownames(ref_count))

# Reference profiles with SPADE::scRefer ---------------------------------------

# Store the cells we will use for SPADE (ref and spe)
cells <- colnames(seu)

# Match the donor, cell type and cell sequenced
pheno <- data.frame(ct    = as.character(Idents(seu)),
                    donor = ref_donor[match(cells, colnames(ref_count))],
                    row.names = cells)

# Build the cells and gene markers expression profiles for downstream
eset  <- ExpressionSet(as.matrix(ref_count[marker_genes, cells]), AnnotatedDataFrame(pheno))
scref <- scRefer(eset, ct_var = "ct", sample_var = "donor")[, ct_ids]

# Spatial domains with SpaGCN (Python) -----------------------------------------

# Create temp folder for these results, then delete it after
tmp <- tempfile("spagcn_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

# For python to be able to read the spots x counts
writeMM(spatial_count, file.path(tmp, "counts.mtx"))
writeLines(rownames(spatial_count), file.path(tmp, "genes.txt"))
writeLines(colnames(spatial_count), file.path(tmp, "spots.txt"))
write.csv(data.frame(spot = colnames(spatial_count), x = xy[, 1], y = xy[, 2]),
          file.path(tmp, "coords.csv"), row.names = FALSE)

# Run the Graphical Convolution Network to determine Spatial Domains
status <- system2(cfg$python, c(
  cfg$spagcn_script,
  "--counts",    file.path(tmp, "counts.mtx"),
  "--genes",     file.path(tmp, "genes.txt"),
  "--spots",     file.path(tmp, "spots.txt"),
  "--coords",    file.path(tmp, "coords.csv"),
  "--n_domains", cfg$n_domains,
  "--seed",      cfg$seed,
  "--out",       file.path(tmp, "domains.csv")
))
if (status != 0) stop("SpaGCN failed (exit code ", status, ")")

# Read the spatial domains into the session
dom <- read.csv(file.path(tmp, "domains.csv"),
                colClasses = c(spot = "character"))

# Renumber domains 0, 1, 2, ... without gaps (SPADE loops over 0:nlay)
dom$domain <- as.integer(factor(dom$domain)) - 1L

# Create the necessary SPADE object with all info
loc <- data.frame(location = colnames(spatial_count),
                  domain   = dom$domain[match(colnames(spatial_count), dom$spot)],
                  x = xy[, 1], y = xy[, 2],
                  row.names = colnames(spatial_count))

# Number of Layers/Domains to go through
nlay <- max(loc$domain)

# Cell-type selection per domain (SPADE::CTperDom + ctcut1) --------------------

# Store marker counts per spot
stcount <- as.matrix(spatial_count[marker_genes, ])

# Obtain cell types per domain to look through (Lasso regression)
ctData <- CTperDom(loc = loc, stcount = stcount, scref = scref,
                   sign_list = marker_genes, lasso = TRUE)

# Go through the lasso coefficients and store the ones that stand out
selected <- lapply(seq_len(nlay + 1), function(d) {
  sel <- ctcut1(ctData, d, cutoff = 0, offset = cfg$offset)
  if (length(sel) < 2) {
    # fallback 1: any cell type with a non-zero Lasso coefficient in this domain
    coefs <- ctData[[d]]
    sel <- rownames(coefs)[rowSums(abs(coefs) > 0) > 0]
    if (length(sel) < 2) sel <- ct_ids        # fallback 2: all cell types
    message("Domain ", d - 1, ": < 2 cell types selected, using fallback (",
            length(sel), " types)")
  }
  sel
})
names(selected) <- paste0("domain_", 0:nlay)

# Proportions per domain (SPADE::spadeDecon, as inside SPADE()) ----------------
prop_ids <- matrix(0, nrow = ncol(stcount), ncol = length(ct_ids),
                   dimnames = list(colnames(stcount), ct_ids))

# Fill in the Proportion matrix for each spatial domain
for (d in 0:nlay) {
  sel   <- selected[[d + 1]]
  locs  <- loc$location[loc$domain == d]
  genes <- intersect(unique(unlist(sign_list[sel])), rownames(scref))
  
  st    <- stcount[genes, locs, drop = FALSE]
  ref_d <- scref[genes, sel, drop = FALSE]
  
  # spots with no counts in these genes cannot be estimated
  ok <- colSums(st) > 0
  prop_ids[locs[!ok], ] <- NA
  if (!any(ok)) next
  
  # Spade deconvolution
  est <- spadeDecon(st[, ok, drop = FALSE], ref_d, w = 1,
                    yNorm = "cpm", bNorm = "cpm")[[1]]
  prop_ids[rownames(est), colnames(est)] <- est
}

# End runtime
runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

# Back to real cell-type names
prop <- prop_ids
colnames(prop) <- name_of[colnames(prop_ids)]
selected_named <- lapply(selected, function(s) unname(name_of[s]))

# Save --------------------------------------------------------------------
dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)

# Save bundle
saveRDS(list(
  method      = "SPADE",
  dataset     = if (!is.null(info$condition)) info$condition else opt$name,
  seed        = cfg$seed,
  proportions = prop,                  # spots x cell types
  domains     = setNames(loc$domain, loc$location),
  selected    = selected_named,        # cell types kept per domain (for TPR/FPR)
  runtime_sec = runtime_sec,
  info        = info,                  # simulation settings
  config      = cfg[setdiff(names(cfg), "python")]
), cfg$out_file)
