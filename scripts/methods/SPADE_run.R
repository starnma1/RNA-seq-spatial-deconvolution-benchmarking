# =============================================================================
# SPADE_run.R
# Deconvolve simulated spots with SPADE (Lu, Chen & An 2024).
#
# SPADE has three steps:
#   1. spatial domains with SpaGCN   (Python, SPADEgcn_run.py is called from here)
#   2. per-domain cell-type selection (Lasso per spot + adaptive threshold)
#   3. per-spot proportions with only the selected cell types
#
# Omnibenchmark contract (methods stage):
#   --data.spe    path to the SPE bundle from the datasets stage
#                 list(spe = SpatialExperiment, reference = SCE, cfg = ...)
#                 (the GT is a separate file and is NEVER read here)
#   --output_dir  folder to write into (given by omnibenchmark)
#   --name        dataset name, e.g. "complex" (given by omnibenchmark)
#   --seed        parameter from the plan
#   --n_domains   parameter from the plan
#   --python      optional: python with SpaGCN (default: the active conda env's)
#
# The reference is downsampled to at most 500 cells per cell type, with the same
# code and seed as CARD_run.R, so both methods see the same reference per seed.
#
# Output: <output_dir>/<name>.proportions.rds
#   list(proportions = spots x cell types, domains, selected, runtime_sec, ...)
#   -> must match the output path declared in the benchmark YAML
#
# Manual use (no args) falls back to the defaults below.
#
# Notes on the SPADE package (read from its source code):
#   - scRefer() needs a Biobase ExpressionSet and uses DENSE matrices
#     -> we keep only marker genes and downsample cells first
#   - scRefer() finds cell types with grep(), so names like "T cells" would also
#     match "T cells CD8+" -> we rename cell types to CT01, CT02, ... internally
#   - CTperDom() and SPADE() read a global variable `nlay` (= highest domain id)
#   - SPADE() breaks if a domain keeps < 2 cell types -> we run its steps
#     ourselves (same functions) and fall back to more cell types in that case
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

# ---- 1. Arguments & config ----------------------------------------------------

opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.spe",   default = "data/SPE/complex_SPE.rds",
              help = "input SPE bundle (.rds)"),
  make_option("--output_dir", default = "output/SPADE",
              help = "output folder"),
  make_option("--name",       default = "complex",
              help = "dataset name, used in the output file name"),
  make_option("--seed",       type = "integer", default = 1,
              help = "random seed"),
  make_option("--n_domains",  type = "integer", default = 4,
              help = "number of SpaGCN domains"),
  make_option("--python",     default = "/opt/anaconda3/envs/sta426/bin/python",
              help = "python with SpaGCN installed (default: python of the active conda env)")
)))

# Folder this script lives in, so the .py is found wherever omnibenchmark runs us
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) dirname(normalizePath(f)) else "scripts/methods"
})

cfg <- list(
  input_file    = opt$data.spe,
  out_file      = file.path(opt$output_dir, paste0(opt$name, ".proportions.rds")),
  python        = opt$python,
  spagcn_script = file.path(script_dir, "SPADEgcn_run.py"),
  n_domains     = opt$n_domains,
  seed          = opt$seed,

  n_markers          = 50,
  max_cells_per_type = 500,
  offset             = NULL
)

set.seed(cfg$seed)

# ---- 2. Load inputs -------------------------------------------------------------
bundle <- readRDS(cfg$input_file)

# Take ONLY what the method may see: counts, coordinates, reference (no truth)
spatial <- SpatialExperiment(assays = list(counts = counts(bundle$spe)),
                             spatialCoords = spatialCoords(bundle$spe))
colnames(spatial) <- colnames(bundle$spe)
ref_sce <- bundle$reference
info    <- bundle$cfg                                  # simulation settings
rm(bundle)

# Downsample the reference: at most max_cells_per_type cells per cell type.
# Same code and seed as CARD_run.R, so for a given seed both methods get the same
# reference cells. Done before Seurat, so the full reference never sits in memory twice.
ref_ct_all <- as.character(colData(ref_sce)$cell_type)
keep <- unlist(lapply(split(seq_along(ref_ct_all), ref_ct_all), function(i) {
  if (length(i) > cfg$max_cells_per_type) sample(i, cfg$max_cells_per_type) else i
}), use.names = FALSE)
ref_sce <- ref_sce[, sort(keep)]
message("Reference downsampled to ", ncol(ref_sce), " cells (max ",
        cfg$max_cells_per_type, " per cell type)")

xy <- spatialCoords(spatial)

spatial_count <- as(counts(spatial), "CsparseMatrix")
ref_count     <- as(counts(ref_sce), "CsparseMatrix")
ref_ct        <- as.character(colData(ref_sce)$cell_type)
ref_donor     <- as.character(colData(ref_sce)$sample)

# Cell types + safe internal IDs (CT01, CT02, ...)
cell_types <- sort(unique(ref_ct))
ct_ids     <- sprintf("CT%02d", seq_along(cell_types))
name_of    <- setNames(cell_types, ct_ids)                 # CT01 -> real name
ref_ct_id  <- ct_ids[match(ref_ct, cell_types)]            # one CT id per cell

# Only genes measured in both datasets
shared_genes  <- intersect(rownames(ref_count), rownames(spatial_count))
ref_count     <- ref_count[shared_genes, ]
spatial_count <- spatial_count[shared_genes, ]

t_start <- Sys.time()

# ---- 3. Marker genes per cell type (sign_list) ----------------------------------
seu <- CreateSeuratObject(ref_count)
Idents(seu) <- ref_ct_id                       # reference is already downsampled (section 2)
seu <- NormalizeData(seu)

markers      <- FindAllMarkers(seu, only.pos = TRUE)
sign_list    <- lapply(split(markers$gene, markers$cluster), head, cfg$n_markers)
marker_genes <- intersect(unique(unlist(sign_list)), rownames(ref_count))

# ---- 4. Reference profiles with SPADE::scRefer ----------------------------------
cells <- colnames(seu)
pheno <- data.frame(ct    = as.character(Idents(seu)),
                    donor = ref_donor[match(cells, colnames(ref_count))],
                    row.names = cells)

eset  <- ExpressionSet(as.matrix(ref_count[marker_genes, cells]), AnnotatedDataFrame(pheno))
scref <- scRefer(eset, ct_var = "ct", sample_var = "donor")[, ct_ids]

# ---- 5. Spatial domains with SpaGCN (Python) ------------------------------------
tmp <- tempfile("spagcn_")                 # unique per run: parallel jobs don't collide
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

writeMM(spatial_count, file.path(tmp, "counts.mtx"))
writeLines(rownames(spatial_count), file.path(tmp, "genes.txt"))
writeLines(colnames(spatial_count), file.path(tmp, "spots.txt"))
write.csv(data.frame(spot = colnames(spatial_count), x = xy[, 1], y = xy[, 2]),
          file.path(tmp, "coords.csv"), row.names = FALSE)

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

dom <- read.csv(file.path(tmp, "domains.csv"),
                colClasses = c(spot = "character"))
# Renumber domains 0, 1, 2, ... without gaps (SPADE loops over 0:nlay)
dom$domain <- as.integer(factor(dom$domain)) - 1L

loc <- data.frame(location = colnames(spatial_count),
                  domain   = dom$domain[match(colnames(spatial_count), dom$spot)],
                  x = xy[, 1], y = xy[, 2],
                  row.names = colnames(spatial_count))

nlay <- max(loc$domain)   # global variable required by SPADE functions

# ---- 6. Cell-type selection per domain (SPADE::CTperDom + ctcut1) ---------------
stcount <- as.matrix(spatial_count[marker_genes, ])

ctData <- CTperDom(loc = loc, stcount = stcount, scref = scref,
                   sign_list = marker_genes, lasso = TRUE)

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

# ---- 7. Proportions per domain (SPADE::spadeDecon, as inside SPADE()) -----------
prop_ids <- matrix(0, nrow = ncol(stcount), ncol = length(ct_ids),
                   dimnames = list(colnames(stcount), ct_ids))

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

  est <- spadeDecon(st[, ok, drop = FALSE], ref_d, w = 1,
                    yNorm = "cpm", bNorm = "cpm")[[1]]
  prop_ids[rownames(est), colnames(est)] <- est
}

runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

# Back to real cell-type names
prop <- prop_ids
colnames(prop) <- name_of[colnames(prop_ids)]
selected_named <- lapply(selected, function(s) unname(name_of[s]))

# ---- 8. Save --------------------------------------------------------------------
# Small file: proportions + bookkeeping only (no counts, no reference)
dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(
  method      = "SPADE",
  dataset     = opt$name,
  seed        = cfg$seed,
  proportions = prop,                  # spots x cell types
  domains     = setNames(loc$domain, loc$location),
  selected    = selected_named,        # cell types kept per domain (for TPR/FPR)
  runtime_sec = runtime_sec,
  info        = info,                  # simulation settings
  config      = cfg[setdiff(names(cfg), "python")]
), cfg$out_file)

message("Saved: ", cfg$out_file)
