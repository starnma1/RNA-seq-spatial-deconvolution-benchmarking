# =============================================================================
# run_spade.R
# Deconvolve simulated spots with SPADE (Lu, Chen & An 2024).
#
# SPADE has three steps:
#   1. spatial domains with SpaGCN   (Python, run_spagcn.py is called from here)
#   2. per-domain cell-type selection (Lasso per spot + adaptive threshold)
#   3. per-spot proportions with only the selected cell types
#
# Input:
#   one SpatialExperiment .rds per simulated dataset:
#     counts(spe)              genes x spots (raw)
#     spatialCoords(spe)       x, y
#     metadata(spe)$reference  SCE of the reference donors (celltype + donor columns)
#     reducedDim(spe, "truth") ground truth  -> NOT used here (only in metrics)
# Output (.rds): list(proportions = spots x cell types, domains, selected, ...)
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
  library(presto) # faster implementation of wilcoxon rank sum test for finding markers
})

# ---- 1. Config --------------------------------------------------------------------

# For parsing in the CLI
opt <- parse_args(OptionParser(option_list = list(
  make_option("--data.spe",   default = "data/SPE/complex_tumor_SPE.rds",
              help = "input bundle (.rds)"),
  make_option("--output",     default = "methods.proportions=output/SPADE/SPADE_prediction-complex_tumor.rds",
              help = "output as id=path"),
  make_option("--n_domains",  type = "integer", default = 4,
              help = "number of SpaGCN domains"),
  make_option("--name"),        # extra flags omnibenchmark may send; ignored
  make_option("--output_dir")
)))

# Configurations
cfg <- list(
  input_file   = opt$data.spe,                          # from --data.spe
  out_file     = sub("^[^=]*=", "", opt$output),        # from --output, "id=path" -> path
  
  python        = {
    p <- Sys.which("python")
    if (!nzchar(p) && nzchar(Sys.getenv("CONDA_PREFIX"))) {
      p <- file.path(Sys.getenv("CONDA_PREFIX"), "bin", "python")
    }
    if (!nzchar(p) || !file.exists(p)) {
      stop("Could not find 'python' in PATH or CONDA_PREFIX; activate the sta426 environment first.")
    }
    p
  },
  spagcn_script = "scripts/SPADE_run/SPADEgcn_run.py",
  n_domains     = opt$n_domains,                        # from --n_domains
  seed          = 1,
  
  n_markers          = 50,
  max_cells_per_type = 500,
  offset             = NULL
)

set.seed(cfg$seed)

# ---- 2. Load inputs -----------------------------------------------------------------
spe <- readRDS(cfg$input_file)

# Take ONLY what the method may see: counts, coordinates, reference (no truth)
spatial <- SpatialExperiment(assays = list(counts = counts(spe$spe)),
                             spatialCoords = spatialCoords(spe$spe))
colnames(spatial) <- colnames(spe$spe)
ref  <- spe$reference
info <- spe$cfg                                # FIX: keep simulation settings
rm(spe)

# Spot coordinates
xy <- spatialCoords(spatial)

spatial_count <- as(counts(spatial), "CsparseMatrix")
ref_count     <- as(counts(ref), "CsparseMatrix")
ref_ct        <- as.character(colData(ref)$cell_type)
ref_donor     <- as.character(colData(ref)$sample)

# Get cell types + safe internal IDs (CT01, CT02, ...)       # FIX
cell_types <- sort(unique(ref_ct))
ct_ids     <- sprintf("CT%02d", seq_along(cell_types))
name_of    <- setNames(cell_types, ct_ids)                 # CT01 -> real name
ref_ct_id  <- ct_ids[match(ref_ct, cell_types)]            # one CT id per cell

# Only genes measured in both datasets
shared_genes  <- intersect(rownames(ref_count), rownames(spatial_count))
ref_count     <- ref_count[shared_genes, ]
spatial_count <- spatial_count[shared_genes, ]

# Start the timer now
t_start <- Sys.time()  

# ---- 3. Marker genes per cell type (sign_list) ----------------------------------------
seu <- CreateSeuratObject(ref_count)
Idents(seu) <- ref_ct_id                       # FIX: one label per cell
seu <- subset(seu, downsample = cfg$max_cells_per_type)   # max 500 cells per cell type
seu <- NormalizeData(seu)

markers   <- FindAllMarkers(seu, only.pos = TRUE)
sign_list <- lapply(split(markers$gene, markers$cluster), head, cfg$n_markers)
marker_genes <- intersect(unique(unlist(sign_list)), rownames(ref_count))  # FIX: Seurat may rename genes

# ---- 4. Reference profiles with SPADE::scRefer ----------------------------------------
cells <- colnames(seu)                                   # the 500-per-type cells from section 3
pheno <- data.frame(ct    = as.character(Idents(seu)),
                    donor = ref_donor[match(cells, colnames(ref_count))],
                    row.names = cells)

eset  <- ExpressionSet(as.matrix(ref_count[marker_genes, cells]), AnnotatedDataFrame(pheno))
scref <- scRefer(eset, ct_var = "ct", sample_var = "donor")[, ct_ids]

# ---- 5. Spatial domains with SpaGCN (Python) ------------------------------------------
tmp <- file.path(tempdir(), "spagcn")
dir.create(tmp, showWarnings = FALSE)
writeMM(spatial_count, file.path(tmp, "counts.mtx"))
writeLines(rownames(spatial_count), file.path(tmp, "genes.txt"))
writeLines(colnames(spatial_count), file.path(tmp, "spots.txt"))
write.csv(data.frame(spot = colnames(spatial_count), x = xy[, 1], y = xy[, 2]),
          file.path(tmp, "coords.csv"), row.names = FALSE)

# Run the GCN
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
                colClasses = c(spot = "character"))    # FIX: keep spot IDs as text
# Renumber domains 0, 1, 2, ... without gaps (SPADE loops over 0:nlay)
dom$domain <- as.integer(factor(dom$domain)) - 1L

loc <- data.frame(location = colnames(spatial_count),
                  domain   = dom$domain[match(colnames(spatial_count), dom$spot)],
                  x = xy[, 1], y = xy[, 2],
                  row.names = colnames(spatial_count))


nlay <- max(loc$domain)   # global variable required by SPADE functions

# ---- 6. Cell-type selection per domain (SPADE::CTperDom + ctcut1) -----------------------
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

# ---- 7. Proportions per domain (SPADE::spadeDecon, as inside SPADE()) ------------------
prop_ids <- matrix(0, nrow = ncol(stcount), ncol = length(ct_ids),
                   dimnames = list(colnames(stcount), ct_ids))

for (d in 0:nlay) {
  sel   <- selected[[d + 1]]
  locs  <- loc$location[loc$domain == d]
  genes <- intersect(unique(unlist(sign_list[sel])), rownames(scref))
  
  st  <- stcount[genes, locs, drop = FALSE]
  ref <- scref[genes, sel, drop = FALSE]
  
  # spots with no counts in these genes cannot be estimated
  ok <- colSums(st) > 0
  prop_ids[locs[!ok], ] <- NA
  if (!any(ok)) next
  
  est <- spadeDecon(st[, ok, drop = FALSE], ref, w = 1,
                    yNorm = "cpm", bNorm = "cpm")[[1]]
  prop_ids[rownames(est), colnames(est)] <- est
}

# Pipeline completed
runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))   # NEW

# Back to real cell-type names
prop <- prop_ids
colnames(prop) <- name_of[colnames(prop_ids)]
selected_named <- lapply(selected, function(s) unname(name_of[s]))


# ---- 8. Save ------------------------------------------------------------------------------
dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(
  method      = "SPADE",
  proportions = prop,                  # spots x cell types (rows sum to 1)
  domains     = setNames(loc$domain, loc$location),
  selected    = selected_named,        # cell types kept per domain (for TPR/FPR)
  runtime_sec = runtime_sec,           # NEW
  info        = info,          # design, layout, reference, seed
  config      = cfg
), cfg$out_file)