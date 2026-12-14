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
})

# ---- 1. Config --------------------------------------------------------------------
cfg <- list(
  input_file   = "data/sim/skin_organized_full_seed1.rds",
  out_file     = "results/SPADE/skin_organized_full_seed1_SPADE.rds",
  celltype_col = "celltype",
  donor_col    = "donor",
  
  # SpaGCN
  python        = "python",              # path to the python of your SpaGCN env
  spagcn_script = "scripts/run_spagcn.py",
  n_domains     = 4,                     # e.g. number of zones in the design
  seed          = 1,
  
  # Reference / markers
  n_markers         = 50,    # marker genes per cell type
  max_cells_per_type = 500,  # downsample reference (scRefer uses dense matrices)
  
  # Cell-type selection threshold (SPADE's ctcut1); NULL = package default
  # (mean of all Lasso coefficients). The SPADE tutorial used offset = 10.
  offset = NULL
)

set.seed(cfg$seed)

# ---- 2. Load inputs -----------------------------------------------------------------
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

spatial_count <- as(counts(spatial), "CsparseMatrix")
ref_count     <- as(counts(ref), "CsparseMatrix")
ref_ct        <- as.character(ref[[cfg$celltype_col]])
ref_donor     <- as.character(ref[[cfg$donor_col]])

# Safe internal cell-type ids (CT01, CT02, ...) and the map back to real names
cell_types <- sort(unique(ref_ct))
ct_ids     <- sprintf("CT%02d", seq_along(cell_types))
id_of      <- setNames(ct_ids, cell_types)
name_of    <- setNames(cell_types, ct_ids)
ref_ct_id  <- unname(id_of[ref_ct])

# Only genes measured in both datasets
shared_genes  <- intersect(rownames(ref_count), rownames(spatial_count))
ref_count     <- ref_count[shared_genes, ]
spatial_count <- spatial_count[shared_genes, ]


# ---- 3. Marker genes per cell type (sign_list) ----------------------------------------
# The paper used Seurat::FindAllMarkers; here a simple, fast equivalent:
# top genes by log2 fold change (cell type vs. all others), expressed in >= 25 %
# of that cell type's cells.
cpm <- ref_count %*% Diagonal(x = 1e6 / pmax(colSums(ref_count), 1))
groups <- sparseMatrix(i = seq_along(ref_ct_id), j = match(ref_ct_id, ct_ids),
                       x = 1, dims = c(length(ref_ct_id), length(ct_ids)))
n_per_ct <- colSums(groups)

sum_ct  <- as.matrix(cpm %*% groups)                          # genes x cell types
mean_ct <- sweep(sum_ct, 2, n_per_ct, "/")
mean_rest <- sweep(rowSums(sum_ct) - sum_ct, 2, length(ref_ct_id) - n_per_ct, "/")
detected <- ref_count; detected@x <- as.numeric(detected@x > 0)   # 1 if gene detected
pct_ct  <- sweep(as.matrix(detected %*% groups), 2, n_per_ct, "/")

sign_list <- lapply(seq_along(ct_ids), function(k) {
  lfc <- log2((mean_ct[, k] + 1) / (mean_rest[, k] + 1))
  lfc[pct_ct[, k] < 0.25] <- -Inf
  top <- head(order(lfc, decreasing = TRUE), cfg$n_markers)
  rownames(mean_ct)[top[is.finite(lfc[top]) & lfc[top] > 0]]
})
names(sign_list) <- ct_ids
marker_genes <- unique(unlist(sign_list))
cat("Marker genes:", length(marker_genes), "\n")

# ---- 4. Reference profiles with SPADE::scRefer ----------------------------------------
# Downsample cells per type, keep only marker genes (dense matrix stays small)
keep_cells <- unlist(lapply(split(seq_along(ref_ct_id), ref_ct_id), function(idx) {
  if (length(idx) > cfg$max_cells_per_type) sample(idx, cfg$max_cells_per_type) else idx
}))
keep_cells <- sort(keep_cells)

pheno <- data.frame(ct = ref_ct_id[keep_cells], donor = ref_donor[keep_cells],
                    row.names = colnames(ref_count)[keep_cells])
eset <- ExpressionSet(
  assayData = as.matrix(ref_count[marker_genes, keep_cells]),
  phenoData = AnnotatedDataFrame(pheno)
)
scref <- scRefer(input_data = eset, ct_var = "ct", sample_var = "donor")
scref <- scref[, ct_ids]                                       # fixed column order

# ---- 5. Spatial domains with SpaGCN (Python) ------------------------------------------
tmp <- file.path(tempdir(), "spagcn")
dir.create(tmp, showWarnings = FALSE)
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

dom <- read.csv(file.path(tmp, "domains.csv"))
# Renumber domains 0, 1, 2, ... without gaps (SPADE loops over 0:nlay)
dom$domain <- as.integer(factor(dom$domain)) - 1L

loc <- data.frame(location = colnames(spatial_count),
                  domain   = dom$domain[match(colnames(spatial_count), dom$spot)],
                  x = xy[, 1], y = xy[, 2],
                  row.names = colnames(spatial_count))
stopifnot(!anyNA(loc$domain))

nlay <- max(loc$domain)   # global variable required by SPADE functions
cat("Domains:", nlay + 1, "\n")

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

runtime_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

# Back to real cell-type names
prop <- prop_ids
colnames(prop) <- name_of[colnames(prop_ids)]
selected_named <- lapply(selected, function(s) unname(name_of[s]))

cat("SPADE finished in", round(runtime_sec, 1), "s\n")

# ---- 8. Save ------------------------------------------------------------------------------
dir.create(dirname(cfg$out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(
  method      = "SPADE",
  proportions = prop,                  # spots x cell types (rows sum to 1)
  domains     = setNames(loc$domain, loc$location),
  selected    = selected_named,        # cell types kept per domain (for TPR/FPR)
  runtime_sec = runtime_sec,
  info        = info,          # design, layout, reference, seed
  config      = cfg
), cfg$out_file)