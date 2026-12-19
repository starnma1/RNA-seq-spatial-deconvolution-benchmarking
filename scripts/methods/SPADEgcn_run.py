#!/usr/bin/env python
# =============================================================================
# run_spagcn.py
# Spatial domain detection with SpaGCN (no histology image), used by run_spade.R.
#
# Inputs (written by run_spade.R):
#   --counts   counts.mtx   (genes x spots, MatrixMarket)
#   --genes    genes.txt    (one gene per line)
#   --spots    spots.txt    (one spot ID per line)
#   --coords   coords.csv   (columns: spot, x, y)
#   --n_domains number of domains to aim for
# Output:
#   --out      domains.csv  (columns: spot, domain), domains numbered from 0
# =============================================================================

import argparse
import random
import numpy as np
import pandas as pd
import scipy.io
import scanpy as sc
import anndata as ad
import torch
import SpaGCN as spg

# Configurations just like all the other R scripts
parser = argparse.ArgumentParser()
parser.add_argument("--counts", required=True)
parser.add_argument("--genes", required=True)
parser.add_argument("--spots", required=True)
parser.add_argument("--coords", required=True)
parser.add_argument("--n_domains", type=int, required=True)
parser.add_argument("--seed", type=int, default=100)
parser.add_argument("--out", required=True)
args = parser.parse_args()

# ---- 1. Load data as AnnData (spots x genes) ----------------------------------

# Load the spe object (in python its Annadata and needs to be transposed for spe format)
X = scipy.io.mmread(args.counts).T.tocsr()

# Read in individual data parts as dataframes
genes = pd.read_csv(args.genes, header=None)[0].astype(str).values
spots = pd.read_csv(args.spots, header=None)[0].astype(str).values
coords = pd.read_csv(args.coords, index_col="spot").loc[spots]

# Add these into the AnnaData object
adata = ad.AnnData(X=X.astype(np.float32),
                   obs=pd.DataFrame(index=spots),
                   var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
adata.obs["x"] = coords["x"].values
adata.obs["y"] = coords["y"].values

# ---- 2. Preprocess (as in the SpaGCN tutorial) --------------------------------

# Firstly keep only genes expressed in at least 3 spots (aka rowSums pipeline)
spg.prefilter_genes(adata, min_cells=3)

# Drop MT genes and others
spg.prefilter_specialgenes(adata)

# Normalize the data to make spots comparable
sc.pp.normalize_total(adata, target_sum=1e4)

# In log format
sc.pp.log1p(adata)

# ---- 3. Adjacency from coordinates only (no histology) -------------------------
x = adata.obs["x"].values.astype(float)
y = adata.obs["y"].values.astype(float)

# Calculate spot x spot matrix of distances without a histology reference sample (as synthetic data)
adj = spg.calculate_adj_matrix(x=x, y=y, histology=False)

# l controls how much neighbours contribute (p = 0.5 as recommended by authors)
l = spg.search_l(0.5, adj, start=0.01, end=1000, tol=0.01, max_run=100)

# ---- 4. Find resolution giving n_domains, then train --------------------------
seed = args.seed

# Obtain the clustering resolution as specified by n domains (aka how many spatial domains, find resolution)
res = spg.search_res(adata, adj, l, args.n_domains, start=0.7, step=0.1,
                     tol=5e-3, lr=0.05, max_epochs=20,
                     r_seed=seed, t_seed=seed, n_seed=seed)

clf = spg.SpaGCN()
clf.set_l(l)
random.seed(seed)
torch.manual_seed(seed)
np.random.seed(seed)

# Train the Graphical Neural Network
clf.train(adata, adj, init_spa=True, init="louvain", res=res,
          tol=5e-3, lr=0.05, max_epochs=200)
y_pred, prob = clf.predict()

# ---- 5. Save --------------------------------------------------------------------
pd.DataFrame({"spot": adata.obs_names, "domain": y_pred}).to_csv(args.out, index=False)
print(f"SpaGCN found {len(set(y_pred))} domains -> {args.out}")
