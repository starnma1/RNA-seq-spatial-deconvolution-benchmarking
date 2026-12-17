#!/usr/bin/env bash
# Builds the sta426-r R env in two parts:
#   1. conda packages from sta426-r_environment.yml
#   2. packages conda doesn't have for Apple Silicon (EBImage, NMF, wrMisc, RcppML,
#      and the GitHub-only CARD, SPADE, presto, MuSiC), installed with R into the same env
# Needs: conda, git, and on macOS the Xcode command-line tools (xcode-select --install).
# Run from the repo root:  bash environments/setup_R_env.sh
set -e
ENV=sta426-r

echo "== 1/4 conda packages"
conda env create -f environments/sta426-r_environment.yml

echo "== 2/4 Bioconductor/CRAN packages conda doesn't have"
conda run -n $ENV Rscript -e 'options(repos = BiocManager::repositories()); BiocManager::install(c("EBImage","NMF","wrMisc","RcppML"), update = FALSE, ask = FALSE)'

echo "== 3/4 CARD (patched from C++11 to C++17; current RcppArmadillo needs >= C++14)"
TMP=$(mktemp -d) && git clone -q https://github.com/YMa-lab/CARD.git "$TMP/CARD"
sed -i.bak 's/CXX11/CXX17/g; s/C++11/C++17/g' "$TMP/CARD"/src/Makevars* "$TMP/CARD"/DESCRIPTION   # -i.bak works on macOS and Linux
rm -f "$TMP/CARD"/src/*.o "$TMP/CARD"/src/*.so   # repo ships prebuilt binaries; force a real compile
conda run -n $ENV R CMD INSTALL --preclean "$TMP/CARD"

echo "== 4/4 SPADE + presto + MuSiC (GitHub; CARD loads MuSiC internally)"
conda run -n $ENV Rscript -e 'options(repos = BiocManager::repositories()); remotes::install_github(c("anlingUA/SPADE","immunogenomics/presto","xuranw/MuSiC"), upgrade = "never")'

conda run -n $ENV Rscript -e 'for (p in c("SPADE","CARD","MuSiC","presto","EBImage","Seurat","SpatialExperiment")) library(p, character.only = TRUE); cat("\n*** ALL GOOD ***\n")'
