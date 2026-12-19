#!/usr/bin/env bash
# Builds the single project env `sta426` (macOS or Linux/WSL).
# Needs: conda, and on macOS the Xcode command-line tools (xcode-select --install).
# Run from the repo root:  bash environments/setup_env.sh
set -e
conda env create -f environments/sta426_environment.yml
conda run -n sta426 Rscript environments/install_deps.R
conda run -n sta426 python -c "import SpaGCN; print('*** SpaGCN OK ***')"
