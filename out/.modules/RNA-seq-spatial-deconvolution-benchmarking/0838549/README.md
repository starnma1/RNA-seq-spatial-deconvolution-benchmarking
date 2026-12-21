# STA426 Spatial Transcriptomics Deconvolution Benchmark

Benchmarking spatial deconvolution methods (**CARD** and **SPADE**) on simulated tumour tissue with known ground truth. Three simulated conditions isolate two questions: how methods cope with **more cell types** (`baseline` vs `complex`), and how much they rely on **spatial structure** (`baseline` vs `shuffled`).

The pipeline is written as stand-alone scripts that follow the [Omnibenchmark](https://omnibenchmark.org) module contract, so it can be run by hand now and plugged into `benchmark.yaml` later.

---

## Project structure

```text
├── README.md
├── AI-decleration.md
├── STA426_project.Rproj
├── benchmark.yaml                      # Omnibenchmark plan (stages, modules, parameters)
├── environments/
│   ├── sta426_environment.yml          # single conda env: R (CARD, SPADE, ...) + Python (SpaGCN)
│   ├── install_deps.R                  # GitHub-only R packages (CARD, SPADE, MuSiC, presto, ...)
│   └── setup_env.sh                    # builds the env and checks SpaGCN
├── data/                               # not tracked by git (see .gitignore)
│   ├── GT/                             # <condition>_GT.rds   ground truth
│   ├── SPE/                            # <condition>_SPE.rds  method inputs
│   └── ref_transcriptomic_profiles/
│       └── Tumor/tumour_counts.rds     # single-cell reference
├── output/                             # not tracked by git
└── scripts/
    ├── data-generation/
    │   ├── baseline.R                  # baseline tumour (+ --shuffle for the shuffled condition)
    │   └── complex.R                   # complex tumour
    ├── methods/
    │   ├── CARD_run.R
    │   ├── SPADE_run.R
    │   └── SPADEgcn_run.py             # SpaGCN spatial domains, called by SPADE_run.R
    ├── metrics/
    │   └── metrics.R
    └── visualizations.R
```

---

## Setup

```bash
bash environments/setup_env.sh      # from the repo root; needs conda (+ Xcode CLT on macOS)
conda activate sta426
```

One environment covers everything: R for data generation, CARD, SPADE and metrics, and Python for SpaGCN, which SPADE calls.

---

## Reference data

**`data/ref_transcriptomic_profiles/Tumor/tumour_counts.rds`**: `SingleCellExperiment`, 29,733 genes × 100,064 cells. Cell types are read from `celltype_major`, and patients from `patient`, which is used to split cells between spots and reference.

**Source:** Wu et al. (2021), *A single-cell and spatially resolved atlas of human breast cancers*, Nature Genetics 53, 1334–1347. Data on GEO: [GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078).

The `.rds` was built from that download (`count_matrix_sparse.mtx`, `count_matrix_genes.tsv`, `count_matrix_barcodes.tsv` plus the cell metadata with `celltype_major` and `patient`). Only the `.rds` is kept here, so to rebuild it, download those files again from GEO.

---

## Stage 1: Data generation (`scripts/data-generation/`)

Every condition uses the same 50 × 60 grid (3,000 spots) with 5–15 cells per spot. Whole **patients** are split into a spot-building pool and a held-out reference, with at least 50 cells per cell type on each side, so methods never see the exact cells their spots were built from. Spot counts are the summed raw counts of the sampled cells.

| Condition | Script | Cell types | Spatial layout |
|---|---|---|---|
| `baseline` | `baseline.R` | 6: Cancer Epithelial, Normal Epithelial, CAFs, T-cells, Myeloid, Endothelial | 4 zones (`normal_epi`, `stroma_bg`, `peritumoral`, `tumor_core`) around one multi-lobed tumour |
| `complex` | `complex.R` | 9: the 6 above + PVL, B-cells, Plasmablasts | same geometry and zones as baseline |
| `shuffled` | `baseline.R --shuffle TRUE` | same as baseline | baseline with spot positions randomly permuted |

`shuffled` is built from the **same seed** as `baseline`, and the permutation is the very last step. So the two conditions are identical except for where each spot sits: expression and ground truth stay attached to their spot. Any performance difference between them comes from the loss of spatial structure.

**Arguments** (all optional):

| Flag | Default | |
|---|---|---|
| `--name` | `baseline` / `shuffled` / `complex` | condition name, used in file names |
| `--seed` | `1` | simulation seed |
| `--shuffle` | `FALSE` | `baseline.R` only |
| `--ref_file` | `data/ref_transcriptomic_profiles/Tumor/tumour_counts.rds` | reference SCE |
| `--output_dir` | none → `data/GT/` + `data/SPE/` | write both files into one folder (Omnibenchmark) |

**Outputs**, one pair per condition, kept separate so methods can never read the truth:

- **`<condition>_SPE.rds`** (method input): `spe` (`SpatialExperiment` with spot `counts` and `spatialCoords`), `reference` (SCE of the held-out patients), `cell_types`, `cfg`, `condition`.
- **`<condition>_GT.rds`** (metrics only): `P` (spots × cell types, realized proportions), `coords`, `P_design` (intended proportions before sampling), `zone_w`, `zone_means`, `n_cells`, `sample_split`, `permutation` (`NULL` unless shuffled), `cell_types`, `cfg`, `condition`.

---

## Stage 2: Methods (`scripts/methods/`)

Each run deconvolves **one condition with one seed**. It reads only the SPE bundle (`--data.spe`) and writes a small `<name>.proportions.rds` with the spots × cell-types proportion matrix and some bookkeeping. Full method objects are not saved, to keep outputs small.

- **`CARD_run.R`**: `CARD::createCARDObject()` + `CARD::CARD_deconvolution()` on the spot counts, coordinates and reference. Spots that CARD drops for low counts are padded with `NA`. CARD needs `MuSiC` (installed from GitHub by `install_deps.R`).
- **`SPADE_run.R` + `SPADEgcn_run.py`**: shared genes, top-50 Seurat markers per cell type (max 500 cells per type), reference profiles via `SPADE::scRefer()` (cell types renamed to `CT01`, `CT02`, … internally, because `scRefer` matches names with `grep`), spatial domains from SpaGCN (Python, via `system2()`), per-domain cell-type selection via `CTperDom()` + `ctcut1()` (with fallbacks when fewer than 2 types remain), and proportions via `spadeDecon()`. The seed controls the reference downsampling and SpaGCN (`SPADEgcn_run.py` seeds `random`, `numpy` and `torch`).

**Method arguments:** `--data.spe`, `--output_dir`, `--name`, `--seed`, plus `--n_domains` and `--python` for SPADE.

---

## Stage 3: Metrics (`scripts/metrics/metrics.R`)

Compares one prediction (`--methods.proportions`, its `$proportions`) against its ground truth (`--data.gt`, its `$P`), aligned by spot ID and cell type. Metrics: global RMSE and MAE, MAE per cell type, Jensen–Shannon divergence per spot, and the method's runtime.

---

## Running it by hand

```bash
# 1. data
Rscript scripts/data-generation/baseline.R
Rscript scripts/data-generation/baseline.R --shuffle TRUE
Rscript scripts/data-generation/complex.R

# 2. one method run (repeat for each condition x seed x method)
Rscript scripts/methods/SPADE_run.R --data.spe data/SPE/baseline_SPE.rds \
        --name baseline --seed 1 --output_dir output/SPADE/seed1

# 3. metrics for that run
Rscript scripts/metrics/metrics.R --data.gt data/GT/baseline_GT.rds \
        --methods.proportions output/SPADE/seed1/baseline.proportions.rds \
        --name baseline --output_dir output/metrics/SPADE/seed1
```

The full design is 3 conditions × 2 methods × 10 seeds = 60 method runs, each followed by one metrics run. Variability across seeds gives the ± around each metric.

---

## Omnibenchmark (`benchmark.yaml`)

| Stage | Modules | Input → output |
|---|---|---|
| `data_generation` | `baseline`, `shuffled` (same repo as baseline, `shuffle: TRUE`), `complex` | none → `{dataset}_GT.rds`, `{dataset}_SPE.rds` |
| `methods` | `card`, `spade` (seeds 1–10) | `data.spe` → `{dataset}.proportions.rds` |
| `metrics` | `decon-metrics` | `data.gt` + `methods.proportions` → `{dataset}.metrics.tsv` |

`{dataset}` is the data-generation module ID. Omnibenchmark passes it as `--name`, and it passes each input as `--<input id> <path>`. Repo URLs and commit hashes in the plan are still placeholders. A metric collector (mean ± sd per method × condition) is still to be added.

```bash
ob validate plan benchmark.yaml
ob run benchmark -b benchmark.yaml --dry     # check, then run without --dry
```

---

## Status

- [x] Data generation: `baseline`, `complex`, `shuffled` (via `--shuffle`)
- [x] Single conda environment
- [x] `benchmark.yaml` draft
- [ ] `SPADE_run.R`: switch to the `--output_dir` / `--name` / `--seed` interface
- [ ] `CARD_run.R`: same interface as SPADE (seed, `--output_dir`, `--name`)
- [ ] `metrics.R`: take `--data.gt` and `--methods.proportions` instead of hard-coded paths, and write `<name>.metrics.tsv` (the plan's output)
- [ ] Metric collector and summary figures
- [ ] Module repos + commit hashes in `benchmark.yaml`
