```markdown
# STA426 Spatial Transcriptomics Deconvolution Benchmark

This repository sets up a spatial transcriptomics benchmarking workflow across three simulated tissue conditions of increasing biological and spatial complexity (**`skin`**, **`simple_tumor`**, and **`complex_tumor`**), comparing spatial deconvolution methods (**`CARD`** and **`SPADE`**) against known ground truth.

---

## Project Structure

```text
├── AI-decleration.md
├── STA426_project.Rproj
├── admin
│   └── plan.md
├── data
│   ├── GT
│   │   ├── complex_tumor_GT.rds
│   │   ├── simple_tumor_GT.rds
│   │   └── skin_GT.rds
│   ├── SPE
│   │   ├── complex_tumor_SPE.rds
│   │   ├── simple_tumor_SPE.rds
│   │   └── skin_SPE.rds
│   └── ref_transcriptomic_profiles
│       ├── Skin
│       │   ├── data-inspect-skin.R
│       │   ├── skin-data-source.md
│       │   └── skin_face_counts.rds
│       └── Tumor
│           ├── tumor-data-source.md
│           └── tumour_counts.rds
├── output
│   └── CARD
│       └── CARD_prediction-complex_tumor.rds
└── scripts
    ├── CARD_run
    │   └── CARD_run.R
    ├── GT_SPE
    │   ├── complex_tumor.R
    │   ├── simple_tumor.R
    │   └── skin.R
    └── SPADE_run
        ├── SPADE_run.R
        └── SPADEgcn_run.py

```

---

## Stage 1: Reference Transcriptomic Data (`data/ref_transcriptomic_profiles/`)

* **Healthy Skin (`Skin/skin_face_counts.rds`):** `SingleCellExperiment` (`32,983` genes x `73,623` cells). Cell-type labels are read from `celltypes` and split samples from `sample`.
* **Tumor (`Tumor/tumour_counts.rds`):** `SingleCellExperiment` (`29,733` genes x `100,064` cells). Shared by both tumor simulations using `patient` for sample-level splitting, with `celltype_major` for `simple_tumor` and `celltype_minor` for `complex_tumor`.

---

## Stage 2: Ground Truth & Input Generation (`scripts/GT_SPE/`)

Three scripts share a common `50 x 60` (`3,000`-spot) spatial grid, draw `5:15` cells per spot, split whole samples/patients into a spot-building pool versus a held-out reference set (requiring at least `50` cells per cell type on both sides), aggregate raw counts via a sparse cell-to-spot matrix product, and write two `.rds` bundles per condition:

* **`scripts/GT_SPE/skin.R` (`condition = "skin"`):**
* **5 cell types:** `Suprabasal keratinocytes`, `Basal keratinocytes`, `Fibroblasts`, `T cells`, `VEC`.
* **4 zones:** `suprabasal`, `basal`, `papillary`, and `reticular` across a wavy dermal-epidermal junction.


* **`scripts/GT_SPE/simple_tumor.R` (`condition = "simple_tumor"`):**
* **6 major cell types** (`celltype_major`): `Cancer Epithelial`, `Normal Epithelial`, `CAFs`, `T-cells`, `Myeloid`, `Endothelial`.
* **4 zones:** `normal_epi`, `stroma_bg`, `peritumoral`, and `tumor_core` with a single multi-lobed tumor mass.


* **`scripts/GT_SPE/complex_tumor.R` (`condition = "complex_tumor"`):**
* **9 minor cell types** (`celltype_minor`): `Cancer LumA SC`, `Cancer Basal SC`, `Cancer Cycling`, `Mature Luminal`, `CAFs myCAF-like`, `CAFs MSC iCAF-like`, `T cells CD8+`, `Macrophage`, `Endothelial CXCL12`.
* **5 zones:** `luminal_epi`, `stroma_quiet`, `invasive_front`, `luma_nest`, and `basal_cycling_nest` across four lobed tumor foci.



### Bundle Contents

* **`data/GT/<condition>_GT.rds`:**
* **Core evaluation items:** `coords` (`3000 x 2` spot coordinates) and `P` (`spots x cell types` realized proportions from the sampled cells).
* **Design & provenance metadata:** `P_design` (analytical proportions before discrete cell sampling), `zone_w`, `zone_means`, `n_cells`, `sample_split`, `cell_types`, `cfg`, and `condition`.


* **`data/SPE/<condition>_SPE.rds`:**
* **Method inputs:** `spe` (`SpatialExperiment` with aggregated spot `counts` and `spatialCoords`) and `reference` (`SingleCellExperiment` subset from held-out samples/patients).
* **Metadata:** `condition`, `cell_types`, and `cfg`.



---

## Stage 3: Spatial Deconvolution (`scripts/CARD_run/` & `scripts/SPADE_run/`)

Both runners read `data/SPE/<condition>_SPE.rds`, pass only `spe` and `reference` (no ground truth), accept CLI flags such as `--data.spe` and `--output` (`id=path`), record `runtime_sec`, and save a result list `.rds` file:

* **`scripts/CARD_run/CARD_run.R`:** Runs `CARD::createCARDObject()` and `CARD::CARD_deconvolution()` using `counts(spe$spe)`, `spatialCoords(spe$spe)`, and `spe$reference`. Low-count spots dropped by `CARD` are padded with `NA` so output dimensions stay uniform. Saves `list(method, proportions, runtime_sec, info, config)`. *(Note: `MuSiC` is required by `CARD` and installed from GitHub via `remotes::install_github("xuranw/MuSiC")`.)*
* **`scripts/SPADE_run/SPADE_run.R` + `SPADEgcn_run.py`:** Filters to shared genes, derives top marker genes per cell type via `Seurat` (`max_cells_per_type = 500`, `n_markers = 50`), builds reference profiles via `SPADE::scRefer()` using safe internal IDs (`CT01`, `CT02`, ...) mapped back to cell-type names, runs Python `SpaGCN` (`scripts/SPADE_run/SPADEgcn_run.py`) via `system2()` to assign spatial domains, selects cell types per domain via `SPADE::CTperDom()` + `ctcut1()` (with fallbacks if fewer than 2 types remain), and estimates proportions via `SPADE::spadeDecon()`. Saves `list(method, proportions, domains, selected, runtime_sec, info, config)`.

---

## Stage 4: Evaluation & Next Steps

* Ground-truth comparison aligns estimated `proportions` against `P` from `data/GT/<condition>_GT.rds` (using metrics such as RMSE/MAE, Pearson/Spearman correlation, Jensen-Shannon divergence, domain/cell-type selection rates, and runtime).
* **Current status:** `skin`, `simple_tumor`, and `complex_tumor` GT/SPE bundles are generated, and `CARD` has produced `output/CARD/CARD_prediction-complex_tumor.rds`; `SPADE` execution and formal metric evaluation scripts are next to add.

```