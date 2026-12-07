# Spatial deconvolution benchmark: workflow log

## Goal
Simulate spatial RNA-seq data of a sagittal (vertical) section of healthy skin with known
cell type proportions, to benchmark deconvolution methods.
easily expandable to tumorigenic or to randomized (i.e. non-spatial) structure

## Data structure
- Each spot holds a vector of K proportions summing to 1.
- `P`: spots x cell types (1200 x 5); `coords`: x, y (depth), layer.
- `P_array`: the same values as depth x lateral x cell type (30 x 40 x 5).

## 2026-12-05: v0.1 baseline (`simulate_skin.R`)
**Decisions**
- Square grid in abstract grid units (no physical distances).
- 3 layers (epidermis, dermis, subcutis) with sinusoidal boundaries.
- 5 cell types: keratinocyte, fibroblast, endothelial, immune, adipocyte.
- Spot proportions ~ Dirichlet(30 x layer mean), independent between spots; seed 42.

**Layer means** (hand-chosen assumptions, not fitted to data)

| Layer | Kerat. | Fibro. | Endo. | Immune | Adipo. |
|---|---|---|---|---|---|
| Epidermis | 0.92 | 0 | 0 | 0.08 | 0 |
| Dermis | 0.03 | 0.65 | 0.17 | 0.13 | 0.02 |
| Subcutis | 0 | 0.10 | 0.08 | 0.04 | 0.78 |

**Checks:** all proportions non-negative and summing to 1; observed layer means are close to
the table above. Spots: 142 epidermis, 719 dermis, 339 subcutis.

**Visual assessment** (`output/`)
- Layer order and wavy junction are recognisable.
- Less realistic: junction and lower boundary are very regular; layer transitions are hard
  (no mixed spots); noise is spatially uncorrelated; no vessels, immune clusters or appendages.
- Dermal keratinocytes and adipocytes (means 0.03, 0.02) stand in for appendages and stray fat.

## Ideas for refinement (not yet implemented)
1. Mixed spots at boundaries (e.g. evaluate layers on a finer grid, then aggregate).
2. Irregular boundaries instead of pure sine waves.
3. Spatially correlated noise.
4. Local structures: vessels, immune niches, hair follicles, sweat glands.
5. Papillary vs. reticular dermis; more cell types (melanocytes, Langerhans cells).
6. Simulate counts from an annotated skin scRNA-seq reference.

## Open questions
- Which scRNA-seq reference and which deconvolution methods?
- Ground truth as cell proportions or RNA proportions?

## Reproduce
`Rscript simulate_skin.R` (R with ggplot2; developed on R 4.3.3).
