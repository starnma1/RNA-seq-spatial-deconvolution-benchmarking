# WORKFLOW: spatial deconvolution benchmark

Running log of design decisions, refinements and open ideas. Newest entries at the bottom of each section.

## 1. Project goal
Benchmark spatial deconvolution methods on simulated spatial transcriptomics data (Visium-like, simplified) from a sagittal skin section. The ground truth (GT) is a cell type proportion vector per spot.

## 2. Data structure
- Grid: rectangular, **50 rows (depth) x 60 columns (lateral) = 3000 spots** (close to Visium scale; baseline was 30x40).
- GT per spot: vector of K proportions summing to 1 -> 3D array `[depth, lateral, K]`. Also stored as a spots x K matrix.
- Layers (epidermis / dermis / subcutis) are used **only internally** to build the design; not stored in the output, not plotted, not reported.
- Format: `.rds` (R list: `P_expected`, `P_array`, `coords`, `cell_types`, `role_labels`, `config`).

## 3. Experimental design
| # | Question | Factor levels | GT objects | Datasets |
|---|----------|---------------|-----------|----------|
| 1 | Tissue complexity | skin, tumor, complex tumor | 3 | 3 x 5 replicates |
| 2 | Spatial information | structured, 50% shuffled, 100% shuffled | same 3 | 9 x 5 replicates |
| 3 | Reference completeness | full / rare type missing / abundant type missing | same 3 structured | 3 x 2 conditions (+ full baseline from #1) |

Principles:
- GT objects are the deterministic design. Replicates are drawn afterwards (Dirichlet noise), via a separate function.
- Shuffling = pick a fraction of spots at random and permute their proportion vectors among themselves (global composition unchanged). Applied per replicate with its own seed. **Open:** shuffle-then-replicate vs. replicate-then-shuffle (current proposal: shuffle the GT, then draw noise).
- Experiment 3 changes only the reference. **Open:** evaluate on the remaining types only, or renormalise the GT.
- Rare/abundant is defined from the GT by mean proportion per type (printed by the script).

## 4. Log

### Step 1
- `00_explore_reference.R`: generic exploration of the collaborator's `sce` (dimensions, assays, label column candidates, count sanity checks, cells per type, metadata crosstabs). Default path now points to the **skin** reference; needs `label_col` set after the first run.
- `01_simulate_gt_skin.R`: **skin GT (baseline, lowest complexity)**, one deterministic design, no noise or replicates.
  - Cell types (from the 18 reference types): Suprabasal keratinocytes, Basal keratinocytes, Fibroblasts, T cells, VEC. Not used: melanocytes (rare), adipocytes (absent), and all other types.
  - Structure: wavy dermo-epidermal junction; four zones (suprabasal, basal, papillary dermis, reticular dermis) blended with smooth weights (`cfg$smooth`) instead of hard boundaries. Layers are used only internally.
  - Output: `GT_skin.rds` (matrix `P`, array `P_array`, coords), design heatmaps, dominant-type map. Checks: all proportions >= 0, every spot sums to 1.
  - Mean proportions: Fibroblasts 0.67, VEC 0.11, T cells 0.11, Suprabasal 0.07, Basal 0.04.
- `02_simulate_gt_tumor.R`: first draft of the **tumor** GT (6 types, tumor blob + immune rim). **Parked**, not the current step. It was written by mistake ahead of the skin baseline (misreading "focus on tumor" as applying to the simulation; it referred to the reference dataset). Kept for later.

### Notes
- Cell type names in the skin script are placeholders until the reference labels are known.
- T cells and VEC are never dominant, so they are absent from the dominant-type map (expected). Dermis occupies ~85% of the section; `epi_depth` can be raised if a thicker epidermis is wanted.
- Reference sizes of the chosen types: Fibroblasts 11950, T cells 28299, VEC 1734, Suprabasal 383, Basal 200 cells. The two keratinocyte types are small; relevant once the reference is used.

## 5. Next steps / ideas
1. Run `00_explore_reference.R` on the skin `sce`, set the real labels in `cell_types`, (the five chosen types are listed above).
2. Review the skin heatmaps and adjust the geometry.
3. Then: tumor GT (revise the parked draft) and complex tumor GT (~8 types, subclones, immune hotspots).
4. Add shuffle function (0 / 50 / 100%) and replicate generation for all conditions.
5. Add reference-dropout conditions and the evaluation rule (see open points above).
6. Later: hex-offset geometry, spot-level cell counts (sampling cells from the reference) instead of pure proportions.
