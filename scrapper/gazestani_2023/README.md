# Gazestani et al. 2023

Gazestani et al. 2023, *Cell* 186:4438 (doi:10.1016/j.cell.2023.08.005).
Single-nucleus RNA-seq of frontal cortex biopsies (Brodmann areas 8/9) from 52
living patients with normal pressure hydrocephalus (NPH): 25 without pathology,
19 with amyloid-β plaques (Aβ+) and 8 with plaques and tau (Aβ+Tau+), an early
and intermediate stage of Alzheimer's disease. Data: https://braincelldata.org/resource
(local copy: `data/organized_data/human/brain/snRNA/NPH/`, one
`SingleCellExperiment` per cell type in `.qs` format).

| Script | R | What it does |
|---|---|---|
| `00_gazestani_inspeccion.R` | conda `qsconv` (R 4.4) | Opens the microglia object and prints its matrices and metadata columns |
| `01_gazestani_extraer.R` | conda `qsconv` (R 4.4) | Reads each cell type, keeps up to 500 nuclei per donor and saves counts + metadata as `.rds` |
| `02_gazestani_ruido_modelo_mixto.R` | system R | Transcriptional noise and mixed model, Aβ+ and Aβ+Tau+ vs control |

## Why two R installations

The `.qs` files can only be read with the `qs` package, which is archived and
no longer compiles on R 4.6. Script 01 therefore runs with the R of the conda
environment `qsconv` (R 4.4.3), which has `qs` but not `SingleCellExperiment`:
the parts of each object are taken with `attr()` and saved as plain lists
(`counts`, `meta`) that any R can read. Script 02 runs with the system R, the
same as the Lau 2020 scripts.

## 1. Extraction

- Donor from `anno_batch` (`NPH_1020`); condition from `status` (`Ctrl`,
  `Abeta`, `AbetaTau`), or from `dataset2` (`Abeta_1008`) when `status` is
  missing. The script checks that every donor has a single condition.
- Up to 500 nuclei per donor and cell type, at random: the noise analysis never
  uses more than 500 nuclei per group, so this does not change the result and
  keeps memory low.
- Cell types that are already extracted are skipped, so the script can be
  relaunched after running out of memory.
- The "Endo" class includes fibroblasts as well as endothelial cells (vascular
  compartment).

**Status (02-12-2026).** Six of the seven cell types are extracted (Astro, Endo,
InN, MG, Oligo, OPC). ExN (2.3 GB compressed) does not fit in 31 GB of RAM:
`qs` must load the whole object before subsampling. Pending: a subsampled ExN
from the `alba_tfm` pipeline, or a larger swap.

## 2. Noise and mixed model

Same analysis as `scrapper/lau_2020/05_lau_ruido_modelo_mixto.R`, with three
groups. Two effects per cell type (Aβ+ − control and Aβ+Tau+ − control):

1. Log-normalisation (centred size factors) and 3,000 HVGs blocking by donor
2. `cor_dist` and `euc_dist` per nucleus; median per donor × cell type
3. Metric correlation among metrics and with depth
4. Mixed model `metric ~ celltype + celltype:condition + log10_umis (+ age, sex) + (1 | donor)`
5. Convergence and singularity
6. Permutation test between donors
7. Power per contrast
8. Influence of each donor (leave one out)
9. Equivalence (TOST, ±0.5 and ±1 SD)

Outputs in `results/05_ruido/Gazestani_NPH/`, numbered as in Lau 2020.

**Results (02-12-2026; six cell types without ExN, 52 donors, 309 donor × cell
type groups; model adjusted for depth only, age and sex are not in the metadata).**

| | Aβ+ vs control | Aβ+Tau+ vs control |
|---|---|---|
| Effect on `cor_dist` (SD) | −0.31 to +0.04 | −0.08 to +0.07 |
| p (FDR), both metrics | ≥ 0.22 (≥ 0.56) | ≥ 0.46 (≥ 0.97) |
| Minimum detectable effect (80 %) | ~0.88 SD | ~1.2 SD |
| Equivalence, ±1 SD (TOST) | all effects | all effects |

- No difference in transcriptional noise in any cell type, for either stage.
  Models converge and are not singular; the permutation test agrees
  (FWER ≥ 0.70); leaving out one donor never changes significance.
- `cor_dist` follows depth less than in Lau 2020 (rho = −0.72 vs −0.92).
- Together with Lau 2020: no increase in noise in early (living biopsies) or
  advanced (post mortem) AD; effects above ~1 SD are ruled out in both.

## Running it

```bash
/home/vant/miniconda3/envs/qsconv/bin/Rscript scrapper/gazestani_2023/01_gazestani_extraer.R \
  > scrapper/gazestani_2023/logs/log_01_gazestani_extraer.txt 2>&1
Rscript scrapper/gazestani_2023/02_gazestani_ruido_modelo_mixto.R \
  > scrapper/gazestani_2023/logs/log_02_gazestani_ruido.txt 2>&1
```
