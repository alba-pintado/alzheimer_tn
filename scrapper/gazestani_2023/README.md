# Gazestani et al. 2023

Gazestani et al. 2023, *Cell* 186:4438 ([doi:10.1016/j.cell.2023.08.005](https://doi.org/10.1016/j.cell.2023.08.005)).
Single-nucleus RNA-seq of frontal cortex biopsies (Brodmann areas 8/9) from 52
living patients with normal pressure hydrocephalus (NPH): 25 without pathology,
19 with amyloid-β plaques (Aβ+) and 8 with plaques and tau (Aβ+Tau+), an early
and intermediate stage of Alzheimer's disease. Data: https://braincelldata.org/resource
(local copy: `data/organized_data/human/brain/snRNA/NPH/`, one
`SingleCellExperiment` per cell type in `.qs` format).

## Scripts

| Script | Runs with | What it does |
|---|---|---|
| `00_gazestani_inspeccion.R` | conda `qsconv` (R 4.4) | Opens the microglia object and prints its matrices and metadata columns |
| `01_gazestani_extraer.R` | conda `qsconv` (R 4.4) | Reads each cell type, keeps up to 500 nuclei per donor and saves counts + metadata as `.rds` |
| `02_gazestani_ruido_modelo_mixto.R` | system R | Distance-based noise (`cor_dist`, `euc_dist`) and mixed model, Aβ+ and Aβ+Tau+ vs control, with robustness checks |
| `03_gazestani_ruido_submuestreo.R` | system R | The same noise with sequencing depth matched by binomial downsampling |
| `04_gazestani_ruido_scallop.R` | system R | Scallop noise per nucleus (tables of the reference pipeline `alba_tfm`): ordered beta model by subpopulation, the same model with depth as a covariate, and a donor-level model |
| `05_gazestani_scallop_descriptivo.R` | system R | Donor-level description of the Scallop noise: share of noisy nuclei, variability of the noise and composition by subpopulation; UMAP figures |
| `06a_gazestani_exportar_cuentas.R` | conda `qsconv` (R 4.4) | Exports the counts of the nuclei with Scallop noise (up to 120,000 per cell type) for the UMAP |
| `06b_gazestani_umap.py` | Python (scanpy, harmonypy) | UMAP per cell type and for all types, with the same steps as the Scallop graph |
| `08a_gazestani_scallop_propio.py` | Python (scanpy, harmonypy, igraph) | Recomputes the Scallop noise per nucleus with my own implementation (up to 30,000 nuclei per cell type) |
| `08b_gazestani_comparar_scallop.R` | system R | Compares my Scallop noise and model with the reference ones (per nucleus and per subpopulation) |
| `09_gazestani_permutacion_scallop.R` | system R | Permutation test on the mean noise per donor and subpopulation (fast, but too conservative) |
| `09b_permutacion_modelo.sh` | bash + system R | Permutation test with the same per-nucleus model: 200 shuffles of the condition between donors (runs 04 with `PERMUTAR`) |
| `09c_resumen_permutacion.R` | system R | Number of contrasts with FDR < 0.1 under permutation vs observed |
| `09d_permutacion_por_contraste.R` | system R | Permutation p-value of each contrast, and family-wise p-value from the maximum \|z\| |

Every R analysis script ends with a `# ==== FIGURAS ====` section that draws its
figures from the tables it has written, in the common style of
`scrapper/figuras/tema_tfm.R`. To redraw them without repeating the analysis:

```bash
Rscript scrapper/figuras/solo_figuras.R scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R
python3 scrapper/gazestani_2023/08a_gazestani_scallop_propio.py > $L/log_08a.txt 2>&1
RUIDO_PROPIO=1 Rscript scrapper/gazestani_2023/04_gazestani_ruido_scallop.R > $L/log_04_propio.txt 2>&1
Rscript scrapper/gazestani_2023/08b_gazestani_comparar_scallop.R  > $L/log_08b.txt 2>&1
Rscript scrapper/gazestani_2023/09_gazestani_permutacion_scallop.R > $L/log_09.txt 2>&1
bash scrapper/gazestani_2023/09b_permutacion_modelo.sh 200        > $L/log_09b.txt 2>&1   # ~2 h
Rscript scrapper/gazestani_2023/09c_resumen_permutacion.R         > $L/log_09c.txt 2>&1
Rscript scrapper/gazestani_2023/09d_permutacion_por_contraste.R   > $L/log_09d.txt 2>&1
```

## Why two R installations

The `.qs` files can only be read with the `qs` package, which is archived and
no longer compiles on R 4.6. Scripts 00, 01 and 06a therefore run with the R of
the conda environment `qsconv` (R 4.4.3), which has `qs` but not
`SingleCellExperiment`: the parts of each object are taken with `attr()` and
saved as plain files that any R or Python can read. The other R scripts run
with the system R, the same as the Lau 2020 scripts.

The excitatory neurons (`ExN`, 2.3 GB compressed) cannot be read on a 31 GB
laptop, because `qs` loads the whole object before any subsetting. They are
missing from scripts 02, 03, the UMAP and the validation (08–09); the Scallop
tables of the reference pipeline (04, 05) do include them.

## 1. Extraction (01)

- Donor from `anno_batch` (`NPH_1020`); condition from `status` (`Ctrl`,
  `Abeta`, `AbetaTau`), or from `dataset2` (`Abeta_1008`) when `status` is
  missing. The script checks that every donor has a single condition.
- Up to 500 nuclei per donor and cell type, at random: the noise analysis never
  uses more than 500 nuclei per group.
- Cell types already extracted are skipped, so the script can be relaunched
  after running out of memory.
- The "Endo" class includes fibroblasts as well as endothelial cells.

## 2. Distance-based noise (02, 03)

Same analysis as `scrapper/lau_2020/05` and `06`, with three groups and two
effects per cell type (Aβ+ − control and Aβ+Tau+ − control):

1. Log-normalisation (centred size factors) and 3,000 HVGs blocking by donor
2. `cor_dist` and `euc_dist` per nucleus; median per donor × cell type
3. Mixed model `metric ~ celltype + celltype:condition + log10_umis (+ age, sex) + (1 | donor)`
4. Convergence, permutation test between donors, power, leave-one-donor-out
   influence and equivalence (TOST, ±0.5 and ±1 SD)
5. (03) Depth matched by binomial downsampling of the counts

## 3. Scallop noise (04, 05)

The reference pipeline computes the Scallop noise of every nucleus on raw counts
(Ibañez-Solé et al. 2022): for each cell type, a 15-neighbour graph on PCA
corrected for donor with Harmony is re-clustered 30 times with 80 % of the
nuclei at ten resolutions, and the noise is 1 − the frequency of the nucleus's
most common cluster (0 = always the same cluster).

- **04.** Reproduces the reference model, an ordered beta mixed model (glmmTMB):
  `noise ~ condition × subpopulation + sex + age + (1 | donor) + (1 | donor:subpopulation)`,
  dispersion `~ condition`, Benjamini-Hochberg within each contrast. Then the
  same model with the depth of each nucleus (log10 UMIs) as a covariate, and a
  linear model on the mean noise per donor and cell type.
- **05.** Everything summarised per donor (the unit of replication), with sex
  and age as covariates and Benjamini-Hochberg within cell type and contrast:
  (i) share of *noisy* nuclei, above the 90th percentile of the control nuclei
  of their cell type (quasibinomial model); (ii) variability of the noise, log
  SD between the nuclei of each donor (linear model); (iii) composition, share
  of each subpopulation within its cell type and of neurons among all nuclei
  (quasibinomial). Models that do not converge are not reported.

## 4. UMAP (06a, 06b)

The `.qs` objects have no stored UMAP. 06a exports the counts of the nuclei
with Scallop noise; 06b computes the UMAP with the same steps as the Scallop
graph of the reference pipeline (genes with ≥ 10 UMIs in ≥ 5 nuclei, without
mitochondrial, ribosomal or haemoglobin genes; normalisation to 10,000 and
log1p; 5,000 HVGs by donor; 50 PCs; Harmony by donor; 15 neighbours): one per
cell type (up to 120,000 nuclei) and one for all types (up to 20,000 nuclei per
type). Script 05 draws them with the mean Scallop noise per hexagon.

## 5. Validation of the subpopulation model (08–09)

- **08a / 08b. Own Scallop.** The noise of every nucleus is recomputed with the
  implementation of `scrapper/lau_2020/07b` (reference Leiden clustering; 30
  re-clusterings of 80 % of the nuclei at ten resolutions; Hungarian matching of
  clusters; noise = 1 − frequency of keeping the reference cluster), on the same
  graph as 06b, with up to 30,000 nuclei per cell type. Script 04 is then run
  with `RUIDO_PROPIO=1`, and 08b compares both noises and both sets of effects.
- **09. Permutation on donor means.** Mean noise per donor and subpopulation,
  linear model per subpopulation, conditions shuffled 1,000 times between donors.
  Averaging removes the within-donor distribution, so this version is too
  conservative to be a useful test.
- **09b–09d. Permutation with the per-nucleus model.** The conditions are shuffled
  between donors (each donor keeps its sex, age and nuclei), the ordered beta model
  of 04 is refitted 200 times on the own noise, and the observed number of
  contrasts with FDR < 0.1, the \|z\| of each contrast and the maximum \|z\| per
  permutation (Westfall and Young 1993) are compared with the null distribution.
  p = (1 + b) / (1 + m) (Phipson and Smyth 2010).

## Running it

```bash
QS=/home/vant/miniconda3/envs/qsconv/bin/Rscript
L=scrapper/gazestani_2023/logs
$QS scrapper/gazestani_2023/01_gazestani_extraer.R            > $L/log_01_gazestani_extraer.txt 2>&1
Rscript scrapper/gazestani_2023/02_gazestani_ruido_modelo_mixto.R > $L/log_02_gazestani_ruido.txt 2>&1
Rscript scrapper/gazestani_2023/03_gazestani_ruido_submuestreo.R  > $L/log_03_submuestreo.txt 2>&1
Rscript scrapper/gazestani_2023/04_gazestani_ruido_scallop.R      > $L/log_04_scallop.txt 2>&1
Rscript scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R > $L/log_05_descriptivo.txt 2>&1
$QS scrapper/gazestani_2023/06a_gazestani_exportar_cuentas.R  > $L/log_06a_exportar.txt 2>&1
python3 scrapper/gazestani_2023/06b_gazestani_umap.py         > $L/log_06b_umap.txt 2>&1
Rscript scrapper/figuras/solo_figuras.R scrapper/gazestani_2023/05_gazestani_scallop_descriptivo.R
python3 scrapper/gazestani_2023/08a_gazestani_scallop_propio.py > $L/log_08a.txt 2>&1
RUIDO_PROPIO=1 Rscript scrapper/gazestani_2023/04_gazestani_ruido_scallop.R > $L/log_04_propio.txt 2>&1
Rscript scrapper/gazestani_2023/08b_gazestani_comparar_scallop.R  > $L/log_08b.txt 2>&1
Rscript scrapper/gazestani_2023/09_gazestani_permutacion_scallop.R > $L/log_09.txt 2>&1
bash scrapper/gazestani_2023/09b_permutacion_modelo.sh 200        > $L/log_09b.txt 2>&1   # ~2 h
Rscript scrapper/gazestani_2023/09c_resumen_permutacion.R         > $L/log_09c.txt 2>&1
Rscript scrapper/gazestani_2023/09d_permutacion_por_contraste.R   > $L/log_09d.txt 2>&1
```

Inputs for 04–06: the Scallop tables shared from the reference pipeline
(`data/maxi_2026-12-16/`, not tracked).

### Permutation with the original Scallop noise

To check that the result does not depend on the reimplementation (08a), the permutation was repeated with the reference Scallop noise, all cell types included (ExN too):

```bash
# 200 permutations, output in results/.../scallop_perm_referencia/<seed>/
for s in $(seq 1 200); do PERMUTAR=$s Rscript 04_gazestani_ruido_scallop.R; done
RUIDO_REFERENCIA=1 Rscript 09c_resumen_permutacion.R
RUIDO_REFERENCIA=1 Rscript 09d_permutacion_por_contraste.R
```

Without `RUIDO_REFERENCIA`, 09c and 09d read the own noise (`scallop_propio/`, `scallop_perm/`) as before. Both noises give the same conclusion: the number of contrasts with FDR < 0.1 is what chance produces, and none survives the max-|z| correction.

## References

- Gazestani V et al. (2023). Early Alzheimer's disease pathology in human cortex involves transient cell states. *Cell* 186:4438–4453. [doi:10.1016/j.cell.2023.08.005](https://doi.org/10.1016/j.cell.2023.08.005)
- Ibañez-Solé O et al. (2022). Lack of evidence for increased transcriptional noise in aged tissues. *eLife* 11:e80380. [doi:10.7554/eLife.80380](https://doi.org/10.7554/eLife.80380)
- Kubinec R (2023). Ordered beta regression. *Polit Anal* 31:519–536. [doi:10.1017/pan.2022.20](https://doi.org/10.1017/pan.2022.20)
- Brooks ME et al. (2017). glmmTMB. *R J* 9:378–400. [doi:10.32614/RJ-2017-066](https://doi.org/10.32614/RJ-2017-066)
- Korsunsky I et al. (2019). Harmony. *Nat Methods* 16:1289–1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0)
- Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden. *Sci Rep* 9:5233. [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z)
- Phipson B, Smyth GK (2010). Permutation p-values should never be zero. *Stat Appl Genet Mol Biol* 9:39. [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)
- Westfall PH, Young SS (1993). *Resampling-based multiple testing*. Wiley.
- Zimmerman KD et al. (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun* 12:738. [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1)
