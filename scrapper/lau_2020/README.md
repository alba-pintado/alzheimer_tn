# Lau et al. 2020

Lau et al. 2020, *PNAS* (doi:10.1073/pnas.2008762117). Single-nucleus RNA-seq
of human prefrontal cortex from 21 donors (12 AD, 9 control), 179,392 nuclei.
All 21 donors are kept; the final object has 137,303 annotated nuclei.

| Script | File |
|---|---|
| 1. Preprocessing | `01_lau_preprocesado.R` |
| 2. Analysis | `02_lau_analisis.R` |
| 3. UMAP diagnostic (exploratory) | `03_lau_diagnostico_umap.R` |
| 4. Harmony test (exploratory) | `04_lau_harmony.R` |
| 5. Transcriptional noise and mixed model | `05_lau_ruido_modelo_mixto.R` |
| 6. Noise with depth matched by downsampling | `06_lau_ruido_submuestreo.R` |
| 7. Noise without ambient RNA correction | `07_lau_ruido_sin_decontx.R` |

The analysis script reads the object saved by the preprocessing script, so they
must be run in that order. Scripts 3 to 5 read the analysis object and do not
modify it: 3 and 4 are checks of the UMAP and a test of an alternative batch
correction; 5 measures transcriptional noise and tests AD vs control.

## 1. Preprocessing

| Step | What it does | Tool |
|---|---|---|
| 1 | Quality control, median ± 2.5 MAD thresholds per donor (`NUM_MADS`) | `scrapper` |
| 2 | Ambient RNA correction, run donor by donor; nuclei with contamination > 0.5 removed | `decontX` (`celda`) |
| 2.4 | Loss per donor in the contamination filter (see below) | — |
| 3 | Doublet detection on the original counts, per donor | `scDblFinder` |
| 4 | Normalisation on the decontX-corrected counts | `scrapper` |
| 5 | Removal of genes detected in fewer than 3 nuclei | — |
| 5.1 | Check of the nucleus order (see below) | — |
| 6 | Summary table and saving of the final object | — |

**AD6.** An earlier version excluded AD6 because it lost 24 % of its nuclei in
the contamination filter. In the current version it loses 9 %, like AD4
(9 %), so it no longer stands out and all 21 donors are kept. The loss per
donor is still printed to check that no donor separates from the rest.

**Stricter QC.** Thresholds use 2.5 MADs instead of the default 3. This removes
about 4,400 more nuclei, in similar proportions in AD (10.7 %) and control
(11.8 %), removes a small low-quality endothelial cluster and does not change
the structure of the data or the AD vs control results.

**Check of the nucleus order.** decontX and scDblFinder process each donor
separately and the results are joined back, so the script checks that every
column is still the same nucleus. It stops with an error if any of these fails:

1. nucleus names are unique and all exist in the original object;
2. the metadata of each nucleus (donor, condition, cell type…) is identical to the original;
3. `counts`, `decontXcounts` and `logcounts` have the nuclei in the same order;
4. in every nucleus, the decontX-corrected counts do not exceed the original counts;
5. the counts of a random sample of nuclei are identical to those in the original object.

It also saves the number of nuclei per donor at each step.

| Step | Nuclei |
|---|---|
| Original | 179,392 |
| After QC (2.5 MAD) | 159,295 |
| After contamination filter | 154,154 |
| After doublet removal | 139,430 |
| Without unannotated nuclei (analysis) | 137,303 |

29,447 genes remain. The proportion of nuclei removed is similar in AD and
control at every step, and all order checks pass.

## 2. Analysis

| Step | What it does | scrapper book |
|---|---|---|
| 0 | Removal of nuclei without cell type (NA in the annotation) | — |
| 1 | 3,000 highly variable genes, blocking by donor | ch. 3 |
| 2 | PCA (25 components) blocked by donor, and R² of each PC against cell type and donor | ch. 4, 8 |
| 3 | MNN correction by donor, used only for UMAP and clustering | ch. 8 |
| 4 | UMAP, with nuclei drawn in random order | ch. 5 |
| 5 | SNN clustering, purity, ARI and donor composition per cluster | ch. 6 |
| 6 | Markers per cluster on uncorrected logcounts | ch. 7 |
| 7 | Pseudobulk AD vs control per cell type (edgeR) and differential abundance | ch. 8 |
| 8 | Multi-omics: checked, not applicable (snRNA-seq only) | ch. 9 |

Because every donor is either AD or control, correcting by donor also removes
part of the disease effect. The MNN space is therefore used only for
visualisation and clustering; markers and AD vs control use uncorrected data.

## 3. UMAP diagnostic (exploratory)

`03_lau_diagnostico_umap.R` finds the islands of the MNN UMAP with DBSCAN
(`dbscan`, eps = 0.3, minPts = 20) and, for each island, reports size, cell
type, donors, AD fraction and quality metrics (detected genes, mitochondrial %,
decontX contamination, scDblFinder score). It also recomputes the UMAP on the
uncorrected PCA.

- Current version: 38 islands with MNN and 20 without correction. Blocking the
  PCA by donor and stricter QC do not change the number of MNN islands, so the
  fragmentation comes from MNN, which splits neuronal subtypes, not from
  nucleus quality.
- Islands contain nuclei from most donors and none is dominated by one donor.
- A group of about 1,350 excitatory nuclei with few genes and mitochondrial
  genes among its markers remains; it can be filtered before the noise
  analysis.

## 4. Harmony test (exploratory)

`04_lau_harmony.R` replaces MNN with Harmony (by donor) on the same 25-PC PCA
and recomputes R², UMAP and SNN clustering. It was run on an earlier version
of the object (3 MADs, without AD6) as a comparison; MNN is kept in the main
analysis.

| | MNN | Harmony |
|---|---|---|
| UMAP islands | 42 | 17 |
| SNN clusters | 33 | 25 |
| ARI vs authors' annotation | 0.30 | 0.44 |
| PC1 R² vs cell type | 0.977 | 0.974 |
| PC1 R² vs donor | 0.066 | 0.067 |

Markers are computed per cluster, so they would change with Harmony; pseudobulk
and differential abundance use uncorrected counts and the authors' cell types,
so they do not depend on this choice.

## 5. Transcriptional noise and mixed model

Measures transcriptional noise per donor and cell type and tests whether it
differs between AD and control, with the checks agreed in the supervision
meeting of 27-11-2026. The same analyses are implemented as steps 11 and 12 of
the `alba_tfm` pipeline.

| Section | What it does |
|---|---|
| 1 | The same 3,000 HVGs as the analysis script |
| 2 | Per nucleus, on the HVGs: `cor_dist` (1 − Pearson correlation with the mean profile of its donor × cell type group; Ibañez-Solé et al. 2022) and `euc_dist` (Euclidean distance to it). Up to 500 nuclei per group; the group value is the median, so the replicate is the donor |
| 3 | Metric selection: Spearman correlation between donors within cell type (Fisher z average), among metrics and with depth |
| 4 | Mixed model `metric ~ celltype + celltype:condition + log10_umis + age + sex + (1 \| donor)`; AD effect per cell type, also in within-cell-type SD |
| 5 | Convergence: lme4 warnings, singular fit, betas across four optimisers, comparison with OLS |
| 6 | Permutation test: AD/control labels shuffled between donors (1,000×); per cell type and max-\|t\| FWER |
| 7 | Power: minimum detectable effect at 80 % with the real donors per cell type |
| 8 | Influence of each donor: the model refitted leaving out one donor at a time |
| 9 | Equivalence (TOST): is the AD effect smaller than 0.5 / 1 SD? |

**Results (30-11-2026, 21 donors, 144 donor × cell type groups).**

| | `cor_dist` | `euc_dist` |
|---|---|---|
| AD effect per cell type (SD) | −0.31 to +0.21 | −0.26 to +0.17 |
| p (FDR) | 0.14–0.99 (≥ 0.91) | 0.39–0.80 (0.80) |
| Upper 95 % CI | ≤ +0.59 SD | ≤ +0.92 SD |
| Converges / singular | yes / no | yes / no |
| Correlation with depth (log10 UMIs) | −0.92 | −0.92 |

- No AD effect on noise in any cell type; the permutation test agrees (FWER ≥ 0.63).
  The 95 % CIs rule out increases in `cor_dist` above ~0.6 SD.
- Minimum detectable effect at 80 % power: 1.3 SD (1.4 SD in endothelial cells).
- Both metrics follow sequencing depth closely, so depth is a covariate, and they
  are nearly redundant with each other (rho = 0.90). NC16 and AD6, the two donors
  with the lowest depth, show high noise in most cell types.

## 6. Noise with depth matched by downsampling

Noise follows sequencing depth closely (ρ = −0.92), and in script 05 depth is only a
covariate. Here depth is matched **before** measuring noise: within each cell type,
the counts of every nucleus are binomially downsampled to the 20th percentile of
UMIs of that type, and nuclei below it are dropped. Noise is then measured as in
script 05 and the mixed model is fitted without the depth covariate, on the raw
metrics and with each metric standardised within cell type (effects in SD).

| | `cor_dist` |
|---|---|
| Target depth | 824 (Endo) to 2,012 (ExN) UMIs |
| Nuclei kept | 109,860 of 137,303 (80 %) |
| Correlation with original depth | −0.33 to +0.20 (was −0.92) |
| AD effect per cell type (SD) | −0.37 to +0.86 |
| p (FDR) | 0.16–0.90 (0.90) |
| Agreement with script 05 effects | r = 0.44 |

- Matching depth removes most of the technical dependence, and there is still no AD
  effect in any cell type.
- `euc_dist` ends up on a different scale in each cell type, so it is read from the
  standardised model (`05_modelo_submuestreo_z.csv`).

## 7. Noise without ambient RNA correction

decontX subtracts from each nucleus counts estimated from the profile of the rest,
which could in principle make nuclei more alike and hide a disease effect. Script 07
repeats script 05 on the **original counts** (same nuclei, size factors centred by
donor, log2; same model, permutations, power, leave-one-donor-out and equivalence)
and compares the effects with those of script 05.

| | Without decontX |
|---|---|
| AD effect per cell type (SD) | −0.21 to +0.16 |
| p (FDR) | 0.40–0.89 (≥ 0.82) |
| Permutation p / FWER | ≥ 0.23 / ≥ 0.97 |
| Correlation with depth (`cor_dist`) | −0.95 (unchanged) |
| Agreement with script 05 effects | r = 0.84 |

- Effects are nearly the same with and without decontX; the ambient RNA correction
  does not explain the negative result.
- All effects are equivalent to zero within ±1 SD (TOST).

## Running it

From a terminal rather than an editor (the preprocessing takes over an hour and
needs about 20 GB of RAM at its peak):

```bash
Rscript 01_lau_preprocesado.R > log_preprocesado.txt 2>&1 && \
Rscript 02_lau_analisis.R > log_analisis.txt 2>&1
Rscript 03_lau_diagnostico_umap.R > log_diagnostico.txt 2>&1
Rscript 04_lau_harmony.R > log_harmony.txt 2>&1
Rscript 05_lau_ruido_modelo_mixto.R > log_05_ruido.txt 2>&1
Rscript 06_lau_ruido_submuestreo.R > log_06_submuestreo.txt 2>&1
Rscript 07_lau_ruido_sin_decontx.R > log_07_sin_decontx.txt 2>&1
```

Outputs:

- `results/01_preprocesado/Lau_32989152/`: contamination histogram, filtering summary and nuclei per donor.
- `results/02_analisis/Lau_32989152/`: mean–variance plot, scree plot, UMAPs, markers, pseudobulk results and differential abundance.
- `results/02_analisis/Lau_32989152/diagnostico_umap/` and `.../harmony/`: island table, UMAPs and the MNN vs Harmony comparison.
- `results/05_ruido/Lau_32989152/`: noise per donor × cell type, metric correlation, mixed-model contrasts, convergence, permutation, power, leave-one-donor-out, equivalence and figures.
- `results/05_ruido/Lau_32989152/sin_decontx/`: the same outputs as script 05 on the original counts, plus `15_comparacion_con_decontx.csv/.png`.
- `results/05_ruido/Lau_32989152/submuestreo/`: depth-matched noise, remaining depth dependence, mixed models (raw and standardised) and comparison with script 05.
- `results/objects/lau_sce_preprocesado.rds` and `results/objects/lau_sce_analisis.rds`.

## References

- Lau SF et al. (2020). Single-nucleus transcriptome analysis reveals dysregulation of angiogenic endothelial cells and neuroprotective glia in Alzheimer's disease. *PNAS* 117:25800–25809.
- Yang S et al. (2020). Decontamination of ambient RNA in single-cell RNA-seq with DecontX. *Genome Biol* 21:57.
- Germain PL et al. (2021). Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research* 10:979.
- Haghverdi L et al. (2018). Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nat Biotechnol* 36:421–427.
- Crowell HL et al. (2020). muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nat Commun* 11:6077.
- Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nat Commun* 12:5692.
- Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods* 16:1289–1296.
- Hahsler M, Piekenbrock M, Doran D (2019). dbscan: Fast density-based clustering with R. *J Stat Softw* 91(1):1–30.
- Ibañez-Solé O et al. (2022). Lack of evidence for increased transcriptional noise in aged tissues. *eLife* 11:e80380.
- Bates D et al. (2015). Fitting linear mixed-effects models using lme4. *J Stat Softw* 67(1):1–48.
- Kuznetsova A et al. (2017). lmerTest package: tests in linear mixed effects models. *J Stat Softw* 82(13):1–26.
- Zimmerman KD et al. (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun* 12:738.
- Phipson B, Smyth GK (2010). Permutation p-values should never be zero. *Stat Appl Genet Mol Biol* 9:39.
- Lakens D (2017). Equivalence tests: a practical primer. *Soc Psychol Personal Sci* 8:355–362.
- Traag VA et al. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 9:5233.
- Kubinec R (2023). Ordered beta regression. *Polit Anal* 31:519–536.
- Brooks ME et al. (2017). glmmTMB. *R J* 9:378–400.

## Scallop noise by subpopulation (07a–07c)

The subpopulation analysis of Gazestani (`scrapper/gazestani_2023/04`) applied to Lau.

| Script | What it does | Input | Output |
|---|---|---|---|
| `07a_lau_exportar_scallop.R` | Up to 300 nuclei per donor × cell type; adds sex, age, PMI and gene symbols from the original object | `results/objects/lau_2020/lau_sce_final.rds`, `data/raw/Lau_32989152/Lau2020_sce.rds` | `data/lau_scallop/entrada/` |
| `07b_lau_scallop.py` | Graph per cell type (5,000 HVGs by donor, 50 PCs, Harmony, 15 neighbours), subpopulations with Leiden and Scallop noise per nucleus | `data/lau_scallop/entrada/` | `data/lau_scallop/salida/` |
| `07c_lau_scallop_modelo.R` | Ordered beta model (glmmTMB) per cell type, AD vs control contrasts, FDR; figures | `data/lau_scallop/salida/ruido_por_nucleo.csv` | `results/lau_2020/07_scallop/` |

Scallop is reimplemented in `07b` because the package could not be installed:
reference Leiden clustering, 30 re-clusterings of 80 % of the nuclei at ten
resolutions, Hungarian matching and noise = 1 − frequency of keeping the
reference cluster. The same implementation is validated against the reference
pipeline in `scrapper/gazestani_2023/08a–08b`.

Environments: R 4.6.1 (glmmTMB 1.1.15.2, emmeans 2.0.5, patchwork 1.3.2);
Python with scanpy, harmonypy and igraph 1.0.0.

```bash
Rscript scrapper/lau_2020/07a_lau_exportar_scallop.R > scrapper/lau_2020/logs/log_07a.txt 2>&1
python3 scrapper/lau_2020/07b_lau_scallop.py         > scrapper/lau_2020/logs/log_07b.txt 2>&1
Rscript scrapper/lau_2020/07c_lau_scallop_modelo.R   > scrapper/lau_2020/logs/log_07c.txt 2>&1
```
