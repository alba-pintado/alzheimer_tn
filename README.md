# Transcriptional noise in Alzheimer's disease progression

Code for the MSc thesis *Decoding molecular instability: transcriptional noise in
the context of Alzheimer's disease progression* (CBMSO). Alba Pintado, MSc in
Bioinformatics and Data Science in Personalised Precision Medicine (ISCIII).

**Question.** Does transcriptional noise (cell-to-cell variability in gene
expression within a cell type) change with Alzheimer's disease (AD), early or late?

**Short answer so far.** No. In two cohorts with complementary designs, late AD
(Lau 2020, post mortem) and early AD (Gazestani 2023, biopsies of living
patients), noise does not change in any cell type, and the equivalence tests rule
out effects larger than about 1 SD. Sequencing depth, not disease, is the main
driver of noise metrics, and matching depth by downsampling does not change the
conclusion.

| | Lau 2020 | Gazestani 2023 |
|---|---|---|
| Tissue | Prefrontal cortex, post mortem | Frontal cortex biopsies, living patients |
| Stage | Late AD | Early (Aβ+) and intermediate (Aβ+Tau+) |
| Donors | 21 (12 AD, 9 control) | 52 (25 control, 19 Aβ+, 8 Aβ+Tau+) |
| Noise ~ depth, before → after matching | ρ = −0.95 → −0.01 | ρ = −0.81 → −0.08 |
| Disease effect on noise (depth matched) | p ≥ 0.13 in all cell types | p ≥ 0.085 in all cell types |

## Workflow

![Workflow](docs/workflow.png)

## Datasets

| Dataset | Tissue | Donors | Nuclei (raw → analysed) | Folder |
|---|---|---|---|---|
| Grubman et al. 2019, *Nat Neurosci* | Entorhinal cortex | 12 (6 AD, 6 control) | 13,214 (2,171 astrocytes) | `scrapper/grubman_2019` |
| Lau et al. 2020, *PNAS* | Prefrontal cortex | 21 (12 AD, 9 control) | 179,392 → 137,303 (this repo); 127,943, 20 donors (`alba_tfm`) | `scrapper/lau_2020`, `scanpy/lau_2020` |
| Gazestani et al. 2023, *Cell* | Frontal cortex biopsies (living patients) | 52 (25 control, 19 Aβ+, 8 Aβ+Tau+) | ~958,000 (capped per donor × cell type) | `alba_tfm` (dataset `nph`) |

**Grubman et al. 2019.** Analysis of the astrocytes following the scrapper book.
Disease and batch are confounded in this design, so it was used to build and
test the pipeline.

**Lau et al. 2020.** The main dataset. The workflow has three parts, run in
this order:

1. **R (`scrapper/lau_2020`).** Preprocessing (QC with median ± 2.5 MAD per
   donor, ambient RNA with decontX, doublets with scDblFinder, normalisation,
   gene filtering and a check that every nucleus keeps its metadata) and
   analysis (chapters 3–9 of the scrapper book: HVGs, PCA blocked by donor, MNN,
   UMAP, clustering, markers, pseudobulk AD vs control and differential
   abundance). Nuclei without a cell type are removed. All 21 donors are kept.
2. **Export to Python (`scanpy/lau_2020`).** The final R object is written to
   `.h5ad` in two steps to fit in memory. The `.h5ad` is the input for the
   Python analysis and for DECIBEL.
3. **Transcriptional noise (DECIBEL).** *Work in progress:* the Python analysis
   and the noise scripts will be added once they have been run and reviewed.

See the README in each folder for details.

## Key results

### Depth, not disease, drives noise metrics

Noise per donor × cell type against sequencing depth, with depth as a model
covariate (left) and with depth matched by binomial downsampling of each nucleus
to the 20th percentile of UMIs of its cell type (right).

**Lau 2020**

![Lau: noise vs depth](docs/figuras/lau_ruido_vs_profundidad.png)

**Gazestani 2023**

![Gazestani: noise vs depth](docs/figuras/gazestani_ruido_vs_profundidad.png)

### No disease effect once depth is matched

Effect of disease on noise per cell type, in SD of the metric within the cell type
(mixed model with donor as random effect; 95 % CI). Shaded: ±0.5 and ±1 SD.

| Lau 2020: AD vs control | Gazestani 2023: Aβ+ and Aβ+Tau+ vs control |
|---|---|
| ![Lau effects](docs/figuras/lau_efectos_submuestreo.png) | ![Gazestani effects](docs/figuras/gazestani_efectos_submuestreo.png) |

### Ambient RNA correction does not hide a signal

Noise measured on the original counts instead of the decontX-corrected ones
(Lau 2020, same nuclei, normalisation and model). Effects barely change
(r = 0.84 between the 14 effects) and none is significant (p ≥ 0.40).

![Lau: effects with and without decontX](docs/figuras/lau_con_sin_decontx.png)

## Repository layout

```
alzheimer_tn/
├── scrapper/                      R / Bioconductor (main analysis)
│   ├── lau_2020/                  01 preprocessing → 02 analysis → 03–04 UMAP/Harmony checks
│   │                              05 noise + mixed model → 06 depth-matched noise
│   │                              → 07 noise without decontX
│   ├── gazestani_2023/            00 inspection → 01 extraction → 02 noise + mixed model
│   │                              → 03 depth-matched noise
│   └── grubman_2019/              exploratory
├── scanpy/lau_2020/               Python version (scanpy + statsmodels)
│   ├── 01_analisis_lau.py         Harmony, Leiden, markers, PyDESeq2
│   └── 02_ruido_submuestreo_lau.py  noise, depth matching and mixed model
├── docs/                          workflow and figures shown here
└── envs/                          conda environments
```

Each script folder has its own README with the steps, results and how to run it,
and a `logs/` folder with the output of the last run.

| Step | R | Python |
|---|---|---|
| Preprocessing (QC, decontX, scDblFinder) | `scrapper/lau_2020/01_lau_preprocesado.R` | — (same object, exported to `.h5ad`) |
| Analysis (HVGs, PCA, clustering, markers, pseudobulk DE) | `02_lau_analisis.R` | `scanpy/lau_2020/01_analisis_lau.py` |
| Noise and mixed model | `05_lau_ruido_modelo_mixto.R` | `scanpy/lau_2020/02_ruido_submuestreo_lau.py` |
| Depth-matched noise | `06_lau_ruido_submuestreo.R` | `scanpy/lau_2020/02_ruido_submuestreo_lau.py` |
| Noise without ambient RNA correction | `07_lau_ruido_sin_decontx.R` | — |
| Gazestani | `scrapper/gazestani_2023/01–03` | — |

## Branches

- `main`: the analysis above.
- `alba/pasos-11-12`: steps 11 (permutation, power, convergence, metric
  selection, donor influence, equivalence) and 12 (cross-dataset
  meta-analysis) adapted to the supervisors' pipeline `alba_tfm`, kept apart
  from `main` until they are merged there.

## Relation to the `alba_tfm` repository

From November 2026 the reference pipeline of the thesis lives in the supervisors'
repository `llorenslab322/alba_tfm` (private): steps 01–10 (QC, doublets, ambient
RNA, Harmony, pseudobulk DE, noise metrics and a mixed model of noise). This
repository holds my own implementation of the analysis, used to develop and test
the statistics, and the adaptation of steps 11–12 in the branch above.

## Current status (09-12-2026)

- Lau and Gazestani analysed end to end with my pipeline (Gazestani without
  excitatory neurons, which do not fit in memory on a laptop).
- No disease effect on noise in any cell type, with depth as a covariate,
  matched by downsampling, or measured without decontX; equivalence tests
  exclude effects above ~1 SD.
- Next: excitatory neurons of Gazestani, comparison with the `alba_tfm` step-09
  tables, and R vs Python comparison.

## Requirements

- R ≥ 4.3 with `SingleCellExperiment`, `scrapper`, `celda`, `scDblFinder`,
  `scater`, `edgeR`, `org.Hs.eg.db`, `AnnotationDbi`, `BiocParallel`, `rhdf5`
  and `dbscan`, plus `mclust`, `ggplot2`, `lme4` and `lmerTest` (CRAN); `qs` in a separate R 4.4 environment to read the Gazestani objects.
- Python ≥ 3.10 with `scanpy`, `anndata`, `h5py`, `harmonypy`, `leidenalg`,
  `pydeseq2` and `statsmodels` (see `envs/`). DECIBEL is not on pip: clone it
  into `decibel/decibel_repo` (`git clone https://gitlab.com/olgaibanez/decibel.git decibel/decibel_repo`).

## Data

Data, results, objects (`.rds`, `.h5ad`, `.qs`), logs and the cloned DECIBEL
repository are not tracked (`.gitignore`). Set the `proyecto` variable at the
top of each R script to the local project path; Python scripts use the current
directory, so run everything from the project root, for example:

```bash
Rscript scrapper/lau_2020/01_lau_preprocesado.R > log_preprocesado.txt 2>&1
```

## Key references

**Datasets**

- Grubman A et al. (2019). A single-cell atlas of entorhinal cortex from individuals with Alzheimer's disease reveals cell-type-specific gene expression regulation. *Nat Neurosci* 22:2087–2097. [doi:10.1038/s41593-019-0539-4](https://doi.org/10.1038/s41593-019-0539-4)
- Lau SF et al. (2020). Single-nucleus transcriptome analysis reveals dysregulation of angiogenic endothelial cells and neuroprotective glia in Alzheimer's disease. *PNAS* 117:25800–25809. [doi:10.1073/pnas.2008762117](https://doi.org/10.1073/pnas.2008762117)

**Alzheimer's disease at single-cell resolution**

- Mathys H et al. (2019). Single-cell transcriptomic analysis of Alzheimer's disease. *Nature* 570:332–337. [doi:10.1038/s41586-019-1195-2](https://doi.org/10.1038/s41586-019-1195-2)
- Gazestani V et al. (2023). Early Alzheimer's disease pathology in human cortex involves transient cell states. *Cell* 186:4438–4453. [doi:10.1016/j.cell.2023.08.005](https://doi.org/10.1016/j.cell.2023.08.005)
- Mathys H et al. (2024). Single-cell multiregion dissection of Alzheimer's disease. *Nature* 632:858–868. [doi:10.1038/s41586-024-07606-7](https://doi.org/10.1038/s41586-024-07606-7)

**Transcriptional noise**

- Ibañez-Solé O et al. (2022). Lack of evidence for increased transcriptional noise in aged tissues. *eLife* 11:e80380. [doi:10.7554/eLife.80380](https://doi.org/10.7554/eLife.80380)
- Bartz J et al. (2023). Progress in discovering transcriptional noise in aging. *Int J Mol Sci* 24:3701. [doi:10.3390/ijms24043701](https://doi.org/10.3390/ijms24043701)
- Rosales-Alvarez RE et al. (2023). VarID2 quantifies gene expression noise dynamics and unveils functional heterogeneity of ageing hematopoietic stem cells. *Genome Biol* 24:148. [doi:10.1186/s13059-023-02974-1](https://doi.org/10.1186/s13059-023-02974-1)
- Amit G et al. (2022). Global coordination level in single-cell transcriptomic data. *Sci Rep* 12:7547. [doi:10.1038/s41598-022-11507-y](https://doi.org/10.1038/s41598-022-11507-y)

**Methods**

- Lun A. *Single-cell RNA-seq analysis with scrapper*. https://bioconductor.org/books/release/scrapbook/
- Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nat Methods* 17:137–145. [doi:10.1038/s41592-019-0654-x](https://doi.org/10.1038/s41592-019-0654-x)
- Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 19:15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)

**Statistics**

- Bates D et al. (2015). Fitting linear mixed-effects models using lme4. *J Stat Softw* 67(1):1–48. [doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01)
- Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun* 12:738. [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1)
- Phipson B, Smyth GK (2010). Permutation p-values should never be zero. *Stat Appl Genet Mol Biol* 9:39. [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)
- DerSimonian R, Laird N (1986). Meta-analysis in clinical trials. *Control Clin Trials* 7:177–188. [doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2)
