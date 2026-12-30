# Transcriptional noise in Alzheimer's disease progression

Code for the MSc thesis *Decoding molecular instability: transcriptional noise in
the context of Alzheimer's disease progression* (CBMSO). Alba Pintado, MSc in
Bioinformatics and Data Science in Personalised Precision Medicine (ISCIII).

**Question.** Does transcriptional noise (cell-to-cell variability in gene
expression within a cell type) change with Alzheimer's disease (AD), early or late?

| | Lau 2020 | Gazestani 2023 |
|---|---|---|
| Tissue | Prefrontal cortex, post mortem | Frontal cortex biopsies, living patients |
| Stage | Late AD | Early (Aβ+) and intermediate (Aβ+Tau+) |
| Donors | 21 (12 AD, 9 control) | 52 (25 control, 19 Aβ+, 8 Aβ+Tau+) |

## Workflow

![Workflow](docs/workflow.png)

## Datasets

| Dataset | Tissue | Donors | Nuclei (raw → analysed) | Folder |
|---|---|---|---|---|
| Grubman et al. 2019, *Nat Neurosci* | Entorhinal cortex | 12 (6 AD, 6 control) | 13,214 (2,171 astrocytes) | `scrapper/grubman_2019` |
| Lau et al. 2020, *PNAS* | Prefrontal cortex | 21 (12 AD, 9 control) | 179,392 → 137,303 (this repo); 127,943, 20 donors (`alba_tfm`) | `scrapper/lau_2020`, `scanpy/lau_2020` |
| Gazestani et al. 2023, *Cell* | Frontal cortex biopsies (living patients) | 52 (25 control, 19 Aβ+, 8 Aβ+Tau+) | ~958,000 (capped per donor × cell type) | `scrapper/gazestani_2023`, `alba_tfm` (dataset `nph`) |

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
3. **Transcriptional noise.** Distance to the mean profile of each donor ×
   cell type (`cor_dist`, `euc_dist`, as in DECIBEL), mixed models with the
   donor as a random effect, robustness checks, depth matching and the same
   analysis without decontX (scripts 05–07), and the Scallop noise by
   subpopulation (07a–07c).

**Gazestani et al. 2023.** Early and intermediate stages in living patients.
The same distance-based noise (scripts 01–03), and the Scallop noise per nucleus
of the reference pipeline `alba_tfm`, modelled by subpopulation and described
per donor, with UMAPs (scripts 04–06); the Scallop noise recomputed with my own
implementation and a permutation test of the subpopulation model (scripts 08–09).

See the README in each folder for details.

## Repository layout

```
alzheimer_tn/
├── scrapper/                      R / Bioconductor (main analysis)
│   ├── lau_2020/                  01 preprocessing → 02 analysis → 03–04 UMAP/Harmony checks
│   │                              05 noise + mixed model → 06 depth-matched noise
│   │                              → 07 noise without decontX → 07a–07c Scallop by subpopulation
│   ├── gazestani_2023/            00 inspection → 01 extraction → 02 noise + mixed model
│   │                              → 03 depth-matched noise → 04 Scallop noise by subpopulation
│   │                              → 05 donor-level description → 06a/06b UMAP
│   │                              → 08a/08b own Scallop → 09–09d permutation tests
│   ├── figuras/                   common figure style (tema_tfm.R) and solo_figuras.R
│   └── grubman_2019/              exploratory
├── scanpy/lau_2020/               Python version (scanpy + statsmodels)
│   ├── 01_analisis_lau.py         Harmony, Leiden, markers, PyDESeq2
│   └── 02_ruido_submuestreo_lau.py  noise, depth matching and mixed model
├── docs/                          workflow figure shown here
├── envs/                          conda environments
├── CITATION.cff                   how to cite this repository
└── LICENSE                        MIT
```

Code comments, console messages and figure labels are in Spanish, the language
of the thesis; the READMEs are in English.

Each script folder has its own README with the steps and how to run it, and a
`logs/` folder with the output of the last run. Every R analysis script ends with
a `# ==== FIGURAS ====` section that draws its figures from the tables it has
written; `scrapper/figuras/solo_figuras.R <script|todos>` redraws them without
repeating the analysis.

| Step | R | Python |
|---|---|---|
| Preprocessing (QC, decontX, scDblFinder) | `scrapper/lau_2020/01_lau_preprocesado.R` | — (same object, exported to `.h5ad`) |
| Analysis (HVGs, PCA, clustering, markers, pseudobulk DE) | `02_lau_analisis.R` | `scanpy/lau_2020/01_analisis_lau.py` |
| Noise and mixed model | `05_lau_ruido_modelo_mixto.R` | `scanpy/lau_2020/02_ruido_submuestreo_lau.py` |
| Depth-matched noise | `06_lau_ruido_submuestreo.R` | `scanpy/lau_2020/02_ruido_submuestreo_lau.py` |
| Noise without ambient RNA correction | `07_lau_ruido_sin_decontx.R` | — |
| Gazestani: distance-based noise | `scrapper/gazestani_2023/01–03` | — |
| Gazestani: Scallop noise by subpopulation | `04_gazestani_ruido_scallop.R`, `05_gazestani_scallop_descriptivo.R` | — |
| Gazestani: UMAP | `06a_gazestani_exportar_cuentas.R` | `06b_gazestani_umap.py` |
| Lau: Scallop noise by subpopulation | `scrapper/lau_2020/07a`, `07c` | `07b_lau_scallop.py` |
| Gazestani: own Scallop and permutation test | `08b`, `09`, `09b`–`09d` | `08a_gazestani_scallop_propio.py` |

## Branches

- `main`: the analysis above.
- `scallop-lau`: Scallop noise by subpopulation in Lau (07a–07c).
- `scallop-validacion`: own Scallop in Gazestani and permutation tests (08–09);
  includes `scallop-lau`.
- `inferencia-ruido`: steps 11 (permutation, power, convergence, metric
  selection, donor influence, equivalence) and 12 (cross-dataset
  meta-analysis) adapted to the supervisors' pipeline `alba_tfm`, kept apart
  from `main` until they are merged there.

## Relation to the `alba_tfm` repository

From November 2026 the reference pipeline of the thesis lives in the supervisors'
repository `llorenslab322/alba_tfm` (private): steps 01–10 (QC, doublets, ambient
RNA, Harmony, pseudobulk DE, noise metrics and a mixed model of noise). This
repository holds my own implementation of the analysis, used to develop and test
the statistics, and the adaptation of steps 11–12 in the branch above.

## Current status (29-12-2026)

- Lau and Gazestani processed end to end with my pipeline (Gazestani without
  excitatory neurons, which do not fit in memory on a laptop).
- Noise metrics, mixed models and robustness checks (permutation, power,
  leave-one-donor-out, equivalence, depth matching, analysis without decontX)
  implemented and run.
- Scallop noise by subpopulation: reference model reproduced for Gazestani,
  described per donor and shown on UMAPs; applied to Lau (07a–07c); recomputed
  with my own implementation and checked with a permutation test of the
  per-nucleus model (08–09).

## Requirements

- R ≥ 4.3 with `SingleCellExperiment`, `scrapper`, `celda`, `scDblFinder`,
  `scater`, `edgeR`, `org.Hs.eg.db`, `AnnotationDbi`, `BiocParallel`, `rhdf5`
  and `dbscan`, plus `mclust`, `ggplot2`, `patchwork`, `hexbin`, `dplyr`,
  `tidyr`, `readr`, `lme4`, `lmerTest` and `glmmTMB` (≥ 1.1.7, ordered beta
  family) from CRAN; `qs` in a separate R 4.4 environment to read the Gazestani objects.
- Python ≥ 3.10 with `scanpy`, `anndata`, `h5py`, `harmonypy`, `leidenalg`,
  `pydeseq2`, `statsmodels` and `igraph` (see `envs/`). DECIBEL is not on pip: clone it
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
- Leng K et al. (2021). Molecular characterization of selectively vulnerable neurons in Alzheimer's disease. *Nat Neurosci* 24:276–287. [doi:10.1038/s41593-020-00764-7](https://doi.org/10.1038/s41593-020-00764-7)
- Gabitto MI et al. (2024). Integrated multimodal cell atlas of Alzheimer's disease. *Nat Neurosci* 27:2366–2383. [doi:10.1038/s41593-024-01774-5](https://doi.org/10.1038/s41593-024-01774-5)
- Mathys H et al. (2024). Single-cell multiregion dissection of Alzheimer's disease. *Nature* 632:858–868. [doi:10.1038/s41586-024-07606-7](https://doi.org/10.1038/s41586-024-07606-7)

**Transcriptional noise**

- Ibañez-Solé O et al. (2022). Lack of evidence for increased transcriptional noise in aged tissues. *eLife* 11:e80380. [doi:10.7554/eLife.80380](https://doi.org/10.7554/eLife.80380)
- Bartz J et al. (2023). Progress in discovering transcriptional noise in aging. *Int J Mol Sci* 24:3701. [doi:10.3390/ijms24043701](https://doi.org/10.3390/ijms24043701)
- Rosales-Alvarez RE et al. (2023). VarID2 quantifies gene expression noise dynamics and unveils functional heterogeneity of ageing hematopoietic stem cells. *Genome Biol* 24:148. [doi:10.1186/s13059-023-02974-1](https://doi.org/10.1186/s13059-023-02974-1)
- Amit G et al. (2022). Global coordination level in single-cell transcriptomic data. *Sci Rep* 12:7547. [doi:10.1038/s41598-022-11507-y](https://doi.org/10.1038/s41598-022-11507-y)
- Scallop (noise as instability of cluster membership): https://gitlab.com/olgaibanez/scallop; described in Ibañez-Solé et al. (2022), above.

**Methods**

- Lun A. *Single-cell RNA-seq analysis with scrapper*. https://bioconductor.org/books/release/scrapbook/
- Amezquita RA et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nat Methods* 17:137–145. [doi:10.1038/s41592-019-0654-x](https://doi.org/10.1038/s41592-019-0654-x)
- Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 19:15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)
- Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 9:5233. [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z)
- Korsunsky I et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods* 16:1289–1296. [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0)

**Statistics**

- Bates D et al. (2015). Fitting linear mixed-effects models using lme4. *J Stat Softw* 67(1):1–48. [doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01)
- Brooks ME et al. (2017). glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. *R J* 9:378–400. [doi:10.32614/RJ-2017-066](https://doi.org/10.32614/RJ-2017-066)
- Kubinec R (2023). Ordered beta regression: a parsimonious, well-fitting model for continuous data with lower and upper bounds. *Polit Anal* 31:519–536. [doi:10.1017/pan.2022.20](https://doi.org/10.1017/pan.2022.20)
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 57:289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun* 12:738. [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1)
- Westfall PH, Young SS (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment*. Wiley, New York.
- Squair JW et al. (2021). Confronting false discoveries in single-cell differential expression. *Nat Commun* 12:5692. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)
- Phipson B, Smyth GK (2010). Permutation p-values should never be zero. *Stat Appl Genet Mol Biol* 9:39. [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)
- DerSimonian R, Laird N (1986). Meta-analysis in clinical trials. *Control Clin Trials* 7:177–188. [doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456%2886%2990046-2)

## How to cite

Pintado A (2027). *Decoding molecular instability: transcriptional noise in the
context of Alzheimer's disease progression*. MSc thesis, Centro de Biología
Molecular Severo Ochoa (CBMSO) and Instituto de Salud Carlos III.
Code: https://github.com/alba-pintado/alzheimer_tn (see `CITATION.cff`).

## License

Code released under the MIT License (see `LICENSE`). The datasets belong to
their authors and are not redistributed here.
