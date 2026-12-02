# Transcriptional noise in Alzheimer's disease progression

Code for the MSc thesis *Transcriptional noise in Alzheimer's disease
progression* (CBMSO). Alba Pintado, MSc in Bioinformatics and Data Science
(ISCIII).

The aim is to measure transcriptional noise (cell-to-cell variability in gene
expression within a cell type) in single-nucleus RNA-seq of the human brain and
compare it between Alzheimer's disease (AD) and control donors.

## Datasets

| Dataset | Tissue | Donors | Nuclei (raw → analysed) | Folder |
|---|---|---|---|---|
| Grubman et al. 2019, *Nat Neurosci* | Entorhinal cortex | 12 (6 AD, 6 control) | 13,214 (2,171 astrocytes) | `scrapper/grubman_2019` |
| Lau et al. 2020, *PNAS* | Prefrontal cortex | 21 (12 AD, 9 control) | 179,392 → 137,303 (this repo); 127,943, 20 donors (`alba_tfm`) | `scrapper/lau_2020`, `scanpy/lau_2020` |
| Gazestani et al. 2023, *Cell* | Frontal cortex biopsies (living patients) | 52 (25 control, 19 Aβ+, 8 Aβ+Tau+) | ~958,000 (up to 500 per donor × cell type) | `scrapper/gazestani_2023` |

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
   Then transcriptional noise per donor and cell type and a mixed model of AD vs
   control, with permutation, power, convergence, donor influence and
   equivalence checks (`05_lau_ruido_modelo_mixto.R`).
2. **Export to Python (`scanpy/lau_2020`).** The final R object is written to
   `.h5ad` in two steps to fit in memory. The `.h5ad` is the input for the
   Python analysis and for DECIBEL.
3. **Transcriptional noise (DECIBEL).** *Work in progress:* the Python analysis
   and the noise scripts will be added once they have been run and reviewed.

See the README in each folder for details.

## Relation to the `alba_tfm` repository

From November 2026 the thesis pipeline lives in the supervisors' repository
`llorenslab322/alba_tfm` (private), a rewritten and extended version of the
Lau 2020 scripts in this repository (steps 01–10: QC, doublets, ambient RNA,
Harmony, pseudobulk DE, noise metrics with decibel/scallop/GCL and a mixed
model of noise). This repository keeps the first version of the analysis
(`scrapper/`, `scanpy/`) as the record of how the pipeline was built.

My contributions to `alba_tfm` (November 2026); the same analyses run on my own Lau object in
`scrapper/lau_2020/05_lau_ruido_modelo_mixto.R`:

- **Step 11 `11_noise_inference.R`**: (A) permutation test that shuffles AD /
  control labels between donors to check the mixed-model p-values; (B) power
  analysis and minimum detectable effect (analytic and by simulation of the
  mixed model); (C) convergence, singularity and stability of the fixed
  effects across four lme4 optimisers.
- **Step 12 `12_cross_dataset.R`**: random-effects meta-analysis
  (DerSimonian-Laird, Q, I²) of the AD effects of Lau 2020 and Gazestani 2023
  per metric and cell type.

## Current status (02-12-2026)

- Pipeline `alba_tfm`: 127,943 nuclei from 20 donors (AD6 excluded at QC).
- Noise differs between cell types (neurons most stable, oligodendrocytes and
  microglia least) but not between AD and control after adjusting for age, sex,
  PMI and depth.
- Power (step 11): with 9 vs 11 donors the minimum detectable effect per cell
  type at 80 % power is ~1.3 SD; in Gazestani it drops to ~0.9 SD for Aβ+ vs
  control (~1.2 SD for Aβ+Tau+, 8 donors).
- My own Lau object (`scrapper/lau_2020/05_lau_ruido_modelo_mixto.R`, 21 donors): no AD
  effect on transcriptional noise in any cell type (FDR ≥ 0.8); the 95 % CIs rule out increases
  above ~0.6 SD; the mixed models converge and are not singular; noise metrics correlate −0.92
  with sequencing depth.
- Gazestani 2023 (`scrapper/gazestani_2023`): six of seven cell types extracted from the `.qs`
  objects; excitatory neurons pending (they do not fit in memory). Noise analysis ready.
- Next: run steps 11–12 on the real step-09 tables, process Gazestani (NPH)
  with the same pipeline, and write Results and Discussion (early vs late AD).

## Requirements

- R ≥ 4.3 with `SingleCellExperiment`, `scrapper`, `celda`, `scDblFinder`,
  `scater`, `edgeR`, `org.Hs.eg.db`, `AnnotationDbi`, `BiocParallel`, `rhdf5`
  and `dbscan`, plus `mclust` and `ggplot2` (CRAN).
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
