# Decoding Molecular Instability: Transcriptional Noise in the Context of Alzheimer's Disease Progression

MSc thesis, MSc in Bioinformatics and Data Science (ISCIII), carried out at the CBMSO.

This repository is a simplified, self-contained version of the
[`transcriptional_noise_integrated`](https://github.com/llorenslab322/transcriptional_noise_integrated)
project, applied to one single-nucleus RNA-seq dataset of human prefrontal cortex.

**Question.** Does transcriptional noise change in Alzheimer's disease (AD)? "Noise" is measured
in two different senses, and the thesis treats them separately:

- **Instability of cell identity**: how consistently a nucleus is assigned to its own
  subpopulation when the clustering is repeated (scallop).
- **Variability of the expression profile**: how far a nucleus is from the typical profile of
  its cell type (decibel distances), and how coordinated gene expression is within a group of
  nuclei (GCL).

A function-by-function description of the whole pipeline is in
[`docs/pipeline_reference.md`](docs/pipeline_reference.md).

---

## Data: Lau et al. 2020

> Lau SF, Cao H, Fu AKY, Ip NY. *Single-nucleus transcriptome analysis reveals dysregulation of
> angiogenic endothelial cells and neuroprotective glia in Alzheimer's disease.* PNAS 117(41):
> 25800-25809 (2020). [doi:10.1073/pnas.2008762117](https://doi.org/10.1073/pnas.2008762117).
> GEO: [GSE157827](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157827).

| | |
|---|---|
| Tissue | Post-mortem prefrontal cortex (Brodmann areas 6, 8 and 9), frozen; South West Dementia Brain Bank (UK) |
| Donors | 21: 12 AD and 9 normal controls (NC); one 10x library per donor |
| Groups | Defined by Braak stage: AD >= 4 (here 4-6), NC <= 2 (here 1-2). AD diagnosis by DSM-5 criteria |
| Exclusions | Other neurodegenerative, vascular, inflammatory or genetic disease, infection, trauma |
| Technology | Nuclei isolated on an OptiPrep gradient; 10x Chromium Single Cell 3' v3 (~16,000 nuclei targeted per sample); Illumina NovaSeq 6000 |
| Alignment | Cell Ranger 3.0.1 on a GRCh38 **pre-mRNA** reference (intronic reads counted, as needed for nuclei); 33,538 genes |
| Published analysis | Seurat 3; 169,496 nuclei after QC; 6 cell types; DE with a per-nucleus Wilcoxon test |

**Donor covariates** (from the compendium metadata in `data/meta/`): age, sex, post-mortem
interval (PMI, 5.5-61 h), APOE genotype and Braak stage. Two facts shape the analysis:

- **Age is confounded with condition**: controls are on average ~11 years older than AD donors
  (85.4 vs 74.6 years). Every model of noise includes age.
- With only Braak 1-2 vs 4-6 and no intermediate stages, the design supports an **AD vs control
  contrast**, not a model of progression along Braak stages.

**What the original paper found.** 2,190 differentially expressed genes, largely cell-type
specific; changes in angiogenesis and immune response in endothelial cells, myelination in
oligodendrocytes and synaptic signalling in neurons and astrocytes; an angiogenic endothelial
subpopulation induced in AD and fewer neuroprotective astrocyte and oligodendrocyte subclusters.
Their DE treats each nucleus as a replicate; this repository tests at the donor level instead
(see results).

**Input used here.** `Lau2020_sce.rds`, a SingleCellExperiment built from the 21 filtered GEO
matrices (179,392 nuclei x 33,538 genes, raw counts), with the donor metadata and the authors'
per-nucleus labels from the compendium (7 classes: Astro, Endo, ExN, InN, MG, OPC, Oligo; nuclei
absent from the authors' final object have no label).

---

## Pipeline

```
Lau2020_sce.rds (179,392 nuclei, 21 donors)
  01 QC ............................ 146,723 nuclei, 20 donors (AD6 excluded)
  02 doublets, unlabelled nuclei ... 128,392
  03 ambient RNA (decontX) ......... 127,943
  04 normalisation, HVGs, PCA / Harmony, UMAP, clusters
  05 markers, pseudobulk DE, differential abundance
  06 export to Python
  07 noise metrics (scallop, GCL, decibel distances)
  08 diagnostic: does scallop follow donors?
  09 statistical model of noise, AD vs control
  10 summary figures
  11 permutation, power, convergence, metric selection, influence and equivalence
  12 cross-dataset comparison (meta-analysis of step 09 effects)
```

---

## Repository layout

```
.
├── scripts/
│   ├── R/          analysis steps written in R (01-06, 09-12)
│   ├── python/     noise metrics and the scallop diagnostic (07, 08)
│   ├── lib/        helpers shared by the R scripts
│   └── pbs/        one cluster job wrapper per step
├── config/         paths and every analysis parameter
├── alba/           Alba's original scripts, kept unchanged as reference
├── docs/           detailed pipeline reference
├── envs/           fallback conda environment (not used by the pipeline)
├── data    ->      symlink to the input data (cluster only, not versioned)
└── results/        outputs (cluster only, not versioned)
```

### `scripts/R/`

**`01_qc.R`: nucleus quality control**
- *Goal*: remove low-quality nuclei and damaged libraries. Nuclei are outliers if they are more
  than 3 MADs from their donor's median (UMIs, detected genes, mitochondrial %), or fall below
  global floors (< 200 genes, > 5 % mitochondrial). Donors left with < 500 nuclei are excluded
  (removes AD6, median mitochondrial ~35 %).
- *Input*: `Lau2020_sce.rds`.
- *Output*: `objects/01_qc.rds`; `results/01_qc/`: discard reasons, thresholds and losses per
  donor, QC violin plots.
- *Packages*: SingleCellExperiment, scuttle, ggplot2.

**`02_doublets.R`: doublet detection**
- *Goal*: find doublets with scDblFinder on raw counts, donor by donor, before any ambient
  correction; then drop doublets and nuclei without the authors' label.
- *Input*: `objects/01_qc.rds`.
- *Output*: `objects/02_doublets.rds`; `results/02_doublets/`: doublets per donor, per cell type
  and by label status.
- *Packages*: scDblFinder, BiocParallel.

**`03_ambient.R`: ambient RNA correction**
- *Goal*: estimate and remove ambient RNA with decontX, donor by donor, guided by the authors'
  cell types; drop nuclei with contamination > 0.5 or < 100 corrected UMIs.
- *Input*: `objects/02_doublets.rds`.
- *Output*: `objects/03_ambient.rds` (raw and corrected counts); `results/03_ambient/`:
  contamination per donor and cell type.
- *Packages*: celda (decontX), Matrix, ggplot2.

**`04_embedding.R`: normalisation, feature selection and embeddings**
- *Goal*: deconvolution size factors (scran) on the corrected counts, 3,000 HVGs modelled within
  donor, and three embeddings compared on equal terms: plain PCA, donor-blocked PCA and Harmony.
  Each gets a UMAP, a Louvain clustering and metrics of donor mixing and cell-type preservation.
  Harmony is the embedding used downstream for visualisation and clusters.
- *Input*: `objects/03_ambient.rds`.
- *Output*: `objects/04_embedding.rds`; `results/04_embedding/`: embedding metrics, cluster
  tables, UMAPs.
- *Packages*: scran, scater, scuttle, bluster, harmony, BiocSingular, BiocNeighbors.

**`05_markers_de.R`: markers, differential expression and abundance**
- *Goal*: marker genes of the Harmony clusters; pseudobulk differential expression AD vs control
  per cell type (edgeR quasi-likelihood on summed decontX counts, adjusted for sex, age and PMI,
  with unadjusted and leave-donors-out sensitivity fits); differential abundance of cell types.
- *Input*: `objects/04_embedding.rds`.
- *Output*: `results/05_markers_de/`: marker table, DE table per cell type and model, DE summary,
  differential abundance.
- *Packages*: scran, scuttle, edgeR.

**`06_export_noise_input.R`: hand-over to Python**
- *Goal*: write the corrected counts and per-nucleus metadata in formats Python reads.
- *Input*: `objects/04_embedding.rds`.
- *Output*: `objects/noise_input/counts.h5` (10x HDF5) and `obs.csv`.
- *Packages*: DropletUtils.

**`09_noise_models.R`: statistical model of noise**
- *Goal*: test AD vs control for each noise metric and cell type with one value per donor:
  `metric ~ cell_type * condition + age + sex + PMI + depth + (1 | donor)`; contrasts with
  emmeans, FDR across cell types; an unadjusted model as sensitivity; collinearity check.
- *Input*: `results/07_noise/`.
- *Output*: `results/09_noise_models/`: model input table, contrasts, fixed effects, VIFs,
  residual plots, forest plot.
- *Packages*: lme4/lmerTest, emmeans, dplyr, ggplot2.

**`10_figures.R`: summary figures**
- *Goal*: four figures for the thesis: noise by cell type and condition, AD effects, the
  dependence of distances on sequencing depth, and agreement between metrics.
- *Input*: `results/07_noise/`, `results/09_noise_models/`.
- *Output*: `results/10_figures/` (PNG and PDF).
- *Packages*: ggplot2, dplyr, tidyr.

**`11_noise_inference.R`: permutation tests and power**
- *Goal*: (A) check the step-09 p-values with a permutation test that shuffles condition labels
  between donors (per cell type, plus a max-|t| family-wise version); (B) compute the power of
  the per-cell-type condition contrast and the minimum detectable effect (80 % power) for 5-200
  donors per group, analytically and by simulation with the variance components of each metric;
  (C) check that the mixed models converge and that their coefficients are stable across
  optimisers, including singular fits; (D) group redundant noise metrics by their donor-level
  correlation and check that the metrics of step 09 cover every group; (E) refit leaving out one
  donor at a time to find influential donors; (F) equivalence test (TOST): is the condition
  effect smaller than 0.5 or 1 SD?
- *Input*: `results/09_noise_models/model_input_donor_celltype.csv` (and `contrasts.csv`);
  `results/07_noise/` for section D.
- *Output*: `results/11_noise_inference/`: permutation p-values next to the parametric ones,
  power tables, MDE by number of donors and for the observed design, variance components,
  power curves.
- *Packages*: lme4/lmerTest, dplyr, ggplot2.

**`12_cross_dataset.R`: comparison across datasets**
- *Goal*: combine the AD-related effects of step 09 across datasets (Lau 2020, NPH) without
  merging nuclei: inverse-variance fixed-effect and DerSimonian-Laird random-effects
  meta-analysis per metric and cell type, with heterogeneity (Q, I²) and sign agreement. The
  sets of contrasts to combine are in `params.yml` (`meta`), one contrast per dataset.
- *Input*: `results/<dataset>/09_noise_models/contrasts.csv` of each dataset.
- *Output*: `results/cross_dataset/12_cross_dataset/`: effects per dataset, meta-analysis
  table, one forest plot per comparison set.
- *Packages*: dplyr, ggplot2.

### `scripts/python/`

**`07_noise_metrics.py`: transcriptional noise metrics**
- *Goal*: compute every noise metric that decibel offers and this dataset allows:
  - *scallop noise* (primary): instability of cluster membership, per donor x cell type, on
    subsamples of 200 nuclei;
  - *GCL*: global gene-gene coordination, per Harmony cluster x donor, on subsamples of 50 nuclei;
  - *decibel distances*: correlation, Euclidean and Manhattan distance of each nucleus to its
    donor x cell type profile, on all genes, invariant genes or the 500 most dispersed genes;
  - *pairwise distance* between random nuclei of the same donor x cell type.

  The distances are re-implemented with matrix operations and checked against decibel's own
  functions. Metrics needing spike-ins (ERCC) are not computable on 10x data.
- *Input*: `objects/noise_input/`.
- *Output*: `results/07_noise/`: metrics per nucleus, per donor x cell type and per cohort,
  metric correlations, donor-level plots.
- *Packages*: scanpy, anndata, decibel, scallop, joblib, numpy, pandas.

**`08_scallop_donor_diagnostic.py`: does scallop measure donors?**
- *Goal*: check whether, in decibel's original scallop design (one clustering per condition x
  cell type), nuclei cluster by donor. They do (4-6x more same-donor neighbours than expected),
  which is why step 07 computes scallop per donor.
- *Input*: `objects/noise_input/`, `results/07_noise/noise_per_nucleus.csv`.
- *Output*: `results/08_scallop_diagnostic/`: donor enrichment and donor-dominated clusters per
  subset and resolution.
- *Packages*: scanpy, scipy, pandas.

### `scripts/lib/`

`paths.R`: `load_paths()`, `load_params()` and `step_dir()`, so that no R script hardcodes a path
or a threshold.

### `scripts/pbs/`

One wrapper per step (`<step>.sh`) that activates the right conda environment and runs the
script on a compute node; `template.sh` is the skeleton for new steps.

### `config/`

- `paths.yml`: absolute paths of the input data and of `results/`.
- `params.yml`: every threshold and setting of the analysis, grouped by step (documented in
  `docs/pipeline_reference.md`).

### `alba/`

Alba's first version of the preprocessing and analysis (QC, decontX, scDblFinder, MNN, UMAP
diagnostics, Harmony), kept unchanged as reference. Its `README.md` lists each script.
`scripts/R/01-05` are the revised versions.

---

## Running

Everything runs on the Chiron cluster from the clone at `/ngs/mllorens/aruiz/alba_tfm`, one job
per step, in order:

```bash
export PATH=/opt/pbs/bin:$PATH
qsubmit.pl -q x86_64 -n <cores> --mem <GB> -s scripts/pbs/<step>.sh
```

Conda environments (already installed on the cluster): `tni-decontx` (steps 01, 03), `snrnaseq`
(02, 04, 05, 06), `tni-python` (07, 08; provides the patched decibel and scallop) and `tni-r`
(09-12).

---

## Main results

- **Preprocessing**: 127,943 high-quality nuclei from 20 donors (11 AD, 9 NC). Harmony mixes
  donors without splitting cell types. MNN, used in the first version, fragmented the UMAP into
  many small islands.
- **Differential expression**: at the donor level (pseudobulk), AD vs control gives almost no
  significant genes in any cell type, and cell-type proportions do not change.
- **Noise across cell types**: scallop and GCL agree. Neurons have the most stable identity and
  the most coordinated expression; oligodendrocytes and microglia have the least.
- **Noise in AD**: no metric differs between AD and control in any cell type after adjusting
  for age, sex, PMI and sequencing depth (all FDR > 0.7). With 20 donors only large effects
  (> ~1 SD) can be excluded.
- **Power** (step 11): with 9 vs 11 donors the minimum detectable effect per cell type at 80 %
  power is ~1.3 SD; detecting 0.5 SD needs ~64 donors per group. Permutation p-values: pending
  the run on the cluster.
- **Methodological findings**: decibel's distance metrics mostly track sequencing depth
  (rho ~ -0.9). Decibel's scallop design partly measures donor differences: computed per
  condition, nuclei cluster by donor and AD vs control compares two runs.
