# Pipeline reference

Detailed description of every step of the pipeline, written like the reference manual of a
package: for each script, what it does and in which order, every function it defines (arguments,
return value, behaviour), the parameters it reads and the files it writes. The overview, the data
description and the results are in the [README](../README.md).

Contents

1. [Conventions](#1-conventions)
2. [Configuration (`config/`)](#2-configuration)
3. [Shared helpers (`scripts/lib/paths.R`)](#3-shared-helpers)
4. [Step 01: quality control](#step-01-quality-control-scriptsr01_qcr)
5. [Step 02: doublets](#step-02-doublets-scriptsr02_doubletsr)
6. [Step 03: ambient RNA](#step-03-ambient-rna-scriptsr03_ambientr)
7. [Step 04: normalisation and embeddings](#step-04-normalisation-and-embeddings-scriptsr04_embeddingr)
8. [Step 05: markers, DE and abundance](#step-05-markers-de-and-abundance-scriptsr05_markers_der)
9. [Step 06: export to Python](#step-06-export-to-python-scriptsr06_export_noise_inputr)
10. [Step 07: noise metrics](#step-07-noise-metrics-scriptspython07_noise_metricspy)
11. [Step 08: scallop donor diagnostic](#step-08-scallop-donor-diagnostic-scriptspython08_scallop_donor_diagnosticpy)
12. [Step 09: statistical model](#step-09-statistical-model-scriptsr09_noise_modelsr)
13. [Step 10: figures](#step-10-figures-scriptsr10_figuresr)
14. [Step 11: permutation tests and power](#step-11-permutation-tests-and-power-scriptsr11_noise_inferencer)
15. [Step 12: comparison across datasets](#step-12-comparison-across-datasets-scriptsr12_cross_datasetr)
16. [Per-nucleus metadata columns](#14-per-nucleus-metadata-columns)

---

## 1. Conventions

**Execution.** Each script is one step, run as one cluster job through its wrapper in
`scripts/pbs/`. Steps communicate only through files: intermediate objects in
`results/objects/`, tables and figures in `results/<step>/`. A step never modifies the output of
an earlier one.

**Paths and parameters.** No script hardcodes a path or a threshold. R scripts call
`load_paths()` and `load_params()`; Python scripts read the same two YAML files.

**Two R environments.** Steps 01 and 03 run in `tni-decontx` (R 4.5, SingleCellExperiment 1.32);
steps 02, 04, 05 and 06 in `snrnaseq` (R 4.4, SingleCellExperiment 1.28). A SingleCellExperiment
saved by one version is not reliably read by the other, so objects 01-03 are plain lists of a
sparse count matrix and data frames. Step 04 builds the first SingleCellExperiment, and from then
on everything stays in `snrnaseq`.

**Units of replication.** Condition (AD or control) is a property of the donor. Every statistical
test uses one value per donor (or per donor x cell type), never nuclei as replicates.

**Reproducibility.** Every script sets `seed` from `params.yml` (1234). Parallel R code uses
`MulticoreParam(RNGseed = seed)`. Parallel Python code derives one seed per group from the group
name (`crc32(name) + seed`), so a result does not depend on the order in which workers finish.

---

## 2. Configuration

### `config/paths.yml`

| Key | Meaning |
|---|---|
| `project_root` | Clone of the repository on the cluster |
| `input_sce` | `Lau2020_sce.rds`, the input SingleCellExperiment |
| `donor_metadata` | Donor table (condition, Braak, CERAD, age, sex, PMI, APOE) |
| `cell_labels` | Authors' per-nucleus cell-type labels |
| `results_dir` | Root of all outputs |
| `objects_dir` | Intermediate objects (`results/objects/`) |

### `config/params.yml`

| Key | Value | Used in | Meaning |
|---|---|---|---|
| `seed` | 1234 | all | Random seed |
| `qc.nmads` | 3 | 01 | MADs from the donor median that make a nucleus an outlier |
| `qc.min_detected` | 200 | 01 | Global minimum of detected genes per nucleus |
| `qc.max_mito_percent` | 5 | 01 | Global maximum of mitochondrial % per nucleus |
| `qc.min_nuclei_per_donor` | 500 | 01 | Donors with fewer nuclei after QC are excluded |
| `ambient.max_contamination` | 0.5 | 03 | Maximum decontX contamination per nucleus |
| `ambient.min_decontx_counts` | 100 | 03 | Minimum corrected UMIs per nucleus |
| `genes.min_cells` | 3 | 04 | A gene is kept if detected in at least this many nuclei |
| `embedding.n_hvgs` | 3000 | 04 | Highly variable genes for the PCA |
| `embedding.n_pcs` | 25 | 04 | Principal components |
| `embedding.cluster_k` | 20 | 04 | Neighbours of the clustering graph |
| `embedding.mixing_k` | 30 | 04 | Neighbours used by the mixing metrics |
| `markers.embedding` | HARMONY | 05 | Embedding whose clusters get marker genes |
| `markers.top_n` | 10 | 05 | Markers reported per cluster |
| `de.min_cells_per_pseudobulk` | 10 | 05 | Minimum nuclei for a donor x cell type pseudobulk |
| `de.min_donors_per_group` | 3 | 05 | Minimum donors per condition to test a cell type |
| `de.covariates` | sex, age, pmi_h | 05 | Covariates of the adjusted DE model |
| `de.sensitivity_exclude_donors` | NC11, NC16 | 05 | Donors left out in the sensitivity fit |
| `de.fdr` | 0.05 | 05 | FDR threshold for counting significant genes |
| `noise.min_umi`, `noise.min_cells_umi` | 10, 5 | 07, 08 | Gene universe: >= 10 UMIs in >= 5 nuclei |
| `noise.min_cells_per_donor_celltype` | 50 | 07, 08 | Donor x cell type groups below this are dropped |
| `noise.n_hvgs` | 5000 | 07, 08 | HVGs for the scallop PCA and gene rankings |
| `noise.hernando_n_genes` | 500 | 07 | Most dispersed genes for `cor_dist_median` |
| `noise.pairwise_n_pairs` | 1000 | 07 | Random pairs per group for the pairwise distance |
| `noise.validation_nuclei` | 300 | 07 | Nuclei used to check the distances against decibel |
| `noise.n_cores` | 8 | 07 | Parallel workers |
| `noise.gcl.top_genes` | 2000 | 07 | Most expressed genes used by GCL |
| `noise.gcl.subsample_size` | 50 | 07 | Nuclei per GCL subsample (and minimum cohort size) |
| `noise.gcl.n_divisions` | 50 | 07 | Random gene splits inside each GCL computation |
| `noise.gcl.subsample_repeats` | 20 | 07 | GCL subsamples averaged per cohort |
| `noise.scallop.n_nuclei` | 200 | 07 | Nuclei per scallop subsample (and minimum group size) |
| `noise.scallop.n_repeats` | 5 | 07 | Scallop subsamples averaged per donor x cell type |
| `noise.scallop.resolutions` | 0.1-1.0 | 07, 08 | Leiden resolutions averaged by scallop |
| `noise.scallop.n_trials` | 30 | 07 | Re-clusterings per resolution |
| `noise.scallop.frac_cells` | 0.8 | 07 | Fraction of nuclei used in each re-clustering |
| `noise.scallop.min_nuclei` | 50 | 07, 08 | Minimum size of a subset in decibel's scallop design |
| `noise.scallop.min_genes` | 100 | 07, 08 | Nuclei with fewer detected genes are skipped by scallop |

---

## 3. Shared helpers

`scripts/lib/paths.R`, sourced by every R script.

### `load_paths(config = ".../config/paths.yml")`

Reads `paths.yml` and creates `results_dir` and `objects_dir` if they do not exist.

- **config**: path of the YAML file. The default is the absolute path on the cluster, because
  PBS jobs do not inherit environment variables.
- **Returns**: a named list with the keys of `paths.yml`.
- Stops with an explicit message if the file is missing, i.e. if the script is not run from the
  cluster clone.

### `load_params(config = ".../config/params.yml")`

- **Returns**: `params.yml` as a nested named list (`params$qc$nmads`, ...).

### `step_dir(paths, step)`

- **paths**: list returned by `load_paths()`.
- **step**: name of the step folder, e.g. `"01_qc"`.
- **Returns**: `results/<step>`, created if needed.

---

## Step 01: quality control (`scripts/R/01_qc.R`)

Removes low-quality nuclei and damaged libraries. Adapted from step (1) of
`alba/01_lau_preprocessing.R`.

- **Environment**: `tni-decontx`. Same SingleCellExperiment version that built the input.
- **Input**: `paths$input_sce`.
- **Parameters**: `qc.*`.

### Procedure

1. **Per-donor outliers.** `scuttle::isOutlier()` with `batch = donor` flags a nucleus when it is
   more than `qc.nmads` MADs from its donor's median:
   - total UMIs, on the log scale, lower tail;
   - detected genes, on the log scale, lower tail;
   - mitochondrial %, upper tail.

   The QC metrics (`sum`, `detected`, `subsets_mito_percent`) were computed when the input
   object was built; mitochondrial genes are those whose symbol starts with `MT-`.
2. **Global floors.** Fewer than `qc.min_detected` genes, or more than `qc.max_mito_percent`
   mitochondrial %. They catch donors whose whole distribution is poor: a per-donor MAD threshold
   alone would adapt to them.
3. **Per-donor table.** Nuclei lost per donor, and the loss among nuclei with and without the
   authors' label. Unlabelled nuclei losing more supports their later removal.
4. **Plots.** Violin plots per donor of UMIs, detected genes and mitochondrial %, with discarded
   nuclei in red.
5. **Donor rule.** Donors with fewer than `qc.min_nuclei_per_donor` nuclei after QC are excluded.
   In Lau 2020 this removes AD6, a damaged library with a median mitochondrial % near 35 %.
6. **Save.** Nuclei that pass, and genes with at least one count in them.

### Functions

#### `plot_metric(var, ylab, log_y)`

Violin plot of one QC metric per donor, split by condition, discarded nuclei drawn as red points.

- **var**: column of `cd` to plot (`"sum"`, `"detected"` or `"subsets_mito_percent"`).
- **ylab**: y-axis label.
- **log_y**: `TRUE` for a log10 y axis.
- **Returns**: a ggplot object.

### Outputs

| File | Content |
|---|---|
| `objects/01_qc.rds` | List: `counts` (dgCMatrix, genes x nuclei), `coldata`, `rowdata` (data frames) |
| `01_qc/qc_discard_reasons.csv` | Nuclei flagged by each criterion, total discarded and kept |
| `01_qc/qc_thresholds_per_donor.csv` | Thresholds applied to each donor (MAD and floors combined) |
| `01_qc/qc_per_donor.csv` | Nuclei before and after QC, fraction lost, fraction of unlabelled / labelled nuclei lost |
| `01_qc/qc_{sum,detected,mito}_per_donor.png` | QC violin plots |
| `01_qc/excluded_donors.txt` | Donors excluded by the donor rule |

---

## Step 02: doublets (`scripts/R/02_doublets.R`)

Detects doublets (two nuclei in one droplet) and keeps labelled singlets. Adapted from step (3)
of `alba/01_lau_preprocessing.R`.

- **Environment**: `snrnaseq`.
- **Input**: `objects/01_qc.rds`.

### Procedure

1. **scDblFinder** on the raw counts, with `samples = donor`, so each 10x library gets its own
   expected doublet rate. Run before ambient correction for two reasons:
   - a heterotypic doublet looks like a contaminated nucleus, so decontX would remove the very
     signal scDblFinder needs;
   - doublets would also bias decontX's cell-type profiles.

   It is run on every nucleus that passed QC, labelled or not, because the expected doublet rate
   grows with the number of nuclei loaded.
2. **Keep labelled singlets.** Doublets are removed, and so are nuclei absent from the authors'
   annotation. Every later analysis is per cell type, and 53 % of those unlabelled nuclei are
   doublets.

### Outputs

| File | Content |
|---|---|
| `objects/02_doublets.rds` | Same list structure as step 01; `coldata` gains `scDblFinder_class`, `scDblFinder_score` |
| `02_doublets/doublets_per_donor.csv` | Doublets and singlets per donor, doublet fraction |
| `02_doublets/doublets_by_label_status.csv` | Doublets among labelled and unlabelled nuclei |
| `02_doublets/doublets_by_celltype.csv` | Doublets per authors' cell type |

---

## Step 03: ambient RNA (`scripts/R/03_ambient.R`)

Removes counts that come from free RNA in the nuclei suspension rather than from the nucleus
itself. Adapted from step (2) of `alba/01_lau_preprocessing.R`.

- **Environment**: `tni-decontx` (celda 1.26).
- **Input**: `objects/02_doublets.rds`.
- **Parameters**: `ambient.*`.

### Procedure

1. **decontX donor by donor.** Each donor is one library with its own ambient profile. The call
   is `celda::decontX(counts, z = authors' cell type)`. With `z` given, decontX learns each
   cell type's expression profile from the labels instead of estimating its own clusters, which
   is more stable. The corrected counts are rounded to integers. Running donor by donor is
   equivalent to `decontX(batch = donor)` and keeps one donor in memory at a time.
2. **Contamination plots** per donor and per cell type.
3. **Filter.** Nuclei with contamination above `ambient.max_contamination` or with fewer than
   `ambient.min_decontx_counts` corrected UMIs are removed. No donor is excluded here.

### Outputs

| File | Content |
|---|---|
| `objects/03_ambient.rds` | List: `counts` (raw), `decontx` (corrected, integer), `coldata`, `rowdata`; `coldata` gains `decontX_contamination`, `decontX_sum`, `ambient_discard` |
| `03_ambient/ambient_per_donor.csv` | Nuclei in and kept, fraction lost, median contamination per donor |
| `03_ambient/contamination_per_{donor,celltype}.png` | Contamination distributions |

---

## Step 04: normalisation and embeddings (`scripts/R/04_embedding.R`)

Builds the analysis object and compares three ways of embedding the nuclei. Adapted from
`alba/01_lau_preprocessing.R` steps (4)-(5), `alba/02_lau_analysis.R` steps (1)-(5),
`alba/03_lau_diagnostico_umap.R` and `alba/04_lau_harmony.R`.

- **Environment**: `snrnaseq` (scran 1.34, scater 1.34, bluster 1.16, harmony 2.0.5).
- **Input**: `objects/03_ambient.rds`.
- **Parameters**: `genes.*`, `embedding.*`.

### Procedure

1. **Build the SingleCellExperiment.** Assays `counts` (raw) and `decontXcounts`; `celltype` is
   a copy of the authors' label.
2. **Gene filter.** Genes detected in at least `genes.min_cells` nuclei of the corrected counts.
3. **Normalisation.** `scran::calculateSumFactors()` on the decontX counts, with pools formed
   inside each authors' cell type: deconvolution size factors (Lun et al. 2016), robust to the
   many zeros of single-nucleus data. Then `scuttle::logNormCounts()` gives
   log2(count / size factor + 1) in `logcounts`.
4. **HVGs.** `scran::modelGeneVar(block = donor)` models the mean-variance trend within each
   donor, so donor differences do not count as biological variability. The top
   `embedding.n_hvgs` genes by biological variance are kept (`rowData$is_hvg`).
5. **Three embeddings**, each with `embedding.n_pcs` dimensions:
   - `PCA`: `scater::runPCA()` on the HVGs, no correction.
   - `PCA_DONOR`: donor-blocked PCA.
     - The rotation is learnt on the residuals after removing each donor's mean, with rows
       weighted by 1/sqrt(nuclei of the donor) so that large donors do not dominate.
     - The scores are the projection of the globally centred data, not of the residuals. A
       donor's mean depends on its cell-type composition, so projecting residuals would shift
       whole donors.
     - Same scheme as `batchelor::multiBatchPCA` and `scrapper::runPca(block =)`.
   - `HARMONY`: `harmony::RunHarmony()` on `PCA`, correcting by donor.
6. **UMAP and clustering** of each embedding with identical parameters:
   `scater::runUMAP()`, and Louvain on an SNN graph with `embedding.cluster_k` neighbours
   (`bluster::clusterRows(NNGraphParam)`). Results go to `UMAP_<E>` and `cluster_<E>`.
7. **Metrics per embedding**, computed in the embedding itself, not on the UMAP:
   - ARI between clusters and authors' labels; cluster purity; clusters dominated by one donor
     (> 70 %); clusters with < 500 nuclei;
   - `celltype_knn`: fraction of the `embedding.mixing_k` nearest neighbours with the same cell
     type (biology preserved, higher is better);
   - `donor_enrich`: observed fraction of same-donor neighbours divided by that donor's share of
     the nucleus' cell type (1 = donors fully mixed);
   - `r2_donor_within_type`: see `r2_within_type()`.
8. **Figures**: UMAPs coloured by cell type, donor, condition and cluster. Nuclei are drawn in
   random order so the last donors do not hide the others.
9. **Save** the object.

Every corrected space is used only for visualisation and clustering. Each donor is either AD or
control, so a correction by donor also removes part of the disease signal. Markers, DE and
noise use uncorrected expression.

### Functions

#### `r2_within_type(emb, dims = 1:5, max_cells = 5000)`

How much of an embedding's variation is explained by donor, measured inside each cell type so
that differences in cell-type composition between donors do not inflate it.

- **emb**: matrix, nuclei x dimensions.
- **dims**: dimensions evaluated.
- **max_cells**: nuclei sampled per cell type, for speed.
- **Returns**: named vector, one value per cell type. Each value is the mean over `dims` of the
  R² of `lm(dimension ~ donor)`. Donor is nested in condition, so part of this R² is disease
  signal.

### Outputs

| File | Content |
|---|---|
| `objects/04_embedding.rds` | SingleCellExperiment: assays `counts`, `decontXcounts`, `logcounts`; reducedDims `PCA`, `PCA_DONOR`, `HARMONY`, `UMAP_*`; colData `cluster_PCA`, `cluster_PCA_DONOR`, `cluster_HARMONY`; rowData `is_hvg` |
| `04_embedding/hvgs.csv` | HVGs with mean, total, technical and biological variance |
| `04_embedding/pca_variance.csv` | Variance explained per PC |
| `04_embedding/embedding_metrics.csv` | One row per embedding, metrics of point 7 |
| `04_embedding/embedding_metrics_per_celltype.csv` | The same per cell type |
| `04_embedding/clusters_<E>.csv` | Per cluster: size, majority type, purity, donors, max donor fraction, AD fraction, median QC metrics, contamination and doublet score |
| `04_embedding/ari_between_embeddings.csv` | Agreement between the three clusterings |
| `04_embedding/UMAP_<E>_*.png` | UMAPs |
| `04_embedding/nuclei_per_donor_final.csv` | Final nuclei per donor |

---

## Step 05: markers, DE and abundance (`scripts/R/05_markers_de.R`)

Marker genes of the clusters, differential expression AD vs control per cell type, and
differential abundance of cell types. Adapted from steps (6)-(7) of `alba/02_lau_analysis.R`.

- **Environment**: `snrnaseq` (scran, scuttle, edgeR 4.4).
- **Input**: `objects/04_embedding.rds`.
- **Parameters**: `markers.*`, `de.*`.

### Procedure

1. **Markers.** `scran::scoreMarkers(groups = cluster_<markers.embedding>, block = donor)` on
   the uncorrected logcounts. Each cluster is compared with the others within each donor, and
   genes are ranked by mean AUC.
2. **Pseudobulk.** `scuttle::aggregateAcrossCells()` sums the decontX counts per donor x cell
   type. Using corrected counts keeps ambient RNA out of the DE (for example, neuronal genes
   appearing in glia).
3. **DE per cell type** with `fit_de()`, in three variants:
   - `adjusted`: `~ sex + age + pmi_h + condition`;
   - `unadjusted`: `~ condition`;
   - `adjusted_no_excluded`: adjusted, without `de.sensitivity_exclude_donors`.

   Pseudobulks with fewer than `de.min_cells_per_pseudobulk` nuclei are dropped. A cell type is
   tested only with at least `de.min_donors_per_group` donors per condition.
4. **Variant comparison** with `compare_variant()`.
5. **Differential abundance** with `fit_da()`, adjusted and unadjusted.

### Functions

#### `fit_de(counts, info, covariates)`

edgeR quasi-likelihood test of AD vs control for one cell type.

- **counts**: genes x donors matrix of summed counts.
- **info**: one row per donor: `condition`, `sex`, `age`, `pmi_h`.
- **covariates**: covariates added before `condition` (`character(0)` for the unadjusted model).
- **Returns**: `topTags` table for the coefficient `conditionAD`, with `logFC` (log2, AD
  relative to control), `logCPM`, `F`, `PValue`, `FDR` and `symbol`. Returns `NULL` if the
  design is not of full rank or leaves fewer than 2 residual degrees of freedom.
- **Steps**:
  1. control is the reference level and age and PMI are standardised;
  2. `filterByExpr(design)` drops lowly expressed genes;
  3. `normLibSizes()` computes TMM factors;
  4. `estimateDisp()` estimates dispersions;
  5. `glmQLFit(robust = TRUE)` and `glmQLFTest()` fit and test the model.

#### `compare_variant(t, other)`

How much a sensitivity variant changes the result of the adjusted model in cell type `t`.

- **t**: cell type.
- **other**: `"unadjusted"` or `"adjusted_no_excluded"`.
- **Returns**: one-row data frame with the number of shared genes, the correlation of logFC
  between the two fits, the significant genes of the adjusted fit and the fraction of them that
  stay significant. Returns `NULL` if either fit is missing.

#### `fit_da(covariates)`

Differential abundance: are the proportions of cell types different in AD? Uses nuclei per cell
type and donor as counts, an edgeR quasi-likelihood model without abundance trend (OSCA,
"Differential abundance"), and library size = total nuclei of the donor. Proportions are
compositional: a change in one type shifts the others.

- **covariates**: as in `fit_de()`.
- **Returns**: `topTags` table, one row per cell type.

### Outputs

| File | Content |
|---|---|
| `05_markers_de/markers_top_<E>.csv` | Per cluster: majority cell type, size, top markers |
| `05_markers_de/pseudobulk_ncells.csv` | Nuclei in each donor x cell type pseudobulk |
| `05_markers_de/DE_<celltype>_<variant>.csv` | Full DE table |
| `05_markers_de/DE_summary.csv` | Per cell type and variant: donors, genes tested, significant, up, down |
| `05_markers_de/DE_variant_comparison.csv` | Output of `compare_variant()` |
| `05_markers_de/DA_{adjusted,unadjusted}.csv` | Differential abundance |

---

## Step 06: export to Python (`scripts/R/06_export_noise_input.R`)

decibel and scallop are Python packages, so the corrected counts and the metadata are written in
formats that scanpy reads.

- **Environment**: `snrnaseq` (DropletUtils).
- **Input**: `objects/04_embedding.rds`.

### Outputs

| File | Content |
|---|---|
| `objects/noise_input/counts.h5` | decontX counts, 10x HDF5 v3 format (`DropletUtils::write10xCounts`), Ensembl IDs and symbols |
| `objects/noise_input/obs.csv` | One row per nucleus: `cell_id`, `donor`, `condition`, `celltype`, `cluster` (Harmony cluster, `C<n>`), `sex`, `age`, `pmi_h`, `braak`, `apoe`, `sum`, `detected`, `mito_percent`, `decontX_contamination`, `scDblFinder_score` |

Raw counts are exported, not logcounts, because step 07 applies its own normalisation.

---

## Step 07: noise metrics (`scripts/python/07_noise_metrics.py`)

Computes every transcriptional noise metric offered by decibel
(github.com/colomemaria/decibel) that this dataset allows, plus scallop
(github.com/cellgeni/scallop) and GCL (Amit et al. 2022). It is a simplified version of
`decibel_noise.py` and `gcl_subcluster.py` from `transcriptional_noise_integrated` and uses the
same patched packages.

- **Environment**: `tni-python` (scanpy 1.11, anndata 0.12, decibel 0.1.0+local, scallop 1.3.0,
  joblib).
- **Input**: `objects/noise_input/`.
- **Parameters**: `noise.*`.

### The metrics

| Metric | Level | Higher means | What it measures |
|---|---|---|---|
| `scallop_noise` | donor x cell type | more noise | 1 - frequency with which a nucleus keeps its cluster when the clustering is repeated on random subsets. **Primary metric** |
| `gcl` | Harmony cluster x donor | **less** noise | Global Coordination Level: distance correlation between the nucleus-nucleus distances computed on two random halves of the genes |
| `cor_dist`, `euc_dist`, `man_dist` | nucleus | more noise | Correlation, Euclidean, Manhattan distance to the mean profile of the nucleus' donor x cell type, all genes |
| `cor_dist_invar`, `euc_dist_invar`, `man_dist_invar` | nucleus | more noise | The same on invariant genes (Enge et al. 2017) |
| `cor_dist_median` | nucleus | more noise | Correlation distance to the median profile of the donor x cell type, on the 500 most dispersed genes |
| `pairwise_euc_mean` | donor x cell type | more noise | Mean Euclidean distance between random pairs of nuclei |
| `scallop_noise_decibel` | nucleus | — | Scallop with decibel's design; kept only for comparison (see step 08) |

Not computed: `enge_transcriptional_noise` needs ERCC spike-ins, which 10x does not have.
`enge_euclidean_dist` is a distance to the mean of the whole tissue: with seven cell types it
measures identity, not noise.

### Procedure

0. **Setup**: paths, parameters, seed.
1. **Data.** `scanpy.read_10x_h5()`; Ensembl IDs become `var_names` and symbols go to
   `var["symbol"]`; `obs` is read from `obs.csv`; `cell_type` is created because decibel expects
   that column name.
2. **Nuclei and genes**, shared by every metric:
   - drop donor x cell type groups with fewer than `noise.min_cells_per_donor_celltype` nuclei;
   - keep genes with at least `noise.min_umi` UMIs in at least `noise.min_cells_umi` nuclei,
     without mitochondrial, ribosomal or haemoglobin genes (3,526 genes in Lau 2020, which has
     low depth per nucleus);
   - normalise with `normalize_total(1e4)` + `log1p` (natural log). Raw counts stay in
     `layers["counts"]`;
   - compute HVGs with `highly_variable_genes(batch_key = "donor")`. They give `var["means"]`
     and `var["dispersions_norm"]`, which decibel uses to rank genes.
3. **Distances.**
   1. *Check against decibel.* On `noise.validation_nuclei` nuclei of the four largest groups
      and 2,000 genes, our functions are compared with `decibel.distance_to_celltype_mean` and
      `decibel.distance_to_celltype_mean_invariant`. The script stops if they disagree; the
      observed difference is about 1e-14. `decibel.hernando_herraez` cannot run with current
      scipy (it passes 2-D vectors), so `cor_dist_median` is logged as not cross-checked.
   2. *All nuclei*: `distance_metrics()`.
4. **Pairwise distance.** For each donor x cell type, `noise.pairwise_n_pairs` random pairs of
   different nuclei, and their mean and median Euclidean distance. Like
   `decibel.pairwise_euclidean_sample`, but per donor instead of pooling donors.
5. **GCL** per Harmony cluster x donor cohort with at least `subsample_size` nuclei. Clusters are
   used because mixing subtypes inside a cohort raises GCL without more coordination. Genes: the
   `top_genes` most expressed. Each cohort is run by `cohort_gcl()`, in parallel.
6. **Scallop.**
   1. *Primary*: `donor_scallop()` on every donor x cell type group with at least
      `scallop.n_nuclei` nuclei that have `scallop.min_genes` genes, in parallel.
   2. *Reference*: decibel's design, one `scallop_score()` per condition x cell type subset with
      more than `scallop.min_nuclei` nuclei.
7. **Output**:
   - tables of every metric;
   - Spearman correlations between the per-nucleus metrics and with depth;
   - donor-level plots: one point per donor, the donor being the replicate;
   - a GCL quality plot: GCL against cohort size, which should be flat after subsampling.

### Functions

#### `log(msg: str) -> None`

Prints a time-stamped progress line, flushed immediately so it appears in the job log.

#### `correlation_distance(X: np.ndarray, ref: np.ndarray) -> np.ndarray`

1 − Pearson correlation between every row of `X` and the vector `ref`. It is the quantity that
`scipy.spatial.distance.correlation` returns for one pair, computed for all rows at once.

- **X**: nuclei x genes.
- **ref**: reference profile, length = genes.
- **Returns**: vector, one distance per nucleus, between 0 (identical shape) and 2.

#### `invariant_genes(a: AnnData) -> list[str]`

The "invariant" genes of Enge et al. (2017), selected exactly as `decibel.get_bins` and
`decibel.get_least_variable`:

1. genes are sorted by mean expression (`var["means"]`) and split into 10 equal bins;
2. the first and last bins (most and least expressed) are dropped;
3. in each remaining bin, the 10 % of genes with the lowest coefficient of variation (sd / mean,
   computed on `a.X`) are kept.

- **a**: AnnData with `var["means"]` and log-normalised `X`.
- **Returns**: list of gene IDs (about 8 % of the genes).

#### `distance_metrics(a: AnnData, batch: str = "donor") -> pd.DataFrame`

All per-nucleus distance metrics.

- **a**: AnnData with `obs[batch]`, `obs["cell_type"]`, `var["means"]`, `var["dispersions_norm"]`.
- **batch**: column defining the donor.
- **Returns**: data frame indexed by nucleus with `cor_dist`, `euc_dist`, `man_dist`,
  `cor_dist_invar`, `euc_dist_invar`, `man_dist_invar`, `cor_dist_median`.
- **How it works**:
  1. selects the invariant genes and the `hernando_n_genes` most dispersed genes once;
  2. for each donor x cell type group, densifies only that group (nuclei x genes) and computes
     its mean (or median) profile;
  3. computes each distance from every nucleus to that profile, on all genes, the invariant
     genes or the dispersed genes.

  The reference is the group of the nucleus' own donor, so differences between donors do not
  enter the distance.

#### `cohort_gcl(Xc: np.ndarray, cohort_seed: int) -> tuple[float, float]`

GCL of one cluster x donor cohort.

- **Xc**: the cohort's nuclei x top genes, dense. Only this small matrix is sent to a parallel
  worker.
- **cohort_seed**: seed derived from the cohort name.
- **Returns**: `(mean, sd)` of GCL over `subsample_repeats` subsamples.
- **How it works**: draws `subsample_size` nuclei without replacement and calls
  `decibel.gcl(num_divisions = n_divisions)`. That function splits the genes at random into two
  halves, builds the double-centred Euclidean distance matrix of the nuclei with each half, and
  returns their distance correlation (Székely); this is repeated for `n_divisions` splits. The
  subsampling is needed because distance correlation depends on the number of observations;
  with a fixed number, cohorts of different sizes are comparable.

#### `scallop_score(sub: AnnData) -> pd.Series`

Scallop noise of each nucleus of a set of nuclei. The set is clustered on its own:

1. removes genes detected in fewer than 3 nuclei, runs a PCA on the HVGs and builds a
   15-neighbour graph (`scanpy`);
2. creates a `scallop.Scallop` object; for each resolution in `scallop.resolutions`,
   `scallop.tl.getScore(score_type = "freq")` runs a reference Leiden clustering of all nuclei;
3. then, `n_trials` times, clusters a random `frac_cells` of them and records how often each
   nucleus falls with its reference cluster (membership, 0 to 1);
4. averages the membership over resolutions.

- **sub**: AnnData of the nuclei to score (log-normalised, `var["highly_variable"]`). It is
  modified in place, so callers pass a copy.
- **Returns**: Series indexed by nucleus, 1 − mean membership: 0 = always in its cluster,
  high = unstable identity.

#### `donor_scallop(group: AnnData, group_seed: int) -> dict`

Primary scallop metric of one donor x cell type.

- **group**: all nuclei of the donor x cell type (at least `scallop.n_nuclei`).
- **group_seed**: seed derived from the group name.
- **Returns**: `{"scallop_noise": mean, "scallop_noise_sd": sd}` over `scallop.n_repeats`
  subsamples. Each subsample has `scallop.n_nuclei` nuclei and contributes the mean of
  `scallop_score()` over them.
- **Why per donor**: clustered alone, a donor cannot form donor-specific clusters, so no batch
  correction is needed, and each donor is an independent replicate. The fixed subsample size
  makes donors with different numbers of nuclei comparable (in the results, correlation with
  group size -0.12; spread between subsamples ~0.01 against ~0.1 between donors).

#### `donor_plot(df, value, path, ylabel) -> None`

Strip plot of a donor-level metric: one point per donor, by cell type and condition, with the
median as a horizontal bar.

- **df**: one row per donor x cell type with `cell_type`, `condition` and the metric.
- **value**: metric column.
- **path**: PNG file.
- **ylabel**: y-axis label.

### Outputs

| File | Content |
|---|---|
| `07_noise/noise_per_nucleus.csv` | One row per nucleus: metadata, QC metrics, every per-nucleus metric |
| `07_noise/scallop_per_donor_celltype.csv` | `donor`, `cell_type`, `n_nuclei_available`, `scallop_noise`, `scallop_noise_sd`, donor covariates |
| `07_noise/gcl_per_cohort.csv` | `cluster`, `donor`, `cell_type` (majority), `n_nuclei_available`, `n_nuclei_used`, `gcl`, `gcl_sd`, donor covariates |
| `07_noise/pairwise_per_donor_celltype.csv` | `donor`, `cell_type`, `n_nuclei`, `n_pairs`, `pairwise_euc_mean`, `pairwise_euc_median`, donor covariates |
| `07_noise/noise_donor_medians.csv` | Donor x cell type medians of the per-nucleus metrics |
| `07_noise/metric_correlations_spearman.csv` | Spearman correlations between per-nucleus metrics, UMIs and genes |
| `07_noise/donor_<metric>.png` | Donor-level plots |
| `07_noise/gcl_vs_cohort_size.png` | GCL quality check |

---

## Step 08: scallop donor diagnostic (`scripts/python/08_scallop_donor_diagnostic.py`)

Tests whether decibel's scallop design measures donors instead of cell identity. In that design
one clustering is made per condition x cell type, on an uncorrected graph. If donors separate in
that graph, Leiden makes single-donor clusters, which are very stable and give their nuclei low
noise.

- **Environment**: `tni-python`.
- **Input**: `objects/noise_input/`, `07_noise/noise_per_nucleus.csv`.

### Procedure

1. Same nuclei, genes and normalisation as step 07.
2. For each condition x cell type subset, rebuild decibel's graph and measure:
   1. **kNN donor enrichment**: fraction of a nucleus' neighbours from its own donor divided by
      the donor's share of the subset (1 = mixed);
   2. for each resolution, the Leiden clusters and the fraction of nuclei in **donor-dominated
      clusters** (> 50 % one donor). This Leiden uses the same graph and resolution as scallop's
      internal reference clustering, so it is a close approximation of it;
   3. `scallop_noise_decibel` in donor-dominated vs mixed clusters (Mann-Whitney), and, per
      donor, the Spearman correlation between its share of nuclei in such clusters and its median
      scallop noise.
3. Output and an overview averaged over resolutions.

**Result.** Donor enrichment was 4-6.6 in every subset. In glia, 50-75 % of nuclei fell in
single-donor clusters, which had much lower scallop noise (for example OPC 0.01 vs 0.16). A Harmony
graph within each subset removed the donor structure (enrichment ~1). It still left a second
problem: all donors of a condition share one clustering, so AD vs control compares two runs.
Hence the per-donor design of step 07.

### Outputs

| File | Content |
|---|---|
| `08_scallop_diagnostic/scallop_donor_summary.csv` | Per subset and resolution: enrichment, clusters, donor-dominated clusters, scallop in dominated vs mixed clusters, p, rho |
| `08_scallop_diagnostic/scallop_reference_clusters.csv` | Every reference cluster: size, top donor, max donor fraction, median scallop |
| `08_scallop_diagnostic/scallop_donor_dominance_per_donor.csv` | Per donor: share of nuclei in donor-dominated clusters, median scallop |
| `08_scallop_diagnostic/scallop_donor_overview.csv` | Summary per subset |

---

## Step 09: statistical model (`scripts/R/09_noise_models.R`)

Tests AD vs control for each noise metric and cell type.

- **Environment**: `tni-r` (lme4 1.1-38, lmerTest 3.2-1, emmeans 2.0.3).
- **Input**: `results/07_noise/`.

### Model

One linear mixed model per metric, all cell types together, one row per donor x cell type:

```
value ~ cell_type * condition + age + sex + pmi + depth + (1 | donor)
```

| Term | Why |
|---|---|
| `cell_type * condition` | The AD effect is estimated inside each cell type |
| `age`, `sex`, `pmi` | Donor covariates, standardised. Controls are ~11 years older than AD donors |
| `depth` | Median log UMIs per nucleus of the donor x cell type, centred within cell type. The distances follow depth with rho ~ -0.9 |
| `(1 \| donor)` | Each donor contributes several cell types |

The AD − control contrast in each cell type comes from `emmeans` (Satterthwaite degrees of
freedom), with Benjamini-Hochberg FDR across the six cell types within each metric. The effect is
also reported in units of the within-cell-type standard deviation of the metric, so that metrics
can be compared. A model without covariates is fitted as sensitivity.

Metrics modelled: `scallop_noise`; `gcl` (median of the donor's clusters of that cell type);
`cor_dist` as representative of the distance family (correlations 0.90-0.98 between its
members); and `man_dist`, which behaves differently. Endo is excluded for lack of donors.

### Procedure

1. **Model table.** Per donor x cell type: medians of `cor_dist`, `man_dist` and log UMIs from
   the per-nucleus file, joined to scallop, GCL and donor covariates.
2. **Collinearity.** VIF = 1 / (1 − R²) of each of condition, age, sex and PMI regressed on the
   others, one row per donor. A VIF > 5 would mean an effect is hard to separate from the
   others; observed 1.06-1.39.
3. **Models**: `fit_metric()` for each metric and model (`adjusted`, `unadjusted`), then FDR.
4. **Forest plot** of the contrasts.

### Functions

#### `fit_metric(metric, model)`

- **metric**: column of the model table.
- **model**: `"adjusted"` or `"unadjusted"` (formulas in the list `formulas`).
- **Returns**: a list with:
  - `contrasts`: per cell type, the AD − control estimate with its 95 % CI and p-value, the
    same in SD units, and the number of donors per condition;
  - `coefs`: fixed effects other than cell type;
  - `singular`: `TRUE` if the donor variance was estimated as zero.
- Also writes the residual plots (residuals against fitted values, normal Q-Q) used to check
  the model's assumptions.

### Outputs

| File | Content |
|---|---|
| `09_noise_models/model_input_donor_celltype.csv` | Table the models are fitted on |
| `09_noise_models/vif_donor_covariates.csv` | VIFs |
| `09_noise_models/contrasts_AD_vs_Ctrl.csv` | Contrasts, CIs, p, FDR, effects in SD |
| `09_noise_models/fixed_effects.csv` | Covariate coefficients |
| `09_noise_models/singular_fits.csv` | Singular fits |
| `09_noise_models/residuals_<metric>_<model>.png` | Residual diagnostics |
| `09_noise_models/forest_AD_vs_Ctrl.png` | Contrasts of both models |

---

## Step 10: figures (`scripts/R/10_figures.R`)

- **Environment**: `tni-r` (ggplot2).
- **Input**: `results/07_noise/`, `results/09_noise_models/`.
- **Colours**: control blue `#2a78d6`, AD orange `#eb6834` (checked for colour-blind
  separation); diverging blue-grey-red for correlations.

| Figure | Content |
|---|---|
| `fig1_noise_by_celltype` | Scallop and GCL by cell type (neurons, then glia) and condition: violin with a boxplot (median, interquartile range) and one point per donor |
| `fig2_ad_effects` | AD − control effect of the adjusted model, in SD units with 95 % CI, per metric and cell type |
| `fig3_depth` | Correlation distance against median UMIs per nucleus, one panel per cell type |
| `fig4_metric_agreement` | Spearman correlation between metrics and UMIs, computed between donors within each cell type and averaged over cell types |

### Functions

#### `save_fig(p, name, width, height)`

Saves the ggplot `p` as `results/10_figures/<name>.png` (300 dpi) and `.pdf`. `width` and `height`
are in inches.

---

## Step 11: permutation tests and power (`scripts/R/11_noise_inference.R`)

Six follow-up checks on the table of step 09.

- **Environment**: `tni-r` (lme4, lmerTest).
- **Input**: `09_noise_models/model_input_donor_celltype.csv`; `07_noise/noise_per_nucleus.csv`
  and `pairwise_per_donor_celltype.csv` (section D); `09_noise_models/contrasts.csv` if present, to put parametric and permutation p-values side by side.
- **Parameters**: block `inference` of `config/params.yml`.
- **Sources**: Zimmerman et al. 2021 ([doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1))
  and Squair et al. 2021 ([doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)),
  donor as replicate; Phipson and Smyth 2010 ([doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)),
  permutation p-values; Westfall and Young 1993 (*Resampling-Based Multiple Testing*, Wiley),
  max-|t| adjustment; Schuirmann 1987 ([doi:10.1007/BF01068419](https://doi.org/10.1007/BF01068419))
  and Lakens 2017 ([doi:10.1177/1948550617697177](https://doi.org/10.1177/1948550617697177)), TOST;
  Kuznetsova et al. 2017 ([doi:10.18637/jss.v082.i13](https://doi.org/10.18637/jss.v082.i13)),
  lmerTest.

### (A) Permutation test

With ~20 donors the Satterthwaite p-values rest on normality of a few donor-level values. The
permutation test does not: condition labels are shuffled **between donors** (each donor keeps
its cell types, covariates and depth), the adjusted model of step 09 is refitted and the
condition t statistic of each cell type is stored. The model uses the nested form
`cell_type + cell_type:condition`, whose coefficients equal the emmeans contrasts of step 09.

- `p_perm` = (1 + #{|t_perm| >= |t_obs|}) / (1 + n_perm), per cell type, so it is never zero
  (Phipson and Smyth 2010); `fdr_perm` = BH.
- `p_perm_fwer` = same with the maximum |t| across cell types of each shuffle
  (Westfall-Young single step): family-wise error control across cell types.
- The same shuffles serve all metrics. Shuffles leaving a cell type without one condition are
  dropped (`n_valid_permutations`).
- Caveat: a shuffle breaks the real age-condition association, so the null is "no condition
  effect and no confounding". With VIFs of 1.1-1.4 this has little weight.

### (B) Power

The condition effect inside one cell type is a between-donor comparison. Its variance is
(sigma²_donor + sigma²_residual) x (1/n1 + 1/n2): the random intercept does not reduce it, so
power depends on donors per group and the effect in within-cell-type SD units, not on the
metric.

- **Analytic**: `power.t.test`, two-sample, alpha nominal and Bonferroni over cell types (a
  conservative bound for BH).
- **Simulated**: for each metric, donor share of variance (ICC) from the adjusted fit on the
  real data; data generated with that ICC, an effect in one cell type, and fitted with
  `y ~ cell_type + cell_type:condition + (1 | donor)` (lmerTest, Satterthwaite). Checks that
  the mixed model matches the analytic curve.
- **MDE**: smallest effect with `target_power` (0.8), by donors per group and for the observed
  design of each metric x cell type x condition vs the reference (harmonic mean of the two
  group sizes).

### (C) Convergence and stability of the fixed effects

A mixed model is fitted iteratively. If the optimiser stops early (convergence warning) or the
donor variance is estimated as zero (singular fit), the fixed effects (beta) may be unstable.
For each metric, `check_convergence()` refits the adjusted model with four lme4 optimisers
(`bobyqa`, `Nelder_Mead`, `nlminbwrap`, `nloptwrap`; the core of `lme4::allFit`) and records:

- `converged`, `convergence_messages`: lme4 warnings of the default fit;
- `singular`, `donor_sd`, `residual_sd`: variance components; a singular fit has `donor_sd` ~ 0;
- `max_beta_spread`: largest range of a condition coefficient across optimisers (should be ~0);
- `max_diff_vs_ols`: largest difference from the same model fitted by ordinary least squares
  without the donor term. A singular mixed model reduces to it, so for singular fits the
  difference should be ~0 and the OLS result is the one to report.

### (D) Metric selection

Step 07 computes about ten noise metrics; step 09 models four. This section makes that choice
explicit and checkable:

1. One value per donor × cell type for every metric (median over nuclei for the distances,
   plus scallop, GCL and the pairwise distance) and the median UMIs.
2. Spearman correlation between donors **inside each cell type** (cell types with at least
   2 × `de$min_donors_per_group` donors), so that differences between cell types do not inflate
   it; averaged over cell types with Fisher's z.
3. Hierarchical clustering (complete linkage) on 1 − |rho|, cut at
   |rho| ≥ `inference$redundancy_rho` (0.9): metrics in one group carry the same information.
4. Suggested representative per group: the metric least correlated with UMIs (least driven by
   sequencing depth). `group_covered_by_step09` says whether one of the step-09 metrics is in
   the group; a group without one is information the model does not see.

### (E) Influence of each donor (leave one out)

With ~20 donors a single atypical donor (for example one with very low depth) can drive a
condition effect. The adjusted model is refitted leaving out one donor at a time
(`condition_effects()`, lmerTest, Satterthwaite). Per metric × contrast × cell type,
`leave_one_donor_out_summary.csv` gives the effect with all donors, its range across refits,
the most influential donor and its shift, and how many refits change the sign or the
significance (p < `alpha`) of the effect.

### (F) Equivalence (TOST)

A non-significant effect is not evidence of no effect. Two one-sided tests (Schuirmann 1987;
Lakens 2017) check whether the condition effect lies within ± delta within-cell-type SD, for
each delta in `inference$equivalence_sd` (0.5 and 1 SD):

- p_lower: H0 effect ≤ −delta; p_upper: H0 effect ≥ +delta; `p_tost` = max of both;
  `equivalent` = `p_tost` < `alpha`;
- same model, Satterthwaite df and SD units as step 09 (pooled residual SD of
  `metric ~ cell_type`);
- `equivalent_above_sd`: smallest bound excluded by the 90 % CI, i.e. the effect size that can
  be ruled out at alpha = 0.05.

### Outputs

| File | Content |
|---|---|
| `11_noise_inference/permutation_tests.csv` | t, parametric and permutation p, FDR, FWER |
| `11_noise_inference/permutation_vs_parametric.png` | Agreement of both p-values |
| `11_noise_inference/convergence_check.csv` | Convergence, singularity and stability per metric |
| `11_noise_inference/convergence_estimates.csv` | Condition coefficients: lmer, spread across optimisers, OLS |
| `11_noise_inference/metric_correlation_donor.csv` / `.png` | Donor-level correlation of all metrics and UMIs |
| `11_noise_inference/metric_groups.csv` | Groups of redundant metrics, suggested representative, coverage by step 09 |
| `11_noise_inference/leave_one_donor_out.csv` / `_summary.csv` / `.png` | Condition effects leaving out each donor; range, most influential donor, sign and significance changes |
| `11_noise_inference/equivalence_tost.csv` / `.png` | TOST per bound, 90 % CI and smallest effect ruled out |
| `11_noise_inference/variance_components.csv` | Donor share of variance per metric |
| `11_noise_inference/power_analytic.csv` | Power by donors per group and effect |
| `11_noise_inference/power_simulated.csv` | Same, by mixed-model simulation |
| `11_noise_inference/mde_by_donors.csv` | Minimum detectable effect by donors per group |
| `11_noise_inference/mde_observed_design.csv` | MDE of the real design |
| `11_noise_inference/power_curves.png` | Power curves (lines analytic, points simulated) |

---

## Step 12: comparison across datasets (`scripts/R/12_cross_dataset.R`)

Combines the condition effects of step 09 from several datasets. Nuclei are never merged:
each dataset runs steps 01-09 on its own with the same rules, and only the effects are
combined. They are in within-cell-type SD units, so they are comparable even if datasets differ
in region, tissue (post-mortem or biopsy), depth or technology.

- **Environment**: `tni-r` (dplyr, ggplot2).
- **Usage**: `Rscript 12_cross_dataset.R` (no dataset argument); on the cluster
  `bash scripts/pbs/submit.sh cross_dataset 12_cross_dataset`.
- **Input**: `<dataset>/09_noise_models/contrasts.csv` (adjusted model) of each dataset in
  `params$meta$comparisons`.
- **Parameters**: block `meta` of `config/params.yml`. Each comparison set lists one contrast
  per dataset; contrasts of the same dataset share their controls and are not independent.
  Default sets: `late_pathology` (Lau AD-Ctrl + NPH AbetaTau-Ctrl) and `any_amyloid` (Lau
  AD-Ctrl + NPH Abeta-Ctrl).
- **Sources**: DerSimonian and Laird 1986 ([doi:10.1016/0197-2456(86)90046-2](https://doi.org/10.1016/0197-2456(86)90046-2));
  Higgins and Thompson 2002 ([doi:10.1002/sim.1186](https://doi.org/10.1002/sim.1186));
  Borenstein et al. 2009 (*Introduction to Meta-Analysis*, Wiley).

### Procedure

1. **Effects per dataset.** Standard error from the step-09 95 % CI in SD units, normal
   approximation: se = (upper − lower) / (2 × 1.96).
2. **Meta-analysis** (`meta()`), per set × metric × cell type present in ≥ 2 datasets:
   - fixed effect: inverse-variance weighted mean;
   - random effects (DerSimonian-Laird): adds the between-dataset variance tau²; the reference
     estimate, because datasets differ in region and tissue;
   - heterogeneity: Cochran's Q, its p-value and I²;
   - `same_direction`: all datasets agree in sign;
   - BH-FDR of the random-effects p across cell types within each set and metric.
3. **Forest plot** per set: each dataset and the pooled estimate.

With two or three datasets tau² is imprecise: the random-effects result is exploratory and the
per-dataset effects are always reported next to it.

### Outputs

| File | Content |
|---|---|
| `cross_dataset/12_cross_dataset/effects_by_dataset.csv` | Effects, CIs and SEs of each dataset |
| `cross_dataset/12_cross_dataset/meta_analysis.csv` | Fixed and random effects, Q, I², agreement, FDR |
| `cross_dataset/12_cross_dataset/forest_<set>.png` | Forest plot per comparison set |

---

## 14. Per-nucleus metadata columns

Columns of `coldata` / `colData` and their origin.

| Column | Added in | Meaning |
|---|---|---|
| `cell_id` | input | `<GSM>_<donor>_<barcode>` |
| `sample`, `gsm`, `barcode` | input | GEO sample, accession and 10x barcode |
| `donor` | input | Donor (`AD1` ... `NC18`) |
| `condition` | input | `AD` or `Ctrl` |
| `braak` | input | Braak stage |
| `plaque_score_cerad` | input | CERAD plaque score |
| `hist_dx` | input | Neuropathological diagnosis |
| `age`, `sex`, `pmi_h`, `apoe` | input | Donor age, sex, post-mortem interval (hours), APOE genotype |
| `celltype_compendium` | input | Authors' cell-type label (`NA` if absent from their final object) |
| `cluster_compendium` | input | Authors' cluster number |
| `in_compendium` | input | Whether the nucleus has an authors' label |
| `sum`, `detected`, `subsets_mito_percent` | input | UMIs, detected genes and mitochondrial % (raw counts) |
| `qc_discard` | 01 | Flagged by QC |
| `scDblFinder_class`, `scDblFinder_score` | 02 | Doublet call and score |
| `decontX_contamination`, `decontX_sum` | 03 | Estimated contamination, corrected UMIs |
| `ambient_discard` | 03 | Flagged by the contamination filter |
| `celltype` | 04 | Copy of `celltype_compendium`, used throughout |
| `cluster_PCA`, `cluster_PCA_DONOR`, `cluster_HARMONY` | 04 | Clusters of each embedding |
