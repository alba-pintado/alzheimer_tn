# Transcriptional noise in Alzheimer's disease progression

Code for the MSc thesis *Transcriptional noise in Alzheimer's disease
progression* (CBMSO). Alba Pintado, MSc in Bioinformatics and Data Science
(ISCIII).

The aim is to measure transcriptional noise (cell-to-cell variability in gene
expression within a cell type) in single-nucleus RNA-seq of the human brain and
compare it between Alzheimer's disease (AD) and control donors.

## Workflow

```mermaid
%%{init: {"flowchart": {"curve": "basis"}, "themeVariables": {"fontFamily": "Inter, Helvetica, Arial, sans-serif"}}}%%
flowchart LR
  subgraph D["1 · Data"]
    direction TB
    D1("<b>Lau et al. 2020</b><br/>post mortem · late AD<br/>21 donors (12 AD / 9 Ctrl)")
    D2("<b>Gazestani et al. 2023</b><br/>biopsies · early AD<br/>52 donors (25 / 19 / 8)")
  end
  subgraph P["2 · Preprocessing"]
    direction TB
    P1("<b>Quality control</b><br/>per-donor MAD thresholds")
    P2("<b>Ambient RNA · doublets</b><br/>decontX · scDblFinder")
    P3("<b>Normalisation</b><br/>log-counts · 3,000 HVGs")
    P4("<b>Integration</b><br/>Harmony · MNN")
    P1 --> P2 --> P3 --> P4
  end
  subgraph N["3 · Noise"]
    direction TB
    N1("<b>Noise metrics</b><br/>cor_dist · euc_dist")
    N2("<b>Per-donor summary</b><br/>median of ≤ 500 nuclei")
    N3("<b>Replicate unit</b><br/>donor × cell type")
    N1 --> N2 --> N3
  end
  subgraph S["4 · Statistics"]
    direction TB
    S1("<b>Mixed model</b><br/>celltype:condition + UMIs + (1 | donor)")
    S2("<b>Robustness</b><br/>permutation · leave-one-donor-out")
    S3("<b>Equivalence</b><br/>TOST ± 0.5 / ± 1 SD")
    S4("<b>Power</b><br/>minimum detectable effect")
    S1 --> S2 --> S3 --> S4
  end
  D --> P --> N --> S

  classDef data  fill:#e8edf5,stroke:#22385c,stroke-width:2px,color:#22385c;
  classDef prep  fill:#e6f1f5,stroke:#2e6f8e,stroke-width:2px,color:#1b4a63;
  classDef noise fill:#e5f4f1,stroke:#2a9d8f,stroke-width:2px,color:#1c6b61;
  classDef stats fill:#faece4,stroke:#c8693a,stroke-width:2px,color:#8a4524;
  class D1,D2 data;
  class P1,P2,P3,P4 prep;
  class N1,N2,N3 noise;
  class S1,S2,S3,S4 stats;
  style D fill:#ffffff,stroke:#22385c,stroke-width:2px,color:#22385c
  style P fill:#ffffff,stroke:#2e6f8e,stroke-width:2px,color:#2e6f8e
  style N fill:#ffffff,stroke:#2a9d8f,stroke-width:2px,color:#2a9d8f
  style S fill:#ffffff,stroke:#c8693a,stroke-width:2px,color:#c8693a
  linkStyle default stroke:#555555,stroke-width:1.5px
```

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

## Relation to the `alba_tfm` repository

From November 2026 the thesis pipeline lives in the supervisors' repository
`llorenslab322/alba_tfm` (private), a rewritten and extended version of the
Lau 2020 scripts in this repository (steps 01–10: QC, doublets, ambient RNA,
Harmony, pseudobulk DE, noise metrics with decibel/scallop/GCL and a mixed
model of noise). This repository keeps the first version of the analysis
(`scrapper/`, `scanpy/`) as the record of how the pipeline was built.

My contributions to `alba_tfm` (proposed as a pull request, November 2026):

- **Step 11 `11_noise_inference.R`**: (A) permutation test that shuffles AD /
  control labels between donors to check the mixed-model p-values; (B) power
  analysis and minimum detectable effect (analytic and by simulation of the
  mixed model); (C) convergence, singularity and stability of the fixed
  effects across four lme4 optimisers.
- **Step 12 `12_cross_dataset.R`**: random-effects meta-analysis
  (DerSimonian-Laird, Q, I²) of the AD effects of Lau 2020 and Gazestani 2023
  per metric and cell type.

## Current status (27-11-2026)

- Pipeline `alba_tfm`: 127,943 nuclei from 20 donors (AD6 excluded at QC).
- Noise differs between cell types (neurons most stable, oligodendrocytes and
  microglia least) but not between AD and control after adjusting for age, sex,
  PMI and depth.
- Power (step 11): with 9 vs 11 donors the minimum detectable effect per cell
  type at 80 % power is ~1.3 SD; in Gazestani it drops to ~0.9 SD for Aβ+ vs
  control (~1.2 SD for Aβ+Tau+, 8 donors).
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
