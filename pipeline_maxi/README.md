# Steps 11 and 12: robustness, power and cross-dataset comparison of the noise models

Adds two analysis steps on top of step 09, following the repository conventions (script in
`scripts/R/`, parameters in `config/params.yml`, entry in `scripts/pbs/submit.sh`, documentation
in `README.md` and `docs/pipeline_reference.md`). No existing step is modified.

## Step 11 `11_noise_inference.R` (input: step-09 table; section D also reads step 07)

| Section | What it does |
|---|---|
| A. Permutation test | Shuffles condition labels between donors (2,000×), refits the adjusted model; p per cell type and max-\|t\| FWER (Westfall-Young) |
| B. Power | Minimum detectable effect at 80 % power, analytic and by simulation of the mixed model with the fitted variance components |
| C. Convergence | lme4 warnings, singular fits, stability of the condition betas across four optimisers, comparison with OLS |
| D. Metric selection | Donor-level Spearman correlation of all step-07 metrics within cell type; groups of redundant metrics (\|rho\| ≥ 0.9) and whether step 09 covers each group |
| E. Donor influence | Leave-one-donor-out refits: range of each effect, most influential donor, sign and significance changes |
| F. Equivalence (TOST) | Is the condition effect smaller than 0.5 / 1 SD? Plus the smallest effect the 90 % CI rules out |

## Step 12 `12_cross_dataset.R` (input: step-09 contrasts of each dataset)

Random-effects meta-analysis (DerSimonian-Laird; Q, I², sign agreement) of the condition effects
of Lau 2020 and NPH per metric and cell type. One contrast per dataset per set
(`late_pathology`: AD vs AbetaTau; `any_amyloid`: AD vs Abeta).

## Testing

Both scripts were run end to end only to check that the code works. They have not been run on
the real step-07/09 outputs: to run on the cluster

```bash
bash scripts/pbs/submit.sh lau2020 11_noise_inference
bash scripts/pbs/submit.sh nph 11_noise_inference
bash scripts/pbs/submit.sh cross_dataset 12_cross_dataset
```

Sections B, C, E and F were also applied to my own Lau 2020 object (scrapper pipeline,
21 donors): no AD effect on cor_dist in any cell type (FDR ≥ 0.9), models converge and are not
singular, permutation agrees, minimum detectable effect 1.3 SD, and noise metrics correlate
−0.92 with depth.

## Results so far with my own pipeline (main branch, updated 09-12-2026)

The same checks were run in `main` (`scrapper/lau_2020/05–07`, `scrapper/gazestani_2023/02–03`).
They show what steps 11–12 should be compared against once step 09 is rerun:

| Analysis | Lau 2020 (AD vs Ctrl) | Gazestani 2023 (Aβ+, Aβ+Tau+ vs Ctrl) |
|---|---|---|
| Noise on decontX counts, depth as covariate | no effect (p ≥ 0.14) | no effect |
| Depth matched by binomial downsampling | no effect (p ≥ 0.13); depth ρ −0.95 → −0.01 | no effect (p ≥ 0.085); ρ −0.81 → −0.08 |
| Noise on original counts (no decontX) | no effect (p ≥ 0.40); r = 0.84 with decontX effects | — |
| Minimum detectable effect (80 % power) | 1.3 SD | see `scrapper/gazestani_2023/README.md` |

Implications for step 07/09 in `alba_tfm`:

- Depth dominates every distance-based metric, so step 09 should keep `log10_umis` as a
  covariate or measure noise on depth-matched counts.
- decontX does not hide the signal in Lau: running step 07 on uncorrected counts is a useful
  check, but the result is not expected to change.
- `cor_dist` and `euc_dist` are redundant (ρ = 0.90); the DECIBEL metrics (Scallop, GCL) add
  the most new information (section D reports this per dataset).

## Status

- [x] Steps 11 and 12 written and tested end to end.
- [x] Checks reproduced on my own Lau and Gazestani objects (branch `main`).
- [ ] Run on the cluster with the new step-09 tables.
- [ ] Merge into `llorenslab322/alba_tfm` after review.
