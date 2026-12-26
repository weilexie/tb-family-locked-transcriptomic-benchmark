# Cohort-family-locked TB blood-transcriptome benchmark

Analysis code for the Intelligent Healthcare manuscript: cohort-family-locked validation of public blood-transcriptomic classifiers for active tuberculosis.

Public expression matrices come from `curatedTBData` 2.4.0 (`assay_curated`) via ExperimentHub. Source GEO accessions are listed in Supplementary Table S1.

## Locked split and seed

- Primary random seed: `20260501` (`01_config/config.yml`, `01_config/external_validation_lockfile.json`)
- Family lock date: 2026-05-01
- Family-grouped 5-fold CV and model fitting use `20260501`
- Combination-wise locked-external evaluation uses `20260501 + i`
- 1,000-repetition permutation negative controls in script 13 use `20260502`; single-model family-cluster CIs in script 13 use `n_boot = 1,000` (`seed = 20260502`). Paired family-cluster delta CIs in script `13b` use exact enumeration of all size-G family multisets, multinomial sampling-probability weights, and weighted empirical 2.5th-97.5th percentiles (35 multisets for four families, 126 for five, and 462 for six), so no paired bootstrap seed is required. Brier-delta calculations retain `[1e-6, 1 - 1e-6]` probability clipping.
- Formal 10,000-permutation primary conditional null test in script 19 uses `20261103`. Single-model fixed-formula CIs in script 18 use 1,000 family-cluster bootstrap draws with that seed, whereas their paired model-minus-formula intervals use exact multinomial-weighted family-multiset enumeration.
- Mixed-family exploratory refits in script 20 use `20260501 + i`; single-model strict family-grouping sensitivity resampling (bootstrap and conditional permutation tests) uses `20261214`. Standard and strict paired delta intervals in script 20 use the same exact probability-weighted family-multiset enumeration as script `13b` and are seed-independent.

Do not overwrite the lockfile (`overwrite_external_validation_lockfile: false`).

## Run

From the repository root, with R 4.5.x:

```r
Rscript run_all.R --mode prepare_data
Rscript run_all.R --mode optimize_final
Rscript run_all.R --mode enhance_final
Rscript run_all.R --mode stress_test
Rscript run_all.R --mode manuscript_final
```

`prepare_data` needs internet for ExperimentHub. Derived matrices are written to `03_data_curated/` and `07_results/`, which are gitignored.

Package versions are recorded in `renv.lock`. The pipeline currently runs with `runtime.use_renv: false`; restore from the lockfile if you need the same library set.

## Layout

Folders are numbered in run order. `03_data_curated/` is created by `prepare_data` and is not stored in this repository.

- `01_config/`: phenotype rules, family lock, seed
- `02_data_meta/`: harmonized sample and family tables
- `04_R_functions/`: helpers `00`–`30` (figures `21`–`30`)
- `05_pipeline/`: scripts in order
  - `00`–`07` prepare data and score reference signatures
  - `08_model_optimization.R` calls `08a` development screen, `08b` locked external validation, `08c` summary
  - `09`–`13` verification, ensembles, operating points, stress tests (`13b_build_manuscript_summary_tables.R` derives Table 1, calibrated operating points, selective-prediction asymmetry/coverage, and exact paired family-cluster interval summaries)
  - `14_refresh_manuscript_assets.R` calls `14a_manuscript_package_updates.R`, then `15`, and rebuilds submission figures
  - `16_sample_flow_reconciliation.R` sample-flow reconciliation, `17_rank_pair_decomposition.py` exact rank-pair decomposition (run via `python 05_pipeline/17_rank_pair_decomposition.py` before script `19`), `18_published_fixed_formulas.R` published fixed formulas, `19_conditional_permutation_test.R` 10,000-permutation conditional null test, `20_sensitivity_and_tiered_benchmark.R` stricter cohort-family grouping, tiered coverage-filtered (>=60%) reference benchmark, mixed-phenotype-only development exploratory refit, and per-family ATB prevalence
- `06_supplementary_tables/`: S1–S8. S2 includes `strict_family_crosswalk`, `strict_family_oracle`, and `per_family_ATB_prevalence`. S3 includes `published_formula_same_lock`, `tiered_primary_benchmark`, `low_coverage_excluded`, and `formula_reproducibility`. S5 includes the primary 6-family 10,000-permutation conditional null test (`primary_10k_cond_perm`), strict 5-family sensitivity (10,000 permutations for primary SVM, 2,000 for other selected models), and 3-mixed-family exploratory refit worksheets. S8 retains all 16 prespecified selective-prediction states (primary elastic-net Sens>=0.90 was infeasible in development).

Each task retains two locked model roles: overall best performance (primary signature-score SVM; expanded random forest) and penalized-linear (primary elastic-net; expanded ridge logistic regression).
