# 03_data_curated

Curated study-level expression matrices and task-specific modelling matrices (`primary_ATB_vs_OD` and `expanded_ATB_vs_nonATB`) are generated into this directory at runtime (~1.6 GB) from `curatedTBData` 2.4.0 (`assay_curated`) via Bioconductor ExperimentHub:

```r
Rscript run_all.R --mode prepare_data
```

Large generated data files inside this folder are excluded from Git tracking via `.gitignore`.
