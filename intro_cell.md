# Proteomics Data Analysis Pipeline v4.1.0

**Setup Guide:** [SETUP.md](./SETUP.md) | **User Guide:** [USAGE.md](./USAGE.md)

## What This Pipeline Does

Automated DIA-NN proteomics pipeline that:
1. Runs DIA-NN search (or reuses output from previous runs) with flexible starting points
2. Loads protein quantification from DIA-NN matrix (.tsv) or main report (.parquet)
3. Applies log2 transformation, median normalization, and optional left-censored imputation
4. Performs two-group differential analysis using R/limma (empirical Bayes) or scipy t-test
5. Detects On/Off proteins (complete presence/absence in one condition)
6. Generates 14 QC and visualization plots (PCA, correlation, heatmap, volcano, MA plot, p-value histogram, and more)
7. Exports quantitative results and statistical tables with complete reproducibility tracking

## Key Features

- **Atomic R execution**: Prevents data conversion bugs in limma integration
- **Dual-path architecture**: Statistics preserve NaNs (honest), visualizations use imputation (complete matrices)
- **Graceful degradation**: Limma → t-test fallback if R unavailable
- **On/Off detection**: Identifies proteins with complete presence/absence (marked as different `ResultType`)
- **Comprehensive QC**: 14 plots covering identifications, normalization, CV, missingness, dynamic range, statistical diagnostics

**Quick start:** Configure settings in **[2] Configuration**, then run all cells.

**First time user?** See [SETUP.md](./SETUP.md) for installation instructions.
