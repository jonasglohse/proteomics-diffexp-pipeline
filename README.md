# Proteomics Data Analysis Pipeline

Complete DIA-NN proteomics pipeline: raw MS files -> publication-ready statistics

**Version**: 5.0.0 (February 2026)

## What This Pipeline Does

- **DIA-NN Integration**: Automated search from raw MS files (Notebook 1)
- **Statistical Analysis**: R/limma with empirical Bayes or scipy t-test fallback (Notebook 2)
- **Quality Control**: 14 automated QC and diagnostic plots
- **Reproducibility**: Complete run manifest and parameter tracking

## Key Features

- Handles missing data scientifically (dual-path: stats preserve NaNs, viz uses imputation)
- Detects On/Off proteins (complete presence/absence)
- Atomic R execution (prevents data conversion bugs)
- Graceful degradation (limma -> t-test fallback if R unavailable)
- Windows-compatible paths and error handling

## Project Structure (v5.0.0)

```
proteomics-data-analysis-pipeline/
    pipeline_core/                      # Shared library
        __init__.py                     # Version + convenience re-exports
        utils.py                        # Path utils, log2, normalize, impute
        loading.py                      # Data loading & matrix creation
        stats.py                        # Limma, t-test, on/off detection
        plots.py                        # All plotting + export functions
        diann.py                        # DIA-NN execution
    01_diann_runner.py                  # Notebook 1: Configure & run DIA-NN
    02_two_group_analysis.py            # Notebook 2: Two-group differential analysis
    diann_pipeline_full.py              # Legacy monolithic pipeline (deprecated)
    design.csv                          # Template design file
```

## Quick Start

1. **Setup**: [SETUP.md](SETUP.md) - Install dependencies (Python, R, DIA-NN)
2. **Run DIA-NN**: Open `01_diann_runner.py`, edit config, Run All
3. **Analyze**: Open `02_two_group_analysis.py`, edit paths, run cells one by one
4. **Interpret**: [PLOT_GUIDE.md](PLOT_GUIDE.md) - Understand your results

### Workflow

**Notebook 1** (`01_diann_runner.py`) - Pipeline style, Run All:
- Configure DIA-NN search parameters
- Execute DIA-NN on raw MS files

**Notebook 2** (`02_two_group_analysis.py`) - Exploratory, cell by cell:
- Load data and design file
- QC: ID counts, missingness, dynamic range
- Normalize and inspect
- PCA, correlation heatmap
- Differential expression (limma/t-test)
- Volcano plots, MA plot, heatmaps
- Export results

## Documentation

- [SETUP.md](SETUP.md) - Installation and environment setup
- [USAGE.md](USAGE.md) - Daily workflow and configuration guide
- [PLOT_GUIDE.md](PLOT_GUIDE.md) - QC plots and result interpretation

## Output Structure

```
results/
  tables/
    matrix_processed.csv        # Full quantification matrix (log2, normalized)
    stats.csv                   # Complete statistics (all proteins)
    significant_proteins.csv    # Statistically significant (q < 0.05)
    README_stats.txt            # Auto-generated guide to ResultType column
  qc/
    [14 QC plots]               # Quality diagnostics
  figures/
    volcano.png                 # Main result visualization
    ma_plot.png                 # Intensity bias check
    volcano_interactive.html    # Interactive exploration
  run_manifest.json             # Complete reproducibility record
```

## Citation

If you use this pipeline, please cite:
- DIA-NN: [Demichev et al., Nat Methods 2020](https://doi.org/10.1038/s41592-019-0638-x)
- limma: [Ritchie et al., Nucleic Acids Res 2015](https://doi.org/10.1093/nar/gkv007)

## License

See [LICENSE.md](LICENSE.md)
