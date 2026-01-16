# Proteomics Data Analysis Pipeline

## Overview

Production pipeline for processing DIA-NN mass spectrometry data into validated statistical reports. Automates data processing, quality control, and visualization for proteomics differential expression analysis.

## Key Features

### Data Processing & Quality Control

- Automated validation of experimental design and data integrity
- 14 built-in QC plots monitoring data quality, normalization, and reproducibility
- Robust handling of missing data and technical variation
- Complete reproducibility tracking via run manifests

### Statistical Analysis

- Differential expression analysis (limma or t-test)
- Multiple testing correction (Benjamini–Hochberg FDR)
- On/Off protein detection for complete presence/absence patterns
- Publication-ready visualizations (volcano plots, PCA, heatmaps, MA plots)

### Production Ready

- Comprehensive error handling with actionable messages
- Flexible configuration for different experimental designs
- Graceful fallbacks when optional dependencies are unavailable
- Extensive user documentation

## Workflow

1. **Input:** Raw MS files (`.raw`, `.mzML`) or existing DIA-NN outputs
2. **DIA-NN Search:** Automated peptide/protein identification (optional)
3. **Data Processing:** Loading, filtering, log2 transformation, normalization
4. **Quality Control:** Automated QC plots and validation checks
5. **Statistics:** Differential expression with FDR correction
6. **Output:** Statistical tables, visualizations, and reproducibility manifest

## Output Files

### Tables (`results/tables/`)

- `matrix_processed.csv` — Quantification matrix
- `stats.csv` — Statistical results for all proteins
- `significant_proteins.csv` — Significant hits (`q < 0.05`)

### Quality Control (`results/qc/`)

- Sample identification counts, normalization checks, CV distribution
- Missing data patterns, dynamic range, p-value diagnostics
- PCA, correlation heatmap, hierarchical clustering

### Results (`results/figures/`)

- Volcano plots (static + interactive HTML)
- MA plots, result heatmaps

### Reproducibility

- `run_manifest.json` — Complete parameter and data provenance tracking

## Technology Stack

- **Python:** pandas, numpy, scipy, statsmodels, sklearn, matplotlib, seaborn, plotly  
- **R (optional):** limma for advanced statistical modeling  
- **External:** DIA-NN 2.2.0+ for mass spectrometry search

## Documentation

- `SETUP.md` — Installation and environment setup
- `USAGE.md` — Step-by-step workflow guide
- `PLOT_GUIDE.md` — QC plot interpretation and troubleshooting

## Requirements

- Python 3.12+
- Windows 10/11 (64-bit)
- 16GB RAM minimum

## Quick Start

See `USAGE.md` for detailed instructions. Basic workflow:

1. Organize project folder with raw files and `design.csv`
2. Configure parameters in notebook/script
3. Run pipeline
4. Review QC plots and statistical results

## License

CC BY-NC 4.0 — Free for academic/research use
