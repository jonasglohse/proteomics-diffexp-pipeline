# %% [markdown]
# # Two-Group Differential Expression Analysis
#
# Exploratory analysis notebook for comparing two experimental conditions.
# Run cells one at a time — inspect output before proceeding.
#
# **Input:** DIA-NN output directory + experimental design CSV
# **Output:** QC plots, volcano plots, differential expression tables

# %%
# Imports
from __future__ import annotations
import warnings; warnings.filterwarnings("ignore")

from pathlib import Path
from typing import Optional, Tuple

import numpy as np
import pandas as pd

from pipeline_core.utils import safe_log2, normalize_matrix, left_censored_impute, display_path
from pipeline_core.loading import (
    load_quantification_data, match_metadata_to_runs, _validate_design,
)
from pipeline_core.plots import (
    plot_pca, plot_correlation, plot_heatmap,
    plot_volcano, plot_volcano_interactive,
    plot_id_counts, plot_normalization_check, plot_cv_density,
    plot_missingness_heatmap, plot_missing_per_sample, plot_dynamic_range,
    plot_intensity_distributions,
    plot_pca_interactive, plot_heatmap_interactive, plot_ma_interactive,
    plot_ma, plot_fc_distribution, plot_pvalue_hist,
    export_results, export_summary_csv, summarize_results, check_data_quality,
)

# %% [markdown]
# ## 1. Configuration
#
# Point to your DIA-NN output and design file.

# %%
# --- Paths ---
DIANN_OUTPUT_DIR: Path = Path(r"C:\Data\PROJECT_NAME\diann_output")
DESIGN_PATH: Path = Path(r"C:\Data\PROJECT_NAME\design\design.csv")
RESULTS_DIR: Path = Path(r"C:\Data\PROJECT_NAME\results")

# --- Quantification source ---
QUANT_SOURCE: str = "pg_matrix"
# Options:
#   "pg_matrix"   - Use pg_matrix.tsv (pre-filtered by DIA-NN, standard)
#   "main_report" - Use report.parquet (custom FDR filtering, peptide-level)

REPORT_FILE: str = "diann_report.parquet"  # Only used with main_report mode

# --- FDR filtering (main_report mode only) ---
FILTERING_FDR: float = 0.01
FILTER_PRECURSORS: bool = False

print(f"DIA-NN output: {display_path(DIANN_OUTPUT_DIR)}")
print(f"Design file:   {display_path(DESIGN_PATH)}")
print(f"Results dir:   {display_path(RESULTS_DIR)}")
print(f"Quant source:  {QUANT_SOURCE}")

# %% [markdown]
# ## 2. Data Loading

# %%
# Load quantification matrix
mat_raw, duplicate_info, df_filt, pr_counts = load_quantification_data(
    source_type=QUANT_SOURCE,
    out_dir=DIANN_OUTPUT_DIR,
    report_file=REPORT_FILE,
    fdr_cutoff=FILTERING_FDR,
    filter_precursor_fdr=FILTER_PRECURSORS,
)

print(f"\nMatrix: {mat_raw.shape[0]} proteins x {mat_raw.shape[1]} samples")
print(f"Samples: {list(mat_raw.columns)}")
mat_raw.head()

# %%
# Load and validate experimental design
design = pd.read_csv(DESIGN_PATH)
_validate_design(design, list(mat_raw.columns))
print()
design

# %%
# Match design to matrix columns
run_meta = match_metadata_to_runs(mat_raw, design)
run_meta

# %% [markdown]
# ## 3. QC: Raw Data
#
# Inspect data quality before any processing.

# %%
# Data quality check
checks = check_data_quality(mat_raw, fdr_cutoff=FILTERING_FDR)

# %%
# Identification counts per sample (proteins, peptides, precursors)
plot_id_counts(mat_raw, run_meta, RESULTS_DIR,
               filtered_long=df_filt, pr_counts=pr_counts)
print("Saved: qc/qc_identifications.png")

# %%
# Missing value heatmap
plot_missingness_heatmap(mat_raw, run_meta, RESULTS_DIR)
print("Saved: qc/qc_missingness.png")

# %%
# Missing values per sample (bar chart)
plot_missing_per_sample(mat_raw, run_meta, RESULTS_DIR)
print("Saved: qc/qc_missing_per_sample.png")

# %%
# Dynamic range (rank-abundance curve)
# First apply log2 transform for visualization
mat_log2_raw = safe_log2(mat_raw)
plot_dynamic_range(mat_log2_raw, RESULTS_DIR)
print("Saved: qc/qc_dynamic_range.png")

# %% [markdown]
# ## 4. Normalization

# %%
# --- Normalization config ---
NORMALIZATION_MODE: str = "median"  # "median" or "none"

# %%
# Log2 transform + normalize
mat_log2 = safe_log2(mat_raw)
mat_norm = normalize_matrix(mat_log2, mode=NORMALIZATION_MODE)

missing_pct = mat_norm.isna().sum().sum() / mat_norm.size * 100
print(f"\nAfter log2 + normalization:")
print(f"  Shape: {mat_norm.shape}")
print(f"  Missing: {missing_pct:.1f}%")
mat_norm.describe().round(2)

# %%
# Before/after normalization check
plot_normalization_check(mat_log2, mat_norm, run_meta, RESULTS_DIR)
print("Saved: qc/qc_normalization_check.png")

# %%
# Intensity distributions per sample (violin)
plot_intensity_distributions(mat_norm, run_meta, RESULTS_DIR)
print("Saved: qc/qc_intensity_distributions.png")

# %%
# CV distribution per condition
plot_cv_density(mat_norm, run_meta, RESULTS_DIR)
print("Saved: qc/qc_cv_distribution.png")

# %% [markdown]
# ## 5. Exploratory Analysis
#
# Dual-path strategy:
# - **Statistics path**: Uses NaN-preserved data (no imputation bias)
# - **Visualization path**: Uses imputed data (PCA, heatmaps need complete matrices)

# %%
# Create imputed matrix for visualization only
mat_for_stats = mat_norm.copy()           # NaN preserved
mat_for_viz = left_censored_impute(mat_norm)  # Imputed

n_imputed = int(mat_norm.isna().sum().sum())
print(f"Imputation: {n_imputed} missing values filled (viz only, stats use NaN)")

# %%
# PCA (uses imputed data)
plot_pca(mat_for_viz, run_meta, RESULTS_DIR)
print("Saved: qc/pca.png")

# %%
# Interactive PCA (hover for sample names)
plot_pca_interactive(mat_for_viz, run_meta, RESULTS_DIR)

# %%
# Sample correlation heatmap
plot_correlation(mat_for_viz, run_meta, RESULTS_DIR)
print("Saved: qc/correlation.png")

# %% [markdown]
# ## 6. Differential Expression
#
# Configure and run statistical testing. You can re-run cells 6.1-6.5
# with different thresholds without reloading data.

# %%
# --- DEA config ---
DEA_METHOD: str = "limma"           # "limma" (recommended) or "ttest"
LOG2FC_THRESHOLD: float = 1.0       # |log2FC| threshold (1.0 = 2-fold)
Q_THRESHOLD: float = 0.05           # Adjusted p-value cutoff
REFERENCE_GROUP: Optional[str] = None  # Baseline group (None = auto-detect)

# %%
# Run differential expression analysis
from pipeline_core.stats import perform_differential_analysis

stats_df = perform_differential_analysis(
    mat=mat_for_stats,
    run_condition=run_meta,
    log2fc_threshold=LOG2FC_THRESHOLD,
    q_threshold=Q_THRESHOLD,
    method=DEA_METHOD,
    reference_group=REFERENCE_GROUP,
)

# Summary
n_tested = len(stats_df)
n_sig = int(stats_df["significant"].sum()) if "significant" in stats_df.columns else 0
print(f"\nTested: {n_tested} proteins")
print(f"Significant: {n_sig}")
if n_sig > 0:
    print(f"\nTop hits:")
    top = stats_df[stats_df["significant"]].sort_values("qvalue").head(10)
    print(top[["Feature", "log2FC", "qvalue", "ResultType"]].to_string(index=False))

# %%
# Volcano plot (static)
plot_volcano(stats_df, RESULTS_DIR, q_thr=Q_THRESHOLD, fc_thr=LOG2FC_THRESHOLD)
print("Saved: figures/volcano.png")

# %%
# Interactive volcano (hover for protein IDs)
plot_volcano_interactive(stats_df, RESULTS_DIR, q_thr=Q_THRESHOLD, fc_thr=LOG2FC_THRESHOLD)

# %%
# Top-hits heatmap
plot_heatmap(mat_for_viz, run_meta, stats_df, RESULTS_DIR)
print("Saved: qc/heatmap.png")

# %%
# Interactive heatmap (hover for protein/sample/z-score)
plot_heatmap_interactive(mat_for_viz, run_meta, stats_df, RESULTS_DIR)

# %%
# MA plot (diagnostic)
g1 = stats_df["GroupA"].iloc[0] if len(stats_df) > 0 else "A"
g2 = stats_df["GroupB"].iloc[0] if len(stats_df) > 0 else "B"

plot_ma(stats_df, RESULTS_DIR, g1, g2)
print("Saved: figures/ma_plot.png")

# %%
# Interactive MA plot (hover for protein details)
plot_ma_interactive(stats_df, RESULTS_DIR, g1, g2)

# %%
# Fold-change distribution
plot_fc_distribution(stats_df, RESULTS_DIR)
print("Saved: figures/fc_distribution.png")

# %%
# P-value histogram
plot_pvalue_hist(stats_df, RESULTS_DIR)
print("Saved: qc/pvalue_histogram.png")

# %% [markdown]
# ## 7. Export Results

# %%
# Export all tables and plots
export_results(
    out_dir=RESULTS_DIR,
    mat=mat_norm,
    stats_df=stats_df,
    quant_source=QUANT_SOURCE,
    filtered_long=df_filt,
    duplicate_info=duplicate_info,
)

# Summary CSV (single-row, for slides/lab notebooks)
export_summary_csv(
    out_dir=RESULTS_DIR, mat=mat_norm, stats_df=stats_df,
    quant_source=QUANT_SOURCE, dea_method=DEA_METHOD,
    normalization=NORMALIZATION_MODE,
    log2fc_thr=LOG2FC_THRESHOLD, q_thr=Q_THRESHOLD,
    groups=(g1, g2),
)

# Final summary
summarize_results(stats_df, RESULTS_DIR)

# Write run manifest
import json, datetime
manifest = {
    "pipeline_version": "5.1.0",
    "notebook": "02_two_group_analysis",
    "timestamp": datetime.datetime.now().isoformat(),
    "quant_source": QUANT_SOURCE,
    "normalization": NORMALIZATION_MODE,
    "dea_method": DEA_METHOD,
    "log2fc_threshold": LOG2FC_THRESHOLD,
    "q_threshold": Q_THRESHOLD,
    "reference_group": REFERENCE_GROUP,
    "n_proteins": int(mat_norm.shape[0]),
    "n_samples": int(mat_norm.shape[1]),
    "n_significant": n_sig,
}
manifest_path = Path(RESULTS_DIR) / "run_manifest.json"
manifest_path.parent.mkdir(parents=True, exist_ok=True)
with open(manifest_path, "w") as f:
    json.dump(manifest, f, indent=2)
print(f"\nManifest: {display_path(manifest_path)}")
