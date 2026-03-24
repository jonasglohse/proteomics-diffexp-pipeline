# %%
# ==========================================================================
# DEPRECATION NOTICE (v5.0.0)
# This monolithic pipeline has been split into:
#   - 01_diann_runner.py           (DIA-NN search execution)
#   - 02_two_group_analysis.py     (Two-group differential expression)
#   - pipeline_core/               (Shared library)
# This file is kept for reference only. Use the new notebooks instead.
# ==========================================================================

# %%
# [1] Imports
from __future__ import annotations
import warnings; warnings.filterwarnings("ignore")

import shlex, json, datetime, subprocess
from pathlib import Path
from typing import Optional, Sequence, Dict, Any, Tuple, List

import numpy as np
import pandas as pd
from pandas.errors import EmptyDataError
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.decomposition import PCA
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import re
import time

# Optional R integration for limma (graceful degradation if unavailable)
try:
    from rpy2 import robjects as ro
    from rpy2.robjects import pandas2ri
    from rpy2.robjects import numpy2ri
    from rpy2.robjects.packages import importr
    from rpy2.robjects.conversion import localconverter
    R_AVAILABLE = True
except ImportError:
    R_AVAILABLE = False
    ro = None
    importr = None
    pandas2ri = None
    numpy2ri = None
    localconverter = None


# %%
# [2] DIA-NN Search Configuration
# Controls DIA-NN search execution and output generation
# ============================================================

# ============================================================
# PIPELINE STARTING POINT (MOST IMPORTANT DECISION)
# ============================================================

STARTING_POINT: str = "raw_files"
# Options:
#   "raw_files"    - Start from raw MS data (runs DIA-NN + full analysis pipeline)
#                    Use when: You have .raw/.mzML files and want complete processing
#   "diann_output" - Start from existing DIA-NN output (analysis pipeline only)
#                    Use when: DIA-NN already ran, you want to regenerate QC/stats/plots

# ============================================================
# PATHS & DATA LOCATIONS
# ============================================================

# Output directory for DIA-NN (report, matrices, spectral library, logs)
OUT_DIR: Path = Path(r"C:\Data\PROJECT_NAME\diann_output")

# Output directory for Python analysis results (qc plots, figures, tables)
RESULTS_DIR: Path = Path(r"C:\Data\PROJECT_NAME\results")

# Experimental design file (CSV with columns: Sample, Condition)
DESIGN_PATH: Path = Path(r"C:\Data\PROJECT_NAME\design\design.csv")

# --- The following paths are ONLY needed if STARTING_POINT='raw_files' ---

# Input data directory
RAW_DIR: Path = Path(r"C:\Data\PROJECT_NAME\raw")
RAW_GLOB: str = "*.raw"  # Pattern to match files (*.raw, *.mzML, *.d, etc.)

# DIA-NN executable location
DIANN_PATH: str = r"C:\Program Files\DIA-NN\2.2.0\diann.exe"

# ============================================================
# SEARCH MODE (required if STARTING_POINT='raw_files')
# ============================================================

# Option 1: Library-free search (uses FASTA, runs in-memory library generation)
FASTA_FILE: Optional[Path] = Path(r"C:\Data\PROJECT_NAME\fasta\EColi_K12.fasta")
LIBRARY_FILE: Optional[Path] = None

# Option 2: Library-based search (uses pre-built spectral library)
# FASTA_FILE: Optional[Path] = None
# LIBRARY_FILE: Optional[Path] = Path(r"C:\Data\PROJECT_NAME\library\spectral_lib.tsv")

# ============================================================
# DIA-NN LIBRARY GENERATION STRATEGY (for library-free mode only)
# ============================================================

LIBRARY_MODE: str = "single_pass"
# Options:
#   "single_pass"  - Generate library and quantify in one step (RECOMMENDED, fastest)
#                    Library is generated in-memory and immediately used for quantification
#                    Optionally saves library to disk if SAVE_LIBRARY=True
#   "two_pass"     - Generate library (Pass 1), save to disk, then quantify (Pass 2)
#                    Pass 2 includes --fasta for protein inference
#                    Use when building a permanent spectral library for multiple experiments

# Save generated library to disk (applies to both modes)
# If True: Library saved as library.predicted.speclib
# If False: Library only used in-memory (single_pass) or discarded after use
SAVE_LIBRARY: bool = True

# ============================================================
# DIA-NN SEARCH PARAMETERS
# ============================================================

## General Parameters
# Generate protein and precursor matrices (pg_matrix.tsv, pr_matrix.tsv, etc.)
# Default: True (REQUIRED when QUANT_SOURCE='pg_matrix' and STARTING_POINT='raw_files')
# Set to False only if you're certain you don't need matrix files (saves minimal disk space)
DIANN_GENERATE_MATRICES: bool = True

# Report file name (used for both DIA-NN output AND when reusing existing report)
# DIA-NN 2.0+ automatically creates .parquet format (no .tsv generated)
REPORT_FILE: str = "diann_report.parquet"

# CPU threads for DIA-NN search
# Typical: 4-16, use fewer if system is slow or running other tasks
DIANN_THREADS: int = 8

# False discovery rate threshold for DIA-NN search
# Range: 0.001 - 0.05, typical: 0.01
DIANN_FDR: float = 0.01

## Precursor Ion Generation
# Protease cleavage specificity
# Examples: "K*,R*" (trypsin), "auto" (auto-detect), "no_digest" (no digestion)
# Default: "K*,R*" (trypsin cleaves after K and R)
DIANN_PROTEASE: Optional[str] = None  # None = use DIA-NN default (trypsin)

# Maximum number of missed cleavages allowed
# Range: 0-3, typical: 1-2, higher values increase search space
DIANN_MISSED_CLEAVAGES: Optional[int] = None  # None = use DIA-NN default (1)

# Fixed modifications (always present on specified residues)
# Examples: "Carbamidomethyl (C)", "TMT6plex (N-term),TMT6plex (K)"
# Specify multiple mods separated by commas
DIANN_FIXED_MODIFICATIONS: Optional[str] = None  # None = use DIA-NN default (Carbamidomethyl on C)

# Variable modifications (may or may not be present)
# Examples: "Oxidation (M)", "Phospho (S),Phospho (T),Phospho (Y)"
# Specify multiple mods separated by commas, increases search space
DIANN_VARIABLE_MODIFICATIONS: Optional[str] = None  # None = use DIA-NN default (Oxidation on M, Acetyl on N-term)

## Algorithm & Performance
# Match-between-runs: transfer IDs across runs (improves coverage)
# Strongly recommended for library-free quantitative analysis
DIANN_MBR: bool = True

# MS2 mass tolerance in ppm
# 0 = auto-optimize (may vary between runs, affects reproducibility)
# Recommended instrument-specific values for consistent results:
#   timsTOF: 15.0, Orbitrap Astral: 10.0, TripleTOF/ZenoTOF: 20.0
DIANN_MASS_ACC: Optional[float] = None  # None = 0 (auto-optimize)

# MS1 mass tolerance in ppm
# 0 = auto-optimize (may vary between runs, affects reproducibility)
# Recommended instrument-specific values for consistent results:
#   timsTOF: 15.0, Orbitrap Astral: 4.0, TripleTOF: 12.0
DIANN_MS1_ACCURACY: Optional[float] = None  # None = 0 (auto-optimize)

## Advanced Configuration (Free-Form)
# Additional DIA-NN flags for specialized workflows
# Combine multiple flags in single string: "--flag1 value1 --flag2 value2"
DIANN_EXTRA_ARGS: str = ""

# Common examples by category:
#
# Precursor Ion Generation:
#   "--min-pr-charge 2"              Exclude charge-1 ions (default: 1, timsTOF optimization)
#   "--max-pr-charge 6"              Include high charge states (default: 4, rare)
#
# Algorithm & Performance:
#   "--speed Fast"                     Faster search, slightly lower sensitivity (default: standard mode)
#   "--unrelated-runs"                 Disable cross-sample learning (default: assumes related samples)
#   "--global-norm"                    Global normalization (default: RT-dependent)
#   "--no-norm"                        Disable normalization (default: RT-dependent enabled)
#
# PTM & Specialized:
#   "--peptidoforms"                   Explicit PTM localization scoring (default: auto when var mods present)
#   "--site-ms1-quant"                 PTM site-level MS1 quantification (default: fragment-based)
#   "--cont-quant-exclude"             Exclude contaminants from matrices (default: quantified if in FASTA)
#
# Example combining multiple flags:
#   "--min-pr-charge 2 --speed Fast --peptidoforms"

# %%
# [3] Downstream Analysis Configuration
# Controls Python-based analysis of DIA-NN outputs
# ============================================================

# ============================================================
# QUANTIFICATION DATA SOURCE
# ============================================================

QUANT_SOURCE: str = "pg_matrix"
# Options:
#   "pg_matrix"   - Use pg_matrix.tsv (pre-filtered, standard workflow)
#                   DIA-NN applies 1% global + 5% run-specific FDR
#                   Requires DIANN_GENERATE_MATRICES=True in [2]
#   "main_report" - Use report.parquet (custom filtering, peptide-level analysis)
#                   Python applies FDR filtering using parameters below

# ============================================================
# NORMALIZATION & STATISTICAL TESTING
# ============================================================

NORMALIZATION_MODE: str = "median"  # Options: "median", "none"

# Differential expression analysis method
DEA_METHOD: str = "limma"
# Controls which statistical method to use for differential expression analysis
# Options:
#   "limma" - Linear Models for Microarray Data (RECOMMENDED, requires R + rpy2)
#             Uses empirical Bayes moderation of variance estimates
#             Borrows information across all proteins for more stable statistics
#             Top performer for DIA-NN data (Peng et al. 2024, Nat Commun)
#             Especially powerful with small sample sizes (n=3-5 replicates)
#             Automatically falls back to "ttest" if R/rpy2/limma unavailable
#   "ttest" - Welch's t-test via scipy (Python-only, no R dependency)
#             Simple, fast, functional
#             Lower sensitivity than limma (especially with few replicates)
#             Use when R environment unavailable or for simpler analyses

LOG2FC_THRESHOLD: float = 1.0  # Fold-change threshold (log2 scale, 1.0 = 2-fold)
Q_THRESHOLD: float = 0.05  # Adjusted p-value threshold
REFERENCE_GROUP: Optional[str] = None  # Baseline group (None = alphabetical first)

# ============================================================
# PLOT GENERATION
# ============================================================
# Toggleable Plots (can be disabled):

PLOT_PCA: bool = True                    # Principal component analysis
PLOT_CORRELATION: bool = True            # Sample correlation heatmap
PLOT_HEATMAP: bool = True               # Differential proteins heatmap
PLOT_VOLCANO: bool = True               # Volcano plot (static)
PLOT_VOLCANO_INTERACTIVE: bool = True  # Interactive volcano (requires plotly)

# Advanced QC & Statistical Plots (always generated, v4.1.0+):
# - qc/qc_identifications.png         : Protein IDs per sample
# - qc/qc_normalization_check.png     : Before/after normalization boxplots
# - qc/qc_cv_distribution.png         : Coefficient of variation (reproducibility)
# - qc/qc_missingness.png             : Missing value heatmap
# - qc/qc_dynamic_range.png           : Rank-abundance curve
# - figures/ma_plot.png               : MA plot (intensity bias check)
# - qc/pvalue_histogram.png           : P-value distribution

# ============================================================
# FILTERING & QUALITY CONTROL
# ============================================================
# *** ONLY applies when QUANT_SOURCE='main_report' ***
# *** Ignored when QUANT_SOURCE='pg_matrix' (DIA-NN handles filtering) ***

# FDR threshold for Python filtering of main_report
# Filters proteins by: PG.Q.Value < FILTERING_FDR
# Standard: 0.01 (1% FDR)
FILTERING_FDR: float = 0.01

# Apply FDR filtering to precursors in addition to proteins
# False: Filter proteins only (PG.Q.Value < FILTERING_FDR) - standard workflow
# True:  Filter proteins AND precursors (PG.Q.Value and Q.Value < FILTERING_FDR) - peptide-level analysis
# Enable for: PTM localization, isoform studies, peptide-level quantification
FILTER_PRECURSORS: bool = False

# %%
# [4] Utilities

def check_limma_available() -> Tuple[bool, str]:
    """
    Check if limma is available via R and rpy2.

    Returns:
        (available: bool, message: str)
    """
    if not R_AVAILABLE:
        return False, "rpy2 not installed (pip install rpy2)"

    try:
        # Try to import limma from Bioconductor
        limma = importr('limma')
        return True, "limma available"
    except Exception as e:
        return False, f"limma not available in R ({str(e)})"


def _resolve_group_order(groups: list[str], reference_group: Optional[str]) -> tuple[str, str]:
    """
    Determine group order ensuring consistent fold-change direction (Test - Baseline).
    Returns (baseline_group, test_group).

    Args:
        groups: List of exactly 2 condition groups
        reference_group: Optional reference group name (becomes g1/baseline)

    Returns:
        Tuple of (g1, g2) where g1 is the baseline/reference group

    Raises:
        ValueError: If reference_group not found in groups
    """
    if len(groups) != 2:
        raise ValueError(f"Need exactly 2 conditions for differential test. Found: {groups}")

    # 1. User-specified reference (Highest Priority)
    if reference_group:
        if reference_group not in groups:
            raise ValueError(f"REFERENCE_GROUP '{reference_group}' not found in conditions: {groups}")
        g1 = reference_group
        g2 = [g for g in groups if g != g1][0]
        return g1, g2

    # 2. Smart Heuristic: Detect common baseline terms
    # "Low" is often baseline compared to "High". "WT" is baseline to "Mutant".
    baseline_keywords = ['control', 'ctrl', 'baseline', 'wt', 'wildtype',
                         'low', 'untreated', 'vehicle', 'mock', 'placebo']

    # Check if exactly one group matches a baseline keyword
    matches = []
    for g in groups:
        # Check simplified string (lowercase) against keywords
        if any(kw == g.lower() or kw in g.lower().split('_') for kw in baseline_keywords):
            matches.append(g)

    if len(matches) == 1:
        g1 = matches[0]  # The detected baseline
        g2 = [g for g in groups if g != g1][0]
        print(f"  [LOGIC] Auto-detected reference group: '{g1}'")
        return g1, g2

    # 3. Fallback: Alphabetical
    groups_sorted = sorted(groups)
    g1, g2 = groups_sorted[0], groups_sorted[1]
    print(f"  [LOGIC] Defaulting to alphabetical order: '{g1}' (baseline) vs '{g2}'")

    return g1, g2


def perform_limma_analysis(mat: pd.DataFrame, run_condition: pd.DataFrame | pd.Series,
                           log2fc_threshold: float = 1.0, q_threshold: float = 0.05,
                           reference_group: Optional[str] = None) -> pd.DataFrame:
    """
    Differential expression analysis using R's limma package.

    Uses atomic R execution with pandas2ri ONLY (not numpy2ri) to prevent recarray conversion.
    All limma operations run within a single R script block, data pushed once and results pulled once.
    """
    try:
        # --- PREPARATION ---
        if isinstance(run_condition, pd.DataFrame):
            cond = run_condition.set_index("Run")["Condition"]
        else:
            cond = run_condition

        groups = list(pd.unique(cond))
        g1, g2 = _resolve_group_order(groups, reference_group)

        if reference_group is not None:
            print(f"  [LIMMA] Using '{g1}' as reference group (baseline) vs '{g2}'")
        else:
            print(f"  [LIMMA] No reference_group specified, using alphabetical order: '{g1}' (baseline) vs '{g2}'")

        # Align matrix with condition
        mat = mat.loc[:, cond.index]

        # Check for single replicates
        g1_count = (cond == g1).sum()
        g2_count = (cond == g2).sum()
        if g1_count == 1 and g2_count == 1:
            print("  [WARNING] Only 1 replicate per group. Limma requires n≥2.")
            raise ValueError("Insufficient replicates for limma (n=1 per group)")

        # Create design matrix
        design_df = pd.DataFrame({
            g1: (cond == g1).astype(int),
            g2: (cond == g2).astype(int)
        }, index=cond.index)

        # --- FILTER INSUFFICIENT DATA ---
        g1_samples = design_df[design_df[g1] == 1].index
        g2_samples = design_df[design_df[g2] == 1].index

        n_valid_g1 = mat[g1_samples].notna().sum(axis=1)
        n_valid_g2 = mat[g2_samples].notna().sum(axis=1)

        # [STRICT FILTER] Require at least 2 valid values in BOTH groups.
        # This is non-negotiable for Limma. If n=1, variance is undefined.
        mask_quantifiable = (n_valid_g1 >= 2) & (n_valid_g2 >= 2)

        mat_filtered = mat.loc[mask_quantifiable].copy()

        n_filtered = len(mat) - len(mat_filtered)
        if n_filtered > 0:
            print(f"  [LIMMA] Filtered {n_filtered} proteins (n < 2 in at least one group).")

        if mat_filtered.empty:
            raise ValueError("No quantifiable proteins remaining (n < 2 in all comparisons).")

        # --- ATOMIC R EXECUTION ---
        # [FIX] Use ONLY pandas2ri (not numpy2ri) to prevent recarray conversion.
        # numpy2ri + pandas2ri together cause converter conflicts where numpy wins,
        # producing a recarray instead of DataFrame.

        with localconverter(ro.default_converter + pandas2ri.converter):
            # Push data to R global environment
            ro.globalenv["py_mat"] = mat_filtered
            ro.globalenv["py_design"] = design_df
            ro.globalenv["py_ids"] = ro.StrVector(mat_filtered.index.tolist())
            ro.globalenv["py_g1"] = g1
            ro.globalenv["py_g2"] = g2

        # Run entire limma workflow in R (no converters active = no interference)
        r_script = """
        suppressPackageStartupMessages(library(limma))

        # 1. Convert to matrices and set row names
        mat <- as.matrix(py_mat)
        design <- as.matrix(py_design)
        rownames(mat) <- py_ids

        # 2. Linear model fit
        fit <- lmFit(mat, design)

        # 3. Build contrast safely in R (handles special characters)
        contrast_formula <- paste0("`", py_g2, "`", " - ", "`", py_g1, "`")

        # 4. Make contrast matrix - using colnames(design) for levels
        cm <- makeContrasts(contrasts=contrast_formula, levels=colnames(design))

        # 5. Fit contrasts and run empirical Bayes
        fit2 <- contrasts.fit(fit, cm)
        fit2 <- eBayes(fit2)

        # 6. Extract results
        result_table <- topTable(fit2, number=Inf, sort.by="none")
        """

        ro.r(r_script)

        # Pull final result (only pandas2ri active = guaranteed DataFrame, not recarray)
        with localconverter(ro.default_converter + pandas2ri.converter):
            results = ro.conversion.rpy2py(ro.globalenv["result_table"])

        # --- DATA INTEGRITY CHECKS ---
        if len(results) != len(mat_filtered):
            raise ValueError(f"CRITICAL: Limma returned {len(results)} rows, expected {len(mat_filtered)}.")

        # Verify we got a DataFrame, not a recarray
        if not isinstance(results, pd.DataFrame):
            raise ValueError(f"CRITICAL: Expected DataFrame, got {type(results).__name__}")

        # Check protein IDs match (warn if mismatch, only fail if counts differ)
        if set(results.index) != set(mat_filtered.index):
            print("  [WARNING] Limma result IDs don't exactly match input (R may have sanitized names)")
            missing = set(mat_filtered.index) - set(results.index)
            extra = set(results.index) - set(mat_filtered.index)
            if missing:
                print(f"  [WARNING] Missing IDs: {list(missing)[:5]}" + (" ..." if len(missing) > 5 else ""))
            if extra:
                print(f"  [WARNING] Extra IDs: {list(extra)[:5]}" + (" ..." if len(extra) > 5 else ""))
            # Only fail if counts mismatch (reordering is OK, loss is not)
            if len(results) != len(mat_filtered):
                raise ValueError("CRITICAL: Protein ID count mismatch after limma")

        # --- POST-PROCESS & REINDEX ---
        results = results.rename(columns={
            'logFC': 'log2FC',
            'P.Value': 'pvalue',
            'adj.P.Val': 'qvalue'
        })

        results = results.reindex(mat.index)
        results.insert(0, 'Feature', results.index)
        results.insert(1, 'GroupA', g1)
        results.insert(2, 'GroupB', g2)

        results["significant"] = (results["qvalue"] <= q_threshold) & (results["log2FC"].abs() >= log2fc_threshold)
        n_limma_sig = int(results["significant"].sum())
        print(f"  [LIMMA] Tested: {len(mat_filtered)} proteins, Significant: {n_limma_sig}")

        final_cols = ["Feature", "GroupA", "GroupB", "log2FC", "AveExpr", "pvalue", "qvalue", "significant"]
        return results[final_cols]

    except ValueError as e:
        if "CRITICAL" in str(e):
            raise e
        print(f"  [WARNING] limma execution failed: {str(e)}")
        print(f"  [WARNING] Falling back to t-test method")
        return _perform_ttest_analysis(mat, run_condition, log2fc_threshold, q_threshold, reference_group)

    except Exception as e:
        print(f"  [WARNING] limma execution failed: {str(e)}")
        print(f"  [WARNING] Falling back to t-test method")
        return _perform_ttest_analysis(mat, run_condition, log2fc_threshold, q_threshold, reference_group)


def display_path(p: Path) -> str:
    """Show Windows-style path; prefer .\\relative if shorter and on same drive."""
    p = Path(p)
    try:
        abs_p = p.resolve()
        cwd = Path.cwd().resolve()
        if abs_p.drive == cwd.drive:  # only make relative on same drive (Windows)
            rel = abs_p.relative_to(cwd)
            rel_str = f".\\{str(rel)}".replace("/", "\\")
            if len(rel_str) < len(str(abs_p)):
                return rel_str
        return str(abs_p).replace("/", "\\")
    except Exception:
        return str(p).replace("/", "\\")


def resolve_raw_files(raw_dir: Path, glob_pattern: str) -> List[Path]:
    """
    Return all RAW/DIA files in a folder based on the glob pattern.
    Supports: .raw, .mzML, .mzML.gz, .wiff, .d (folder-based format)

    First tries the user's glob pattern, then falls back to known extensions if no results.
    """
    raw_dir = Path(raw_dir)
    if not raw_dir.exists():
        return []

    # First try user's glob pattern
    out: List[Path] = []
    if glob_pattern:
        # For glob, handle both files and .d directories
        out = [p for p in raw_dir.glob(glob_pattern)
               if p.is_file() or (p.is_dir() and p.suffix.lower() == '.d')]

    # Fallback to known extensions if glob yields nothing
    if not out:
        exts = (".raw", ".mzml", ".mzml.gz", ".wiff")  # Added .wiff
        for p in raw_dir.iterdir():
            if p.is_file() and p.name.lower().endswith(exts):
                out.append(p)
            elif p.is_dir() and p.suffix.lower() == '.d':  # Handle .d folders
                out.append(p)

    return sorted(out, key=lambda x: x.name.lower())


def validate_and_display_config():
    """Validate configuration and display comprehensive settings in a single formatted output."""
    errors: list[str] = []
    warnings_msgs: list[str] = []

    # === VALIDATION LOGIC ===
    # Validate DIA-NN-related settings only when running DIA-NN search
    if STARTING_POINT == "raw_files":
        # Validate DIA-NN path
        if not Path(DIANN_PATH).exists():
            errors.append(
                f"DIA-NN not found at: {display_path(Path(DIANN_PATH))}\n"
                f"  -> Install from: https://github.com/vdemichev/DiaNN and set DIANN_PATH"
            )

        # Validate search mode (exactly one of FASTA or LIBRARY must be set)
        if (FASTA_FILE is None) == (LIBRARY_FILE is None):
            errors.append(
                "Search mode misconfigured. Choose exactly ONE:\n"
                "  -> Library-free: Set FASTA_FILE, leave LIBRARY_FILE = None\n"
                "  -> Library-based: Set LIBRARY_FILE, leave FASTA_FILE = None"
            )
        else:
            # Check that the specified file exists
            if FASTA_FILE is not None and not Path(FASTA_FILE).exists():
                errors.append(f"FASTA file not found: {display_path(Path(FASTA_FILE))}")
            if LIBRARY_FILE is not None and not Path(LIBRARY_FILE).exists():
                errors.append(f"Library file not found: {display_path(Path(LIBRARY_FILE))}")

    # Validate design file (required for both starting points)
    if not Path(DESIGN_PATH).exists():
        errors.append(
            f"Design file not found: {display_path(Path(DESIGN_PATH))}\n"
            f"  -> Provide CSV with columns: Filename,Sample,Condition"
        )

    # Validate STARTING_POINT
    valid_starting_points = {"raw_files", "diann_output"}
    if STARTING_POINT not in valid_starting_points:
        errors.append(
            f"STARTING_POINT must be one of: {valid_starting_points}\n"
            f"  -> Current value: '{STARTING_POINT}'"
        )

    # Validate LIBRARY_MODE
    valid_library_modes = {"single_pass", "two_pass"}
    if LIBRARY_MODE not in valid_library_modes:
        errors.append(
            f"LIBRARY_MODE must be one of: {valid_library_modes}\n"
            f"  -> Current value: '{LIBRARY_MODE}'"
        )

    # Validate QUANT_SOURCE
    valid_quant_sources = {"pg_matrix", "main_report"}
    if QUANT_SOURCE not in valid_quant_sources:
        errors.append(
            f"QUANT_SOURCE must be one of: {valid_quant_sources}\n"
            f"  -> Current value: '{QUANT_SOURCE}'"
        )

    # Check DIANN_GENERATE_MATRICES when using matrix mode with raw files
    if QUANT_SOURCE == "pg_matrix" and STARTING_POINT == "raw_files" and not DIANN_GENERATE_MATRICES:
        errors.append(
            "QUANT_SOURCE='pg_matrix' with STARTING_POINT='raw_files' requires DIANN_GENERATE_MATRICES=True\n"
            "  -> Set DIANN_GENERATE_MATRICES=True in configuration"
        )

    # Check matrix file exists when reusing in matrix mode
    if QUANT_SOURCE == "pg_matrix" and STARTING_POINT == "diann_output":
        matrix_file = OUT_DIR / "diann_report.pg_matrix.tsv"
        if not matrix_file.exists():
            errors.append(
                f"QUANT_SOURCE='pg_matrix' with STARTING_POINT='diann_output' requires existing matrix file\n"
                f"  -> File not found: {display_path(matrix_file)}\n"
                f"  -> Either:\n"
                f"     1. Set STARTING_POINT='raw_files' to generate matrix, OR\n"
                f"     2. Ensure pg_matrix.tsv exists from previous DIA-NN run, OR\n"
                f"     3. Set QUANT_SOURCE='main_report' to use parquet file instead"
            )

    # Check for report when starting from report
    if STARTING_POINT == "diann_output":
        report_full_path = OUT_DIR / REPORT_FILE
        report_base_dir = report_full_path.parent
        report_specified = report_full_path

        # Common report naming patterns DIA-NN might use
        possible_names = [
            report_specified.stem,
            "diann_report",
            "report",
            "Report",
        ]

        # Check both .tsv and .parquet extensions
        possible_extensions = [".tsv", ".parquet"]

        found_reports = []
        for name in possible_names:
            for ext in possible_extensions:
                candidate = report_base_dir / (name + ext)
                if candidate.exists():
                    found_reports.append(candidate)

        if not found_reports:
            errors.append(
                f"STARTING_POINT='diann_output' but no report found in: {display_path(report_base_dir)}\n"
                f"  Looked for: {', '.join([n + '{.tsv,.parquet}' for n in set(possible_names)])}\n"
                f"  -> Either:\n"
                f"     1. Set STARTING_POINT='raw_files' to run DIA-NN first, OR\n"
                f"     2. Ensure a DIA-NN report exists at the specified location"
            )
        elif len(found_reports) > 1:
            warnings_msgs.append(
                f"Multiple reports found: {', '.join([p.name for p in found_reports])}\n"
                f"  -> Will use: {display_path(found_reports[0])}"
            )

    # Print errors and raise if any
    if errors:
        print("[ERROR] CONFIGURATION ERRORS:")
        for e in errors:
            print("  " + e)
        raise ValueError("Fix configuration errors before proceeding.")

    if warnings_msgs:
        print("[WARNING] CONFIGURATION WARNINGS:")
        for w in warnings_msgs:
            print("  " + w)

    # === GATHER DISPLAY INFORMATION ===
    # Count RAW files
    try:
        raw_files = resolve_raw_files(RAW_DIR, RAW_GLOB)
        raw_count = len(raw_files)
    except Exception as e:
        print(f"[WARNING] Could not count RAW files: {e}")
        raw_count = 0

    # Read design file stats
    try:
        design = pd.read_csv(DESIGN_PATH)
        n_samples = len(design)
        n_conditions = design['Condition'].nunique() if 'Condition' in design.columns else 0
    except Exception:
        n_samples = 0
        n_conditions = 0

    # === FORMATTED OUTPUT ===
    print("\n" + "="*70)
    print("CONFIGURATION VALIDATION & PRE-FLIGHT CHECKLIST")
    print("="*70)
    print(f"DIA-NN:         {display_path(Path(DIANN_PATH))}")
    print(f"Input:          {display_path(Path(RAW_DIR))} ({raw_count} files matching '{RAW_GLOB}')")
    print(f"Output (DIA-NN):    {display_path(Path(OUT_DIR))}")
    print(f"Output (Results):   {display_path(Path(RESULTS_DIR))}")
    print(f"Design:         {display_path(Path(DESIGN_PATH))} ({n_samples} samples, {n_conditions} conditions)")
    print()
    print("DIA-NN Search:")
    print(f"  Starting point:   {STARTING_POINT}")
    print(f"  Search mode:      {'Library-free (FASTA)' if LIBRARY_FILE is None else 'Library-based'}")
    if LIBRARY_FILE is None:
        print(f"  Library mode:     {LIBRARY_MODE}")
    print(f"  Threads:          {DIANN_THREADS}")
    print(f"  FDR:              {DIANN_FDR}")
    print(f"  MBR:              {DIANN_MBR}")
    print()
    print("Python Analysis:")
    print(f"  Quant source:     {QUANT_SOURCE}")
    if QUANT_SOURCE == "main_report":
        print(f"  Filtering FDR:    {FILTERING_FDR} (protein-level)")
        print(f"  Filter precursors: {FILTER_PRECURSORS}")
    print(f"  Reference:        {REFERENCE_GROUP if REFERENCE_GROUP else '(None - alphabetical order)'}")
    print("="*70 + "\n")


# Pattern to identify contaminant/decoy proteins (CONT_, CON__, REV_, DECOY_)
_contam_pat = re.compile(r'^(?:CONT_|CON__|REV_|REV__|DECOY_)', re.IGNORECASE)

def _looks_like_path_or_raw(s: str) -> bool:
    s2 = str(s).strip()
    return ("\\" in s2) or ("/" in s2) or bool(re.search(r'\.(raw|mzml|mzxml|wiff|d)$', s2, flags=re.IGNORECASE))

def extract_sample_basename(filename: str) -> str:
    """
    Extract the sample basename (stem) from a filename.

    Removes the last extension only (suitable for .raw, .mzML, .wiff, .d files).
    Note: Does not handle double extensions like .mzML.gz (only removes .gz).

    Args:
        filename: The filename or path to extract basename from

    Returns:
        The basename without directory or last extension

    Examples:
        extract_sample_basename("C:/Data/2024_Sample_A.raw") -> "2024_Sample_A"
        extract_sample_basename("sample.mzML") -> "sample"
        extract_sample_basename("sample.mzML.gz") -> "sample.mzML"  # Note: keeps .mzML
    """
    # Simply return the 'stem' (filename without last extension)
    # This aligns with standard design files where users list "File1" for "File1.raw"
    return Path(str(filename)).stem


def write_text(p: Path, s: str):
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        f.write(s)


def safe_log2(x):
    """Log2 transform preserving pandas type (0→NaN before log)."""
    if isinstance(x, pd.DataFrame):
        return x.replace(0, np.nan).apply(np.log2)
    if isinstance(x, pd.Series):
        return x.replace(0, np.nan).apply(np.log2)
    return np.log2(x)


def normalize_matrix(mat: pd.DataFrame, mode: str = "median", return_factors: bool = False):
    """Between-sample normalization. Returns DataFrame or (DataFrame, factors) if return_factors=True."""
    assert isinstance(mat, pd.DataFrame), "normalize_matrix expects a pandas DataFrame"
    if mode == "median":
        # For log-scale data: center each sample by subtracting its median
        factors = mat.median(axis=0)
        global_median = np.nanmedian(factors.values)
        # Center to global median
        norm = mat.subtract(factors - global_median, axis=1)
        # Collapsed verbose details: just show range instead of full dict
        shifts = factors - global_median
        print(f"  [NORMALIZE] Median shifts: range [{shifts.min():.2f}, {shifts.max():.2f}]")
        scale = factors - global_median
    else:
        norm = mat.copy()
        scale = pd.Series(0.0, index=mat.columns)
    return (norm, scale) if return_factors else norm


class ProgressTracker:
    """Step-duration progress tracking (no progress bar, shows individual step times)."""
    def __init__(self):
        self.pipeline_start_time = None
        self.step_start_time = None

    def start(self, steps: list[str]):
        """Initialize pipeline timing (steps list ignored in new design)."""
        self.pipeline_start_time = time.time()
        self.step_start_time = time.time()

    def update(self, step_name: str):
        """Print [DONE] message with step duration and blank line after."""
        step_duration = time.time() - self.step_start_time
        print(f"[DONE] {step_name} ({step_duration:.1f}s)")
        print()  # Blank line for spacing
        # Reset for next step
        self.step_start_time = time.time()

    def total_elapsed(self):
        """Return total pipeline elapsed time."""
        return (time.time() - (self.pipeline_start_time or time.time()))




# %%
# [5] DIA-NN I/O

def _validate_input_paths(diann_path: str, files: Sequence[str]):
    p = Path(diann_path)
    if not p.exists():
        raise FileNotFoundError(f"DIANN_PATH not found: {p}")
    if not files:
        raise FileNotFoundError("No RAW files found. Check RAW_DIR and RAW_GLOB.")
    for f in files:
        if not Path(f).exists():
            raise FileNotFoundError(f"Missing RAW: {f}")


def _validate_design(design: pd.DataFrame, expected_samples: list[str]):
    """
    Validates design file. Now enforces explicit 'Filename' mapping.
    """
    # 1. Check for required columns
    required = {"Sample", "Condition", "Filename"}
    missing = required - set(design.columns)
    if missing:
        raise ValueError(
            f"Design file missing required columns: {sorted(missing)}\n"
            f"Expected: 'Filename', 'Sample', 'Condition'\n"
            f"  -> 'Filename': The raw file name (e.g., '2024_Control_A') matching the data.\n"
            f"  -> 'Sample': Your readable name for plots (e.g., 'Ctrl_1')."
        )

    # 2. Check for duplicate Filenames
    if design["Filename"].duplicated().any():
        dups = design.loc[design["Filename"].duplicated(), "Filename"].unique()
        raise ValueError(f"Design file contains duplicate Filenames: {list(dups)}")

    # 3. Check for duplicate Sample display names
    if design["Sample"].duplicated().any():
        dups = design.loc[design["Sample"].duplicated(), "Sample"].unique()
        raise ValueError(f"Design file contains duplicate Sample display names: {list(dups)}")

    # 4. Check for null/empty Condition values
    null_cond = design["Condition"].isna()
    empty_cond = design["Condition"].astype(str).str.strip() == ""
    if (null_cond | empty_cond).any():
        invalid_count = (null_cond | empty_cond).sum()
        raise ValueError(
            f"Design file contains {invalid_count} empty or null Condition values!\n"
            "Every sample must have a valid Condition (e.g., 'Control', 'Treatment')."
        )

    # 5. Check for matching files
    # Note: expected_samples here are the column headers from the matrix (the file stems)
    design_files = set(design["Filename"].astype(str))
    matrix_files = set(expected_samples)

    # intersection: files in both design and matrix
    matched = design_files.intersection(matrix_files)

    if not matched:
        raise ValueError(
            "No matching files found between Design 'Filename' and Data!\n"
            "Check that your 'Filename' column in design.csv matches the raw file names (without .raw)."
        )

    # 6. Check that matched samples have at least 2 different conditions
    matched_design = design[design["Filename"].isin(matched)]
    unique_conditions = matched_design["Condition"].nunique()

    if unique_conditions < 2:
        raise ValueError(
            f"Need at least 2 different conditions for differential analysis.\n"
            f"Found only {unique_conditions}: {list(matched_design['Condition'].unique())}"
        )

    print(f"[VALIDATE_DESIGN] [OK] {len(matched)} files matched, {unique_conditions} conditions.")


def clean_old_logs(log_dir: Path, keep_last: int = 5):
    """Keep at most keep_last recent diann_*.log files in log_dir."""
    try:
        logs = sorted((p for p in Path(log_dir).glob('diann_*.log')), key=lambda p: p.stat().st_mtime, reverse=True)
        for p in logs[keep_last:]:
            try:
                p.unlink()
            except Exception:
                pass
    except Exception:
        pass


def run_diann(diann_path: str, files: Sequence[str], out_dir: Path,
              use_library_free: bool = True,             # kept for API stability
              library: Optional[Path] = None,
              fasta_file: Optional[Path] = None,
              threads: int = 8,
              fdr: float = 0.01,
              report_file: str = "diann_report.parquet",
              extra_args: Optional[Sequence[str]] = None) -> Path:
    """
    Execute DIA-NN and return the path to the produced *main* report.

    Implements configurable library-free workflow based on LIBRARY_MODE:

    SINGLE-PASS MODE (default, recommended):
    - One command with --fasta, --fasta-search, --predictor, and raw files
    - Generates library in-memory and quantifies in one step (fastest)
    - Optionally saves library to disk if SAVE_LIBRARY=True

    TWO-PASS MODE (advanced, for library reuse):
    - Pass 1: Generate library (--fasta, --fasta-search, --predictor, NO raw files)
    - Pass 2: Quantify using generated library (--lib, raw files)

    LIBRARY-BASED MODE:
    - Single pass using pre-built spectral library

    Robustness:
      - multiple --f (no semicolons)
      - 2.2.0 library-free flags
      - Correct library filename (library.predicted.speclib)
      - Returns the specifically requested report file
    """
    out_dir = Path(out_dir)
    logs = out_dir / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    clean_old_logs(logs, keep_last=5)

    # DIA-NN 2.0+ creates .parquet output (even if .tsv extension specified)
    report = out_dir / report_file

    # Detect library-free mode (no library provided but FASTA available)
    is_library_free = (library is None and fasta_file is not None)

    # Build extra_args from explicit config parameters (hybrid mode)
    extra_args_list = []

    # Digestion parameters
    if DIANN_PROTEASE is not None:
        extra_args_list += ["--cut", DIANN_PROTEASE]
    if DIANN_MISSED_CLEAVAGES is not None:
        extra_args_list += ["--missed-cleavages", str(DIANN_MISSED_CLEAVAGES)]

    # Modifications
    if DIANN_FIXED_MODIFICATIONS is not None:
        extra_args_list += ["--fixed-mod", DIANN_FIXED_MODIFICATIONS]
    if DIANN_VARIABLE_MODIFICATIONS is not None:
        extra_args_list += ["--var-mod", DIANN_VARIABLE_MODIFICATIONS]

    # Instrument-specific settings
    if DIANN_MASS_ACC is not None:
        extra_args_list += ["--mass-acc", str(DIANN_MASS_ACC)]
    if DIANN_MS1_ACCURACY is not None:
        extra_args_list += ["--ms1-accuracy", str(DIANN_MS1_ACCURACY)]

    # Boolean flags
    if DIANN_GENERATE_MATRICES:
        extra_args_list += ["--matrices"]
    if DIANN_MBR:
        extra_args_list += ["--reanalyse"]

    # Free-form override (comes last so it can override explicit params)
    if DIANN_EXTRA_ARGS:
        extra_args_list += shlex.split(DIANN_EXTRA_ARGS)

    # Merge with any extra_args passed to function (for backward compatibility)
    if extra_args is not None:
        extra_args_list = list(extra_args) + extra_args_list

    if is_library_free:
        # LIBRARY-FREE MODE: Choose workflow based on LIBRARY_MODE
        is_single_pass = (LIBRARY_MODE == "single_pass")

        if is_single_pass:
            # ============================================================
            # SINGLE-PASS MODE (default, recommended)
            # ============================================================
            print("  [DIA-NN] Library-free mode detected")
            print(f"  [DIA-NN] Library mode: {LIBRARY_MODE} (recommended)")
            print("  [DIA-NN] Generating library and quantifying in one step...")
            if SAVE_LIBRARY:
                print(f"  [DIA-NN] Library will be saved to: library.predicted.speclib")
            else:
                print("  [DIA-NN] Library will be generated in-memory only")

            # Single command with everything
            cmd = [str(diann_path)]

            # Add raw files
            for f in files:
                cmd += ["--f", str(f)]

            # Add FASTA and library-generation flags
            cmd += [
                "--fasta", str(fasta_file),
                "--fasta-search",
                "--predictor",
            ]

            # Optionally save library to disk
            if SAVE_LIBRARY:
                # Use base name "library" - DIA-NN will add .predicted.speclib
                cmd += ["--out-lib", str(out_dir / "library")]

            # Add output report (DIA-NN 2.0+ ignores extension and creates .parquet)
            cmd += [
                "--out", str(report),
                "--qvalue", str(DIANN_FDR),
                "--threads", str(DIANN_THREADS)
            ]

            # Add extra args
            if extra_args_list:
                cmd += extra_args_list

            # Write command to log
            write_text(logs / "diann_command.txt", " ".join(shlex.quote(c) for c in cmd))

            # Execute DIA-NN
            ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
            log_out = logs / f"diann_stdout_{ts}.log"
            log_err = logs / f"diann_stderr_{ts}.log"

            with log_out.open("w", encoding="utf-8") as fo, log_err.open("w", encoding="utf-8") as fe:
                proc = subprocess.run(cmd, stdout=fo, stderr=fe, check=False, shell=False, cwd=str(out_dir))

            if proc.returncode != 0:
                raise RuntimeError(f"DIA-NN single-pass failed (exit {proc.returncode}). See logs in {display_path(logs)}")

            print("  [DIA-NN] Analysis complete")

            # Verify library was saved if requested
            if SAVE_LIBRARY:
                library_path = out_dir / "library.predicted.speclib"
                if library_path.exists():
                    print(f"  [DIA-NN] Library saved: {display_path(library_path)}")
                else:
                    print(f"  [WARNING] Library saving was requested but file not found: {display_path(library_path)}")

        else:
            # ============================================================
            # TWO-PASS MODE (advanced, for library reuse)
            # ============================================================
            print("  [DIA-NN] Library-free mode detected")
            print(f"  [DIA-NN] Library mode: {LIBRARY_MODE} (advanced)")

            # --- PASS 1: Generate library WITHOUT quantifying ---
            print("  [DIA-NN] Pass 1: Generating spectral library (no quantification)...")

            cmd1 = [str(diann_path)]

            # CRITICAL FIX: Do NOT include raw files in Pass 1
            # This prevents quantification during library generation

            cmd1 += [
                "--fasta", str(fasta_file),
                "--fasta-search",
                "--predictor",
                "--out-lib", str(out_dir / "library"),  # Fixed: use "library" instead of "predicted"
                "--qvalue", str(DIANN_FDR),
                "--threads", str(DIANN_THREADS)
            ]
            if extra_args_list:
                cmd1 += extra_args_list

            write_text(logs / "diann_command_pass1.txt", " ".join(shlex.quote(c) for c in cmd1))

            ts1 = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
            log_out1 = logs / f"diann_stdout_pass1_{ts1}.log"
            log_err1 = logs / f"diann_stderr_pass1_{ts1}.log"

            with log_out1.open("w", encoding="utf-8") as fo, log_err1.open("w", encoding="utf-8") as fe:
                proc1 = subprocess.run(cmd1, stdout=fo, stderr=fe, check=False, shell=False, cwd=str(out_dir))

            if proc1.returncode != 0:
                raise RuntimeError(f"DIA-NN Pass 1 (library generation) failed (exit {proc1.returncode}). See logs in {display_path(logs)}")

            # Find the generated library - Fixed: expect library.predicted.speclib
            library_path = out_dir / "library.predicted.speclib"
            if not library_path.exists():
                # Fallback: search for any .predicted.speclib file
                predicted_libs = sorted(out_dir.glob("*.predicted.speclib"), key=lambda p: p.stat().st_mtime, reverse=True)
                if predicted_libs:
                    library_path = predicted_libs[0]
                else:
                    raise FileNotFoundError(
                        f"DIA-NN Pass 1 completed but no predicted library found.\n"
                        f"Expected: {display_path(library_path)} or *.predicted.speclib\n"
                        f"Check DIA-NN logs in: {display_path(logs)}"
                    )

            print(f"  [DIA-NN] Pass 1 complete. Library saved to: {display_path(library_path)}")

            # --- PASS 2: Quantify using the generated library ---
            print("  [DIA-NN] Pass 2: Quantifying with generated library...")

            cmd2 = [str(diann_path)]

            # Add raw files for quantification
            for f in files:
                cmd2 += ["--f", str(f)]

            # Use the generated library
            cmd2 += [
                "--lib", str(library_path),
            ]

            # Pass 2: Always include FASTA for protein inference
            if fasta_file:
                cmd2.append("--fasta")
                cmd2.append(str(fasta_file))

            cmd2 += [
                "--out", str(report),
                "--qvalue", str(DIANN_FDR),
                "--threads", str(DIANN_THREADS)
            ]
            # Note: NO --fasta-search or --predictor in pass 2
            if extra_args_list:
                cmd2 += extra_args_list

            write_text(logs / "diann_command_pass2.txt", " ".join(shlex.quote(c) for c in cmd2))

            ts2 = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
            log_out2 = logs / f"diann_stdout_pass2_{ts2}.log"
            log_err2 = logs / f"diann_stderr_pass2_{ts2}.log"

            with log_out2.open("w", encoding="utf-8") as fo, log_err2.open("w", encoding="utf-8") as fe:
                proc2 = subprocess.run(cmd2, stdout=fo, stderr=fe, check=False, shell=False, cwd=str(out_dir))

            if proc2.returncode != 0:
                raise RuntimeError(f"DIA-NN Pass 2 (quantification) failed (exit {proc2.returncode}). See logs in {display_path(logs)}")

            print("  [DIA-NN] Pass 2 complete")

    else:
        # ============================================================
        # LIBRARY-BASED MODE: Single pass with pre-built library
        # ============================================================
        cmd = [str(diann_path)]
        for f in files:
            cmd += ["--f", str(f)]

        if library is not None:
            cmd += ["--lib", str(library)]
        else:
            if fasta_file is None:
                raise FileNotFoundError(
                    "No spectral library and no FASTA provided. "
                    "Provide LIBRARY_FILE or FASTA_FILE for library-free analysis."
                )
            # This shouldn't happen anymore due to is_library_free check,
            # but keeping for compatibility
            cmd += ["--fasta", str(fasta_file), "--fasta-search", "--predictor"]

        cmd += ["--out", str(report), "--qvalue", str(DIANN_FDR), "--threads", str(DIANN_THREADS)]

        if extra_args_list:
            cmd += extra_args_list

        write_text(logs / "diann_command.txt", " ".join(shlex.quote(c) for c in cmd))

        ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        log_out = logs / f"diann_stdout_{ts}.log"
        log_err = logs / f"diann_stderr_{ts}.log"

        with log_out.open("w", encoding="utf-8") as fo, log_err.open("w", encoding="utf-8") as fe:
            proc = subprocess.run(cmd, stdout=fo, stderr=fe, check=False, shell=False, cwd=str(out_dir))

        if proc.returncode != 0:
            raise RuntimeError(f"DIA-NN failed (exit {proc.returncode}). See logs in {display_path(logs)}")

    # DIA-NN 2.0+ creates .parquet output
    if report.exists() and report.stat().st_size > 0:
        return report

    # If report doesn't exist, raise error
    raise FileNotFoundError(
        f"DIA-NN reported success but expected report file not found.\n"
        f"Expected: {display_path(report)}\n"
        f"Check DIA-NN logs in: {display_path(logs)}"
    )


# %%
# [6] Data Loading & Standardization

def load_report(p: str) -> pd.DataFrame:
    path = Path(p)
    print("  [LOAD]", display_path(path))
    if path.suffix.lower() == ".parquet":
        df = pd.read_parquet(path)  # requires pyarrow (already in your env)
    else:
        df = pd.read_csv(path, sep="\t")
    print(f"  [LOAD] {len(df.columns)} columns, {len(df)} rows")
    return df


def validate_report_matches_raws(df: pd.DataFrame, expected_raw_files: List[Path]) -> None:
    """
    Validate that the report's Run column matches the expected RAW files.
    This prevents analyzing a report from a different experiment.
    
    Args:
        df: The loaded DIA-NN report DataFrame
        expected_raw_files: List of RAW file paths that were supposed to be analyzed
    
    Raises:
        ValueError: If the report doesn't match the expected RAW files
    """
    # Check if the report has a Run column
    if "Run" not in df.columns:
        raise ValueError("Report is missing 'Run' column - this doesn't look like a DIA-NN report")
    
    # Extract unique runs from the report
    report_runs = df["Run"].unique()
    
    # Normalize report runs to basenames (handle path-like strings)
    report_basenames = set()
    for run in report_runs:
        run_str = str(run).strip()
        if _looks_like_path_or_raw(run_str):
            # Extract basename without extension - FIXED: use extract_sample_basename
            basename = extract_sample_basename(run_str)
        else:
            # Already a basename
            basename = run_str
        report_basenames.add(basename)
    
    # Normalize expected RAW files to basenames - FIXED: use extract_sample_basename
    expected_basenames = set()
    for raw_file in expected_raw_files:
        basename = extract_sample_basename(raw_file)
        expected_basenames.add(basename)
    
    # Compare the sets
    missing_in_report = expected_basenames - report_basenames
    extra_in_report = report_basenames - expected_basenames
    
    # Build error message if there's a mismatch
    if missing_in_report or extra_in_report:
        error_msg = ["Report does not match expected RAW files!"]
        error_msg.append(f"\nExpected {len(expected_basenames)} files from RAW_DIR")
        error_msg.append(f"Report contains {len(report_basenames)} unique runs")
        
        if missing_in_report:
            error_msg.append(f"\n[ERROR] Missing in report (files not analyzed):")
            for f in sorted(missing_in_report)[:10]:  # Show first 10
                error_msg.append(f"   - {f}")
            if len(missing_in_report) > 10:
                error_msg.append(f"   ... and {len(missing_in_report)-10} more")
        
        if extra_in_report:
            error_msg.append(f"\n[ERROR] Extra in report (from different experiment?):")
            for f in sorted(extra_in_report)[:10]:  # Show first 10
                error_msg.append(f"   - {f}")
            if len(extra_in_report) > 10:
                error_msg.append(f"   ... and {len(extra_in_report)-10} more")
        
        error_msg.append("\n💡 This report appears to be from a different experiment!")
        error_msg.append("   Either re-run DIA-NN or point to the correct RAW_DIR")
        
        raise ValueError("\n".join(error_msg))
    
    # If we get here, the report matches
    print(f"  [VALIDATE] [OK] Report matches all {len(expected_basenames)} expected RAW files")


def resolve_long_format_columns(df: pd.DataFrame) -> Dict[str, str]:
    """Map raw column names to standard names used downstream."""
    mapping = {
        "Protein.Group": "Protein_Std",
        "Run": "Run_Std",
        "PG.MaxLFQ": "Intensity_Std",
        "Q.Value": "QPrec_Std",
        "PG.Q.Value": "QProt_Std",
    }
    print(f"  [RESOLVE] Mapped {len(mapping)} columns to standard names")
    return mapping


def standardize_columns(df: pd.DataFrame, std: Dict[str,str]) -> pd.DataFrame:
    """Rename DataFrame columns to standardized names defined by std mapping (raw → std)."""
    rename_map = {raw: std[raw] for raw in std if raw in df.columns}
    return df.rename(columns=rename_map)


def filter_fdr_and_contaminants(df: pd.DataFrame, std: Dict[str,str], fdr: float, filter_precursor_fdr: bool = False) -> pd.DataFrame:
    """
    Filter dataframe based on FDR thresholds and remove contaminants.
    
    Args:
        df: Input dataframe
        std: Column name mapping
        fdr: FDR threshold
        filter_precursor_fdr: If True, also filter on precursor-level FDR (for peptide-level analysis)
                             If False, only filter on protein-level FDR (for protein-level analysis)
    """
    d = standardize_columns(df, std)
    
    # Always apply protein-level FDR if available
    if "QProt_Std" in d.columns:
        before_prot = len(d)
        d = d[d["QProt_Std"] <= fdr]
        after_prot = len(d)
        print(f"  [FILTER] Filtering FDR (protein-level) <= {fdr}: {before_prot} → {after_prot} rows")

    # Only apply precursor-level FDR if requested (for peptide-level analysis)
    if filter_precursor_fdr and "QPrec_Std" in d.columns:
        before_prec = len(d)
        d = d[d["QPrec_Std"] <= fdr]
        after_prec = len(d)
        print(f"  [FILTER] Filtering FDR (precursor-level) <= {fdr}: {before_prec} → {after_prec} rows")
    elif not filter_precursor_fdr and "QPrec_Std" in d.columns:
        print(f"  [FILTER] Precursor-level filtering: disabled (FILTER_PRECURSORS=False)")

    # Remove contaminants
    if "Protein_Std" in d.columns:
        before = len(d)
        d = d[~d["Protein_Std"].astype(str).str.match(_contam_pat, na=False)]
        if before != len(d):
            print(f"  [FILTER] Contaminants removed: {before-len(d)} rows")

    print(f"  [FILTER] Final count: {len(d)} rows")
    return d


def create_matrix_from_long(df: pd.DataFrame, std: Dict[str, str], feature_level: str = "protein") -> Tuple[pd.DataFrame, Optional[Dict[str, Any]]]:
    """
    Pivot DIA-NN long-format table to features × runs matrix.

    Requires (after standardization):
      - Run_Std, Protein_Std, Intensity_Std

    Returns:
      - Matrix (features × runs)
      - Duplicate info dict (if duplicates found, else None)
    """
    d = standardize_columns(df, std).copy()

    required = {"Run_Std", "Protein_Std", "Intensity_Std"}
    missing = sorted(required - set(d.columns))
    if missing:
        raise ValueError(
            "Loaded file doesn't look like the main quant report "
            f"(missing {missing}). Make sure we picked 'diann_report.parquet' or the long 'report.tsv', "
            "not the '*stats.tsv'."
        )

    run_col, prot_col, inten_col = "Run_Std", "Protein_Std", "Intensity_Std"

    # Normalize run names (strip paths/.raw if present) - FIXED: use extract_sample_basename
    d[run_col] = d[run_col].astype(str).apply(lambda s: extract_sample_basename(s) if _looks_like_path_or_raw(s) else s)

    # Ensure numeric intensities
    d[inten_col] = pd.to_numeric(d[inten_col], errors="coerce")

    # Check for duplicates BEFORE pivot and export if found
    duplicates = d.duplicated(subset=[prot_col, run_col], keep=False)
    n_duplicates = duplicates.sum()
    duplicate_info = None  # Will store info for export and summary
    if n_duplicates > 0:
        # Count unique duplicate pairs and prepare export data
        duplicate_pairs = d[duplicates].groupby([prot_col, run_col]).size().reset_index(name='Count')
        duplicate_info = {
            'n_unique_pairs': len(duplicate_pairs),
            'duplicate_df': duplicate_pairs
        }

    # Pivot to feature × run (aggfunc="mean" automatically averages duplicates)
    mat = d.pivot_table(index=prot_col, columns=run_col, values=inten_col, aggfunc="mean")
    mat = mat.sort_index()

    print("  [MATRIX] shape:", mat.shape)
    return mat, duplicate_info


def load_precursor_counts_from_matrix(pr_matrix_path: Path, sample_cols: List[str]) -> Optional[Tuple[pd.Series, pd.Series]]:
    """
    Load precursor and peptide counts from pr_matrix.tsv (pg_matrix mode only).

    This enables peptide/precursor visualization even when using pg_matrix workflow.

    Args:
        pr_matrix_path: Path to diann_report.pr_matrix.tsv
        sample_cols: List of sample column names to match against

    Returns:
        Tuple of (peptide_counts, precursor_counts) as pd.Series indexed by sample names,
        or None if pr_matrix unavailable
    """
    if not pr_matrix_path.exists():
        return None

    try:
        df = pd.read_csv(pr_matrix_path, sep="\t")

        # Identify sample columns (same pattern as pg_matrix loading)
        quant_cols = [c for c in df.columns if any(c.lower().endswith(ext)
                      for ext in ['.raw', '.mzml', '.d', '.wiff'])]

        if not quant_cols:
            return None

        # Clean column names to match sample_cols from matrix
        quant_cols_clean = {c: extract_sample_basename(c) for c in quant_cols}

        # Count precursors (non-NaN per column)
        precursor_counts = {}
        for orig, clean in quant_cols_clean.items():
            if clean in sample_cols:
                precursor_counts[clean] = int(df[orig].notna().sum())

        # Count unique peptides per sample
        peptide_col = 'Modified.Sequence' if 'Modified.Sequence' in df.columns else 'Stripped.Sequence'
        if peptide_col not in df.columns:
            return None

        peptide_counts = {}
        for orig, clean in quant_cols_clean.items():
            if clean in sample_cols:
                # Count unique peptides with non-NaN values in this sample
                peptide_counts[clean] = int(df[df[orig].notna()][peptide_col].nunique())

        return (pd.Series(peptide_counts), pd.Series(precursor_counts))

    except Exception as e:
        print(f"  [WARNING] Could not load pr_matrix counts: {e}")
        return None


def load_quantification_data(
    source_type: str,
    out_dir: Path,
    report_file: str,
    fdr_cutoff: float,
    filter_precursor_fdr: bool,
    raw_dir: Optional[Path] = None,
    raw_glob: Optional[str] = None
) -> Tuple[pd.DataFrame, Optional[Dict[str, Any]], Optional[pd.DataFrame]]:
    """
    Load protein quantification data from either DIA-NN matrix or main report.

    Args:
        source_type: "pg_matrix" or "main_report"
        out_dir: Output directory containing DIA-NN files
        report_file: Name of report file (for main_report mode)
        fdr_cutoff: FDR threshold (only used in main_report mode)
        filter_precursor_fdr: Apply precursor-level FDR (only used in main_report mode)
        raw_dir: Raw file directory (for validation in main_report mode)
        raw_glob: Raw file glob pattern (for validation in main_report mode)

    Returns:
        Tuple of (protein_matrix, duplicate_info, df_filt, pr_counts)
        - protein_matrix: DataFrame with proteins as rows, samples as columns
        - duplicate_info: Dict with duplicate data (main_report mode only), None in pg_matrix mode
        - df_filt: Filtered long-format data (main_report mode only), None in pg_matrix mode
        - pr_counts: Tuple of (peptide_counts, precursor_counts) from pr_matrix (pg_matrix mode only), None in main_report mode
    """
    if source_type == "pg_matrix":
        # ============================================================
        # MATRIX MODE: Load pre-computed pg_matrix.tsv
        # ============================================================
        matrix_file = out_dir / "diann_report.pg_matrix.tsv"

        if not matrix_file.exists():
            raise FileNotFoundError(
                f"Matrix file not found: {display_path(matrix_file)}\n"
                f"Ensure DIANN_GENERATE_MATRICES=True and DIA-NN completed successfully.\n"
                f"Or set QUANT_SOURCE='main_report' to use main report file."
            )

        print(f"  [LOAD] Matrix mode: {display_path(matrix_file)}")
        df = pd.read_csv(matrix_file, sep="\t")

        # Extract protein IDs and intensity columns
        protein_col = "Protein.Group"

        # Sample columns are those ending with .raw, .mzML, .d, etc.
        sample_cols = [c for c in df.columns if any(c.lower().endswith(ext) for ext in ['.raw', '.mzml', '.d', '.wiff'])]

        if not sample_cols:
            raise ValueError(
                f"No sample columns found in {matrix_file.name}\n"
                f"Expected columns ending with .raw, .mzML, .d, or .wiff"
            )

        # Create matrix: proteins × samples
        mat = df.set_index(protein_col)[sample_cols].copy()

        # Clean column names (remove full paths, keep only basename)
        mat.columns = [extract_sample_basename(c) for c in mat.columns]

        print(f"  [MATRIX] Loaded from pg_matrix.tsv: {mat.shape[0]} proteins × {mat.shape[1]} samples")
        print(f"  [MATRIX] FDR filtering: 1% global + 5% run-specific (applied by DIA-NN)")

        # Load peptide/precursor counts from pr_matrix (if available)
        pr_matrix_file = out_dir / "diann_report.pr_matrix.tsv"
        pr_counts = load_precursor_counts_from_matrix(pr_matrix_file, list(mat.columns))
        if pr_counts is not None:
            print(f"  [MATRIX] Loaded pr_matrix.tsv for peptide/precursor counts")

        # No duplicate info or filtered long data in matrix mode
        return mat, None, None, pr_counts

    elif source_type == "main_report":
        # ============================================================
        # REPORT MODE: Current workflow (load, filter, pivot)
        # ============================================================
        report_path = out_dir / report_file

        if not report_path.exists():
            raise FileNotFoundError(f"Report file not found: {display_path(report_path)}")

        print(f"  [LOAD] Report mode: {display_path(report_path)}")

        # Load report
        df_long = load_report(str(report_path))

        # Validate report matches expected RAW files (only if raw_dir provided)
        if raw_dir is not None and raw_glob is not None:
            expected_files = resolve_raw_files(Path(raw_dir), raw_glob)
            validate_report_matches_raws(df_long, expected_files)

        # Resolve columns and filter
        std = resolve_long_format_columns(df_long)
        df_filt = filter_fdr_and_contaminants(df_long, std, fdr=fdr_cutoff,
                                               filter_precursor_fdr=filter_precursor_fdr)

        # Create matrix and get duplicate info
        mat, duplicate_info = create_matrix_from_long(df_filt, std)

        print(f"  [MATRIX] Created from report: {mat.shape[0]} proteins × {mat.shape[1]} samples")
        print(f"  [MATRIX] Filtering FDR: {fdr_cutoff} (applied by Python)")

        return mat, duplicate_info, df_filt, None

    else:
        raise ValueError(f"Invalid QUANT_SOURCE: '{source_type}'. Must be 'matrix' or 'report'")


def left_censored_impute(mat: pd.DataFrame) -> pd.DataFrame:
    """
    Left-censored imputation for log-scale data using downshift from minimum.
    
    For log-transformed data, imputes missing values by downshifting from the 
    row minimum by a small amount (similar to Perseus-style imputation).
    """
    vals = mat.copy()
    
    # For each protein (row), find the minimum observed value
    row_mins = vals.min(axis=1)
    
    # Downshift from minimum by a fixed amount in log space
    # Using 1.8 (equivalent to ~3.5-fold below minimum on linear scale)
    downshift = 1.8
    fill = row_mins - downshift
    
    # Create fill matrix
    fill_df = pd.DataFrame({c: fill for c in vals.columns})
    
    return vals.fillna(fill_df)


def match_metadata_to_runs(mat: pd.DataFrame, sample_design: pd.DataFrame) -> pd.DataFrame:
    """
    Aligns design information to the matrix columns using the 'Filename' column.
    Returns a DataFrame indexed by Run (matrix headers) with Condition info.
    """
    cols = list(mat.columns)
    design_df = sample_design.copy()

    # Ensure we treat Filename as string for matching
    design_df["Filename"] = design_df["Filename"].astype(str)

    # Filter design to keep only files present in the matrix
    # We map Design['Filename'] -> Matrix Columns
    design_df = design_df[design_df["Filename"].isin(cols)].copy()

    # We need the output to be indexed by 'Run' (the matrix columns)
    # The 'Run' for the pipeline is the 'Filename' from the design
    design_df = design_df.rename(columns={"Filename": "Run"})

    # Check uniqueness
    if design_df["Run"].duplicated().any():
        raise ValueError("Duplicate runs detected in design filtering.")

    # Reindex to match the exact order of columns in the matrix
    # This ensures the statistics align 1:1 with the data columns
    design_df = design_df.set_index("Run").reindex(cols)

    # If any columns in matrix didn't have a design entry, they will be NaN now.
    if design_df["Condition"].isna().any():
        missing = design_df[design_df["Condition"].isna()].index.tolist()
        raise ValueError(f"The following files in the matrix have no entry in the design file: {missing}")

    design_df = design_df.reset_index()  # Run is now a column again

    # Log the groups found
    counts = dict(design_df["Condition"].value_counts())
    print("  [DESIGN] Matched files to conditions:", counts)

    return design_df

# %%
# [7] Statistics & Visualization

def _detect_on_off_proteins(mat: pd.DataFrame, cond: pd.Series, g1: str, g2: str) -> pd.DataFrame:
    """
    Detects proteins that are completely present in one group and absent in the other.
    Criteria: Present in ALL replicates of one group, Absent in ALL replicates of the other.

    Args:
        mat: Protein quantification matrix (proteins x samples)
        cond: Series mapping sample names to conditions
        g1: First group name (baseline/reference)
        g2: Second group name (test/comparison)

    Returns:
        DataFrame with on/off proteins and proxy fold changes
    """
    g1_cols = cond[cond == g1].index
    g2_cols = cond[cond == g2].index

    # STRICT CRITERIA: Protein must be present in ALL replicates of the 'On' group
    # and absent in ALL replicates of the 'Off' group.
    has_g1 = mat[g1_cols].notna().all(axis=1)
    has_g2 = mat[g2_cols].notna().all(axis=1)

    # Identify On/Off candidates
    # On in G1 only (Suppressed in G2)
    only_in_g1 = has_g1 & (mat[g2_cols].isna().all(axis=1))
    # On in G2 only (Appeared in G2)
    only_in_g2 = (mat[g1_cols].isna().all(axis=1)) & has_g2

    if not only_in_g1.any() and not only_in_g2.any():
        return pd.DataFrame()

    rows = []
    SYMBOLIC_P = 1e-300  # Effectively zero, but valid for logging

    # Process "Only in G1" (Suppressed in G2)
    for feat in mat[only_in_g1].index:
        # Get real values for G1
        real_vals = mat.loc[feat, g1_cols]
        mean_g1 = real_vals.mean()

        # Calculate Proxy for G2 (Per-protein noise floor)
        # We assume the missing G2 value is just below the lowest G1 value
        # consistent with left-censored imputation logic: min - 1.8
        noise_floor = real_vals.min() - 1.8
        mean_g2 = noise_floor

        # Proxy Log2FC = Noise - Real (will be negative)
        proxy_fc = mean_g2 - mean_g1

        rows.append({
            "Feature": feat,
            "GroupA": g1,
            "GroupB": g2,
            "log2FC": proxy_fc,
            # AveExpr for On/Off proteins: mean of "On" group only (skipna=True ignores absent group)
            # This differs from statistical proteins (global mean) but is correct here since
            # missing values represent true absence, not left-censored detection limits
            "AveExpr": mat.loc[feat].mean(skipna=True),
            "pvalue": SYMBOLIC_P,
            "qvalue": SYMBOLIC_P,
            "significant": True,
            "ResultType": f"Only_in_{g1}"  # Dynamic naming
        })

    # Process "Only in G2" (Appeared in G2)
    for feat in mat[only_in_g2].index:
        # Get real values for G2
        real_vals = mat.loc[feat, g2_cols]
        mean_g2 = real_vals.mean()

        # Calculate Proxy for G1
        noise_floor = real_vals.min() - 1.8
        mean_g1 = noise_floor

        # Proxy Log2FC = Real - Noise (will be positive)
        proxy_fc = mean_g2 - mean_g1

        rows.append({
            "Feature": feat,
            "GroupA": g1,
            "GroupB": g2,
            "log2FC": proxy_fc,
            # AveExpr for On/Off proteins: mean of "On" group only (skipna=True ignores absent group)
            # This differs from statistical proteins (global mean) but is correct here since
            # missing values represent true absence, not left-censored detection limits
            "AveExpr": mat.loc[feat].mean(skipna=True),
            "pvalue": SYMBOLIC_P,
            "qvalue": SYMBOLIC_P,
            "significant": True,
            "ResultType": f"Only_in_{g2}"  # Dynamic naming
        })

    return pd.DataFrame(rows)


def perform_differential_analysis(mat: pd.DataFrame, run_condition: pd.DataFrame | pd.Series,
                                  log2fc_threshold: float = 1.0, q_threshold: float = 0.05,
                                  method: str = "limma", reference_group: Optional[str] = None) -> pd.DataFrame:
    """
    Differential expression analysis combining:
    1. Standard Statistical Test (Limma/T-test) for proteins with data in both groups
    2. On/Off Analysis (Presence/Absence) for completely suppressed/activated proteins

    Supports two statistical methods:
    - "limma": Empirical Bayes moderation via R's limma package (recommended)
    - "ttest": Welch's t-test via scipy (fallback, Python-only)

    Automatically falls back to t-test if limma unavailable.

    Returns unified results table with ResultType column:
    - "Statistical": Standard differential analysis
    - "Only_in_{group}": Protein completely present in one group, absent in the other
    """
    # 1. Setup - parse conditions and determine group order
    if isinstance(run_condition, pd.DataFrame):
        cond = run_condition.set_index("Run")["Condition"]
    else:
        cond = run_condition
    groups = list(pd.unique(cond))
    g1, g2 = _resolve_group_order(groups, reference_group)

    # 2. Run Standard Statistics (proteins with data in both groups)
    if method == "limma":
        limma_available, limma_msg = check_limma_available()
        if limma_available:
            stats = perform_limma_analysis(mat, run_condition, log2fc_threshold, q_threshold, reference_group)
        else:
            print(f"  [WARNING] limma requested but unavailable: {limma_msg}")
            print(f"  [WARNING] Falling back to t-test method")
            stats = _perform_ttest_analysis(mat, run_condition, log2fc_threshold, q_threshold, reference_group)
    elif method == "ttest":
        stats = _perform_ttest_analysis(mat, run_condition, log2fc_threshold, q_threshold, reference_group)
    else:
        raise ValueError(f"Unknown DEA method: {method}. Use 'limma' or 'ttest'")

    # Label standard stats
    stats["ResultType"] = "Statistical"

    # 3. Run On/Off Analysis (completely suppressed/activated proteins)
    print("  [STATS] Checking for 'On/Off' proteins (Unique Presence)...")
    on_off_df = _detect_on_off_proteins(mat, cond, g1, g2)

    if not on_off_df.empty:
        print(f"  [STATS] Found {len(on_off_df)} On/Off proteins (Strict criteria).")

        # Merge, prioritizing On/Off results for those features
        on_off_features = set(on_off_df["Feature"])
        stats_clean = stats[~stats["Feature"].isin(on_off_features)]

        combined = pd.concat([stats_clean, on_off_df], ignore_index=True)
        return combined
    else:
        print("  [STATS] No proteins met strict On/Off criteria.")
        return stats


def _perform_ttest_analysis(mat: pd.DataFrame, run_condition: pd.DataFrame | pd.Series,
                            log2fc_threshold: float = 1.0, q_threshold: float = 0.05,
                            reference_group: Optional[str] = None) -> pd.DataFrame:
    """Two-group test (Welch t-test) with BH correction.

    Internal function - call perform_differential_analysis() instead.

    Fold change calculation:
    - If REFERENCE_GROUP is set, it will be used as the baseline (denominator)
    - Otherwise, groups are sorted alphabetically for consistent ordering
    - log2FC = log2(second_group / first_group) = mean(second_group) - mean(first_group)
    - Positive log2FC means higher in second group relative to first group

    FIXED: Now allows single-replicate comparisons while still excluding proteins
    with no data in either group. Also ensures deterministic fold change direction.
    """
    if isinstance(run_condition, pd.DataFrame):
        cond = run_condition.set_index("Run")["Condition"]
    else:
        cond = run_condition
    groups = list(pd.unique(cond))

    # Determine group order using shared helper
    g1, g2 = _resolve_group_order(groups, reference_group)
    if reference_group is not None:
        print(f"  [STATS] Using '{g1}' as reference group (baseline) vs '{g2}'")
    else:
        print(f"  [STATS] No reference_group specified, using alphabetical order: '{g1}' (baseline) vs '{g2}'")

    mat = mat.loc[:, cond.index]
    g1_cols = cond[cond == g1].index
    g2_cols = cond[cond == g2].index

    # Check if we have single replicates
    single_replicate_warning = False
    if len(g1_cols) == 1 and len(g2_cols) == 1:
        single_replicate_warning = True
        print("  [WARNING] Performing comparison with only 1 replicate per group.")
        print("            Statistical significance (p-values) cannot be calculated with single replicates.")
        print("            Only fold-changes will be meaningful in this analysis.")

    rows = []
    for feat, row in mat.iterrows():
        a = row[g1_cols].astype(float).values
        b = row[g2_cols].astype(float).values
        a = a[~np.isnan(a)]; b = b[~np.isnan(b)]

        # Calculate AveExpr: Average log2 expression across ALL samples (matches limma definition)
        ave_expr = row.mean(skipna=True)

        # FIXED: Changed from "len(a) < 2 or len(b) < 2" to "len(a) == 0 or len(b) == 0"
        # This allows single-replicate comparisons while excluding truly empty groups
        if len(a) == 0 or len(b) == 0:
            # No data in one or both groups - skip this protein
            p = np.nan; l2fc = np.nan
        elif len(a) == 1 and len(b) == 1:
            # Single replicate in both groups - can calculate fold change but not p-value
            p = np.nan  # Cannot calculate p-value with single replicates
            l2fc = b[0] - a[0]  # Direct log2 fold change calculation (g2 - g1)
        elif len(a) == 1 or len(b) == 1:
            # One group has single replicate, other has multiple - proceed with caution
            # t-test will work but with reduced power
            p = ttest_ind(a, b, equal_var=False, nan_policy="omit").pvalue
            l2fc = np.nanmean(b) - np.nanmean(a)  # g2 - g1
        else:
            # Both groups have multiple replicates - standard analysis
            p = ttest_ind(a, b, equal_var=False, nan_policy="omit").pvalue
            l2fc = np.nanmean(b) - np.nanmean(a)  # g2 - g1

        rows.append((feat, g1, g2, l2fc, ave_expr, p))

    df = pd.DataFrame(rows, columns=["Feature","GroupA","GroupB","log2FC","AveExpr","pvalue"]).dropna(subset=["log2FC"])

    if len(df):
        if single_replicate_warning:
            # For single replicates, we can't calculate q-values meaningfully
            df["qvalue"] = np.nan
            df["passes_fc_threshold"] = df["log2FC"].abs() >= log2fc_threshold
            df["significant"] = False  # No statistical significance without replicates
            print(f"  [STATS] tested: {len(df)} proteins")
            print(f"  [STATS] Note: With single replicates, 'passes_fc_threshold' indicates |log2FC| >= {log2fc_threshold}")
            print(f"  [STATS] 'significant' is False for all (no statistical test possible)")
            print(f"  [STATS] Proteins with |log2FC| >= {log2fc_threshold}: {int(df['passes_fc_threshold'].sum())}")
        else:
            # Standard FDR correction for multiple replicates
            valid_p = df["pvalue"].notna()
            if valid_p.any():
                df.loc[valid_p, "qvalue"] = multipletests(df.loc[valid_p, "pvalue"], method="fdr_bh")[1]
                df["significant"] = (df["qvalue"] <= q_threshold) & (df["log2FC"].abs() >= log2fc_threshold)
                print(f"  [STATS] tested: {len(df)} sig: {int(df['significant'].sum())}")
            else:
                df["qvalue"] = np.nan
                df["significant"] = False
                print(f"  [STATS] tested: {len(df)} but no valid p-values for FDR correction")

    return df


def _qc_dir(base: Path) -> Path:
    d = Path(base)/"qc"; d.mkdir(parents=True, exist_ok=True); return d


def _figures_dir(base: Path) -> Path:
    d = Path(base)/"figures"; d.mkdir(parents=True, exist_ok=True); return d


def _tables_dir(base: Path) -> Path:
    d = Path(base)/"tables"; d.mkdir(parents=True, exist_ok=True); return d


def plot_correlation(mat: pd.DataFrame, meta: pd.DataFrame, out_dir: Path):
    """
    Plots Pearson correlation between samples.
    Uses 'Sample' from metadata for axis labels.
    """
    # Calculate correlation on the matrix (columns = Filenames)
    c = mat.corr()

    # Create mapping: Filename -> Sample Name
    name_map = dict(zip(meta["Run"], meta["Sample"]))
    labels = [name_map.get(col, col) for col in c.columns]

    plt.figure(figsize=(10, 8))
    # FIX: Removed vmin=0.8, vmax=1.0 to allow dynamic scaling
    sns.heatmap(c, annot=False, cmap="coolwarm",
                xticklabels=labels, yticklabels=labels)
    plt.title("Sample Correlation Matrix")
    plt.xticks(rotation=90)
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir)/"correlation.png", dpi=300)
    plt.close()


def plot_pca(mat: pd.DataFrame, run_condition: pd.DataFrame | pd.Series, out_dir: Path):
    """
    PCA plot using the top 500 variable proteins.
    Annotates points using 'Sample' column from metadata.
    """
    # Filter for top 500 variable features
    m_var = mat.var(axis=1).sort_values(ascending=False).head(500).index
    mat_sub = mat.loc[m_var].dropna(axis=0, how="any")

    if mat_sub.shape[0] < 3:
        print("  [PCA] Not enough variable proteins for PCA.")
        return

    # Transpose for PCA (Samples as rows)
    X = mat_sub.T

    # Ensure alignment with metadata
    # run_condition has columns: Run, Sample, Condition
    # We index it by Run to match X's index (which are Filenames)
    meta = run_condition if isinstance(run_condition, pd.DataFrame) else None
    if meta is None:
        print("  [PCA] Skipping PCA (metadata not provided)")
        return

    cond = meta.set_index("Run").reindex(X.index)

    pca = PCA(n_components=2)
    coords = pca.fit_transform(X)

    # Create DataFrame for plotting
    pca_df = pd.DataFrame(coords, columns=["PC1", "PC2"], index=X.index)
    pca_df["Condition"] = cond["Condition"]
    pca_df["Sample"] = cond["Sample"]  # Add readable name

    plt.figure(figsize=(10, 8))
    sns.scatterplot(data=pca_df, x="PC1", y="PC2", hue="Condition", s=100)

    # Annotate with the readable 'Sample' name
    for i in range(pca_df.shape[0]):
        x_pos = pca_df.iloc[i]["PC1"]
        y_pos = pca_df.iloc[i]["PC2"]
        label = pca_df.iloc[i]["Sample"]  # Use human name

        plt.annotate(
            label,
            (x_pos, y_pos),
            textcoords="offset points",
            xytext=(5, 5),
            ha='left',
            fontsize=9
        )

    var_exp = pca.explained_variance_ratio_
    plt.title(f"PCA (Top 500 variable proteins)\nPC1: {var_exp[0]:.1%}, PC2: {var_exp[1]:.1%}")
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir)/"pca.png", dpi=300)
    plt.close()


def plot_heatmap(mat: pd.DataFrame, meta: pd.DataFrame, stats_df: pd.DataFrame, out_dir: Path, n_top: int = 50):
    """
    Plots heatmap of top significant proteins.
    Uses 'Sample' from metadata for x-axis labels.
    """
    if stats_df is None or stats_df.empty:
        print("  [HEATMAP] No stats available, skipping heatmap")
        return

    # Determine which proteins to plot
    if "qvalue" in stats_df.columns and "significant" in stats_df.columns:
        sig = stats_df[stats_df["significant"]]
        # FIX: Changed logic to use significant proteins if ANY exist
        if len(sig) > 0:
            # Use top significant by q-value (min q-value is best)
            top = sig.sort_values("qvalue").head(n_top)
            genes = top["Feature"].values if "Feature" in top.columns else top.index
            print(f"  [HEATMAP] Plotting top {len(genes)} significant proteins")
        else:
            # Not enough significant, use top variable
            print("  [HEATMAP] No significant proteins found. Plotting top variable proteins.")
            genes = mat.var(axis=1).sort_values(ascending=False).head(n_top).index
    else:
        # No significance info, use top variable
        genes = mat.var(axis=1).sort_values(ascending=False).head(n_top).index

    # Subset the data matrix
    sub = mat.loc[genes].dropna()
    if sub.empty:
        print("  [HEATMAP] No data for selected proteins, skipping heatmap")
        return

    # Create Z-score for visualization (normalize across samples for each protein)
    z_score = sub.apply(lambda x: (x - x.mean()) / x.std() if x.std() > 0 else x, axis=1)

    # Map Filenames (columns) to Sample Names
    name_map = dict(zip(meta["Run"], meta["Sample"]))
    labels = [name_map.get(col, col) for col in sub.columns]

    plt.figure(figsize=(12, 10))
    sns.heatmap(z_score, cmap="vlag", center=0, xticklabels=labels, yticklabels=True)
    plt.title(f"Top {len(genes)} Proteins (Z-score)")
    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir)/"heatmap.png", dpi=300)
    plt.close()


def plot_volcano(stats: pd.DataFrame, out_dir: Path, q_thr: float = 0.05, fc_thr: float = 1.0):
    s = stats.dropna(subset=["qvalue","log2FC"]).copy()
    if s.empty:
        print("  [VOLCANO] Skipping (no stats)"); return

    # FIX: Extract group names for labels
    g1 = s["GroupA"].iloc[0] if "GroupA" in s.columns else "Reference"
    g2 = s["GroupB"].iloc[0] if "GroupB" in s.columns else "Test"

    # Handle symbolic p-values (0.0 and 1e-300) to prevent log10(0) issues
    non_symbolic = s[s["qvalue"] > 1e-100]["qvalue"]
    if not non_symbolic.empty:
        min_nonzero_q = non_symbolic.min()
        symbolic_replacement = min_nonzero_q / 10
    else:
        symbolic_replacement = 1e-310  # Fallback if all symbolic

    # Replace symbolic values
    s["qvalue_plot"] = s["qvalue"].replace(0.0, symbolic_replacement)
    s.loc[s["qvalue"] < 1e-100, "qvalue_plot"] = symbolic_replacement
    s["neglog10q"] = -np.log10(s["qvalue_plot"].clip(lower=np.finfo(float).tiny))

    # Separate Statistical vs On/Off proteins
    has_result_type = "ResultType" in s.columns
    if has_result_type:
        stat_df = s[s["ResultType"] == "Statistical"].copy()
        onoff_df = s[s["ResultType"] != "Statistical"].copy()
    else:
        stat_df = s.copy()
        onoff_df = pd.DataFrame()

    plt.figure(figsize=(10, 8))

    # Plot Statistical proteins (circles)
    if not stat_df.empty:
        stat_sig = stat_df[stat_df["significant"] == True]
        stat_nonsig = stat_df[stat_df["significant"] == False]

        if not stat_nonsig.empty:
            plt.scatter(stat_nonsig["log2FC"], stat_nonsig["neglog10q"],
                       c="grey", s=20, alpha=0.5, label="Not Significant (Statistical)")
        if not stat_sig.empty:
            plt.scatter(stat_sig["log2FC"], stat_sig["neglog10q"],
                       c="red", s=20, alpha=0.7, label="Significant (Statistical)")

    # Plot On/Off proteins (triangles)
    if not onoff_df.empty:
        plt.scatter(onoff_df["log2FC"], onoff_df["neglog10q"],
                   c="blue", s=60, alpha=0.8, marker="^", label="On/Off Proteins")

    # Threshold lines
    plt.axvline(fc_thr, ls="--", color="black", alpha=0.5)
    plt.axvline(-fc_thr, ls="--", color="black", alpha=0.5)
    plt.axhline(-np.log10(q_thr), ls="--", color="black", alpha=0.5)

    # Labels and legend
    plt.xlabel(f"log2 Fold Change ({g2} / {g1})")
    plt.ylabel("-log10(q-value)")
    plt.title(f"Volcano Plot: {g2} vs {g1}")
    plt.legend(loc="best", fontsize=9)

    plt.tight_layout(); plt.savefig(_figures_dir(out_dir)/"volcano.png", dpi=300); plt.close()


def plot_volcano_interactive(stats: pd.DataFrame, out_dir: Path, q_thr: float = 0.05, fc_thr: float = 1.0):
    try:
        import plotly.express as px
        import plotly.graph_objects as go

        s = stats.dropna(subset=["qvalue","log2FC"]).copy()
        if s.empty:
            print("  [PLOTLY] Skipping interactive volcano (no stats)"); return

        # FIX: Extract group names for labels
        g1 = s["GroupA"].iloc[0] if "GroupA" in s.columns else "Reference"
        g2 = s["GroupB"].iloc[0] if "GroupB" in s.columns else "Test"

        # Handle symbolic p-values (0.0 and 1e-300)
        non_symbolic = s[s["qvalue"] > 1e-100]["qvalue"]
        if not non_symbolic.empty:
            min_nonzero_q = non_symbolic.min()
            symbolic_replacement = min_nonzero_q / 10
        else:
            symbolic_replacement = 1e-310

        # Replace symbolic values
        s["qvalue_plot"] = s["qvalue"].replace(0.0, symbolic_replacement)
        s.loc[s["qvalue"] < 1e-100, "qvalue_plot"] = symbolic_replacement
        s["-log10(q)"] = -np.log10(s["qvalue_plot"].clip(lower=np.finfo(float).tiny))

        # Determine if we have ResultType column
        has_result_type = "ResultType" in s.columns
        if has_result_type:
            # Create display category combining ResultType and significance
            s["Category"] = s.apply(
                lambda row: row["ResultType"] if row["ResultType"] != "Statistical"
                else ("Significant" if row["significant"] else "Not Significant"),
                axis=1
            )
            # Color mapping for different categories
            color_map = {
                "Significant": "red",
                "Not Significant": "grey"
            }
            # Add colors for any On/Off categories
            onoff_types = [t for t in s["ResultType"].unique() if t != "Statistical"]
            for ot in onoff_types:
                color_map[ot] = "blue"

            # Create scatter with color by category
            fig = px.scatter(
                s,
                x="log2FC",
                y="-log10(q)",
                hover_name="Feature",
                color="Category",
                color_discrete_map=color_map,
                symbol="Category",  # Different symbols for different categories
                hover_data={"log2FC": ":.3f", "-log10(q)": ":.2f", "qvalue": ":.2e", "Category": True}
            )
        else:
            # Fallback: no ResultType column (backwards compatibility)
            s["Category"] = s["significant"].map({True: "Significant", False: "Not Significant"})
            fig = px.scatter(
                s,
                x="log2FC",
                y="-log10(q)",
                hover_name="Feature",
                color="Category",
                color_discrete_map={"Significant": "red", "Not Significant": "grey"}
            )

        # Add threshold lines
        fig.add_hline(y=-np.log10(q_thr), line_dash="dash", line_color="black", opacity=0.5)
        fig.add_vline(x=fc_thr, line_dash="dash", line_color="black", opacity=0.5)
        fig.add_vline(x=-fc_thr, line_dash="dash", line_color="black", opacity=0.5)

        # Layout
        fig.update_layout(
            title=f"Volcano Plot: {g2} vs {g1}",
            xaxis_title=f"log2 Fold Change ({g2} / {g1})",
            yaxis_title="-log10(q-value)",
            hovermode="closest",
            legend_title_text="Result Type"
        )

        fig.write_html(str(_figures_dir(out_dir) / "volcano_interactive.html"))
        print("  [PLOTLY] Wrote volcano_interactive.html")
    except Exception as e:
        print("  [PLOTLY] Skipping interactive volcano (plotly not installed or failed):", e)


# %%
# [7.5] Advanced QC Plotting Functions

def plot_id_counts(mat: pd.DataFrame, meta: pd.DataFrame, out_dir: Path,
                   filtered_long: Optional[pd.DataFrame] = None,
                   pr_counts: Optional[Tuple[pd.Series, pd.Series]] = None):
    """
    [QC 1] Bar plot of identified proteins, peptides, and precursors per sample.

    Modes:
    - main_report mode: Uses filtered_long (full precursor data)
    - pg_matrix mode with pr_matrix: Uses pr_counts (pre-computed from pr_matrix.tsv)
    - pg_matrix mode without pr_matrix: Proteins only
    """
    # Count non-NaN proteins per column (sample)
    protein_counts = mat.notna().sum()

    # Map technical run names to display names
    name_map = dict(zip(meta["Run"], meta["Sample"]))
    labels = [name_map.get(col, col) for col in protein_counts.index]

    # Check if we have peptide/precursor data
    # Priority: filtered_long (main_report) > pr_counts (pg_matrix with pr_matrix)
    has_filtered_long = filtered_long is not None and 'Precursor.Id' in filtered_long.columns
    has_pr_counts = pr_counts is not None

    if has_filtered_long:
        # Detect run column name (DIA-NN uses different names across versions)
        if 'Run' in filtered_long.columns:
            run_col = 'Run'
        elif 'File.Name' in filtered_long.columns:
            run_col = 'File.Name'
        elif 'R.FileName' in filtered_long.columns:
            run_col = 'R.FileName'
        else:
            # Fallback: search for any column with 'file' or 'run' in name
            possible_cols = [c for c in filtered_long.columns if 'file' in c.lower() or 'run' in c.lower()]
            if possible_cols:
                run_col = possible_cols[0]
            else:
                # Last resort: assume first column is the identifier
                run_col = filtered_long.columns[0]
                print(f"  [WARNING] Could not detect run column, using '{run_col}'")

        # Clean filenames to match matrix column names (e.g., "C:\...\Sample1.raw" -> "Sample1")
        filtered_long_clean = filtered_long.copy()
        filtered_long_clean[run_col] = filtered_long_clean[run_col].apply(lambda x: extract_sample_basename(str(x)))

        # Three-panel figure: Proteins | Peptides | Precursors
        fig_width = max(18, len(protein_counts) * 1.2)
        fig, axes = plt.subplots(1, 3, figsize=(fig_width, 6))

        # Panel 1: Protein counts
        df_prot = pd.DataFrame({"Sample": labels, "Count": protein_counts.values})
        sns.barplot(data=df_prot, x="Sample", y="Count", ax=axes[0],
                    color="#4c72b0", edgecolor="black", linewidth=1.2)
        axes[0].set_title("Protein Groups", fontsize=14, fontweight="bold")
        axes[0].set_ylabel("Count", fontsize=12)
        axes[0].set_xlabel("")
        axes[0].tick_params(axis='x', rotation=45)
        axes[0].grid(axis="y", linestyle="--", alpha=0.4)

        # Panel 2: Peptide counts
        peptide_counts = filtered_long_clean.groupby(run_col)['Modified.Sequence'].nunique()
        peptide_counts = peptide_counts.reindex(protein_counts.index, fill_value=0)
        peptide_labels = [name_map.get(run, run) for run in peptide_counts.index]
        df_pep = pd.DataFrame({"Sample": peptide_labels, "Count": peptide_counts.values})
        sns.barplot(data=df_pep, x="Sample", y="Count", ax=axes[1],
                    color="#55a868", edgecolor="black", linewidth=1.2)
        axes[1].set_title("Unique Peptides", fontsize=14, fontweight="bold")
        axes[1].set_ylabel("Count", fontsize=12)
        axes[1].set_xlabel("")
        axes[1].tick_params(axis='x', rotation=45)
        axes[1].grid(axis="y", linestyle="--", alpha=0.4)

        # Panel 3: Precursor counts
        precursor_counts = filtered_long_clean.groupby(run_col)['Precursor.Id'].nunique()
        precursor_counts = precursor_counts.reindex(protein_counts.index, fill_value=0)
        precursor_labels = [name_map.get(run, run) for run in precursor_counts.index]
        df_prec = pd.DataFrame({"Sample": precursor_labels, "Count": precursor_counts.values})
        sns.barplot(data=df_prec, x="Sample", y="Count", ax=axes[2],
                    color="#c44e52", edgecolor="black", linewidth=1.2)
        axes[2].set_title("Precursors", fontsize=14, fontweight="bold")
        axes[2].set_ylabel("Count", fontsize=12)
        axes[2].set_xlabel("")
        axes[2].tick_params(axis='x', rotation=45)
        axes[2].grid(axis="y", linestyle="--", alpha=0.4)

        plt.tight_layout()
        plt.savefig(_qc_dir(out_dir) / "qc_identifications.png", dpi=300, bbox_inches="tight")
        plt.close()

    elif has_pr_counts:
        # Three-panel figure using pr_counts (pg_matrix mode with pr_matrix.tsv)
        peptide_counts, precursor_counts = pr_counts

        # Ensure counts align with protein_counts index
        peptide_counts = peptide_counts.reindex(protein_counts.index, fill_value=0)
        precursor_counts = precursor_counts.reindex(protein_counts.index, fill_value=0)

        fig_width = max(18, len(protein_counts) * 1.2)
        fig, axes = plt.subplots(1, 3, figsize=(fig_width, 6))

        # Panel 1: Protein counts
        df_prot = pd.DataFrame({"Sample": labels, "Count": protein_counts.values})
        sns.barplot(data=df_prot, x="Sample", y="Count", ax=axes[0],
                    color="#4c72b0", edgecolor="black", linewidth=1.2)
        axes[0].set_title("Protein Groups", fontsize=14, fontweight="bold")
        axes[0].set_ylabel("Count", fontsize=12)
        axes[0].set_xlabel("")
        axes[0].tick_params(axis='x', rotation=45)
        axes[0].grid(axis="y", linestyle="--", alpha=0.4)

        # Panel 2: Peptide counts
        df_pep = pd.DataFrame({"Sample": labels, "Count": peptide_counts.values})
        sns.barplot(data=df_pep, x="Sample", y="Count", ax=axes[1],
                    color="#55a868", edgecolor="black", linewidth=1.2)
        axes[1].set_title("Unique Peptides", fontsize=14, fontweight="bold")
        axes[1].set_ylabel("Count", fontsize=12)
        axes[1].set_xlabel("")
        axes[1].tick_params(axis='x', rotation=45)
        axes[1].grid(axis="y", linestyle="--", alpha=0.4)

        # Panel 3: Precursor counts
        df_prec = pd.DataFrame({"Sample": labels, "Count": precursor_counts.values})
        sns.barplot(data=df_prec, x="Sample", y="Count", ax=axes[2],
                    color="#c44e52", edgecolor="black", linewidth=1.2)
        axes[2].set_title("Precursors", fontsize=14, fontweight="bold")
        axes[2].set_ylabel("Count", fontsize=12)
        axes[2].set_xlabel("")
        axes[2].tick_params(axis='x', rotation=45)
        axes[2].grid(axis="y", linestyle="--", alpha=0.4)

        plt.tight_layout()
        plt.savefig(_qc_dir(out_dir) / "qc_identifications.png", dpi=300, bbox_inches="tight")
        plt.close()

    else:
        # Single-panel figure: Proteins only (fallback when no peptide/precursor data available)
        df_plot = pd.DataFrame({"Sample": labels, "Proteins": protein_counts.values})

        fig_width = max(8, len(protein_counts) * 0.4)
        plt.figure(figsize=(fig_width, 6))

        sns.barplot(data=df_plot, x="Sample", y="Proteins",
                    color="#4c72b0", edgecolor="black", linewidth=1.2)
        plt.xticks(rotation=45, ha="right")
        plt.title("Identified Protein Groups per Sample", fontsize=14, fontweight="bold")
        plt.ylabel("Number of Protein Groups", fontsize=12)
        plt.xlabel("")
        plt.grid(axis="y", linestyle="--", alpha=0.4)
        plt.tight_layout()
        plt.savefig(_qc_dir(out_dir) / "qc_identifications.png", dpi=300, bbox_inches="tight")
        plt.close()


def plot_normalization_check(mat_raw: pd.DataFrame, mat_norm: pd.DataFrame,
                             meta: pd.DataFrame, out_dir: Path):
    """
    [QC 2] Side-by-side boxplots: Before vs After Normalization.
    Validates that median normalization successfully centered the distributions.
    """
    # Map run names to sample display names
    name_map = dict(zip(meta["Run"], meta["Sample"]))

    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    # LEFT: Raw (log-transformed but not normalized)
    raw_renamed = mat_raw.rename(columns=name_map)
    sns.boxplot(data=raw_renamed, ax=axes[0],
                showfliers=False, color="#ff9999", linewidth=1.5)
    axes[0].set_title("Before Normalization", fontsize=14, fontweight="bold")
    axes[0].set_xlabel("")
    axes[0].set_ylabel("Log2 Intensity", fontsize=12)
    axes[0].tick_params(axis='x', rotation=45)
    axes[0].grid(axis="y", linestyle="--", alpha=0.4)

    # RIGHT: Normalized
    norm_renamed = mat_norm.rename(columns=name_map)
    sns.boxplot(data=norm_renamed, ax=axes[1],
                showfliers=False, color="#99ff99", linewidth=1.5)
    axes[1].set_title("After Normalization", fontsize=14, fontweight="bold")
    axes[1].set_xlabel("")
    axes[1].set_ylabel("Log2 Intensity", fontsize=12)
    axes[1].tick_params(axis='x', rotation=45)
    axes[1].grid(axis="y", linestyle="--", alpha=0.4)

    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_normalization_check.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_cv_density(mat: pd.DataFrame, meta: pd.DataFrame, out_dir: Path):
    """
    [QC 3] Coefficient of Variation (CV) distribution per condition.
    Gold standard for reproducibility: Good data has >80% proteins with CV < 20%.
    """
    # Extract condition mapping from metadata
    cond = meta.set_index("Run")["Condition"]

    plt.figure(figsize=(10, 6))

    for group in sorted(cond.unique()):
        # Get samples for this condition
        runs = cond[cond == group].index
        sub = mat[runs]

        # Require at least 2 replicates for meaningful CV
        if len(runs) < 2:
            print(f"  [WARNING] Skipping CV for '{group}': Only {len(runs)} replicate(s)")
            continue

        # Filter proteins with at least 2 non-NaN values
        sub_valid = sub.dropna(thresh=2, axis=0)

        if sub_valid.empty:
            print(f"  [WARNING] No proteins with ≥2 values in '{group}'")
            continue

        # Convert log2 → linear for CV calculation
        lin = 2 ** sub_valid
        means = lin.mean(axis=1)
        stds = lin.std(axis=1)

        # Calculate CV, filtering out near-zero means and extreme outliers
        valid_mask = means > 0.01  # Minimum threshold for numerical stability
        cvs = (stds[valid_mask] / means[valid_mask]) * 100
        cvs_clean = cvs[cvs < 150]  # Remove extreme outliers (>150% CV)

        if len(cvs_clean) == 0:
            print(f"  [WARNING] No valid CVs for '{group}' after filtering")
            continue

        # Calculate quality metrics
        median_cv = cvs_clean.median()
        pct_below_20 = (cvs_clean < 20).sum() / len(cvs_clean) * 100

        # Plot density
        sns.kdeplot(cvs_clean, label=f"{group} (Median: {median_cv:.1f}%, <20%: {pct_below_20:.0f}%)",
                   fill=True, alpha=0.15, linewidth=2)

    plt.axvline(20, color="red", linestyle="--", linewidth=1.5, alpha=0.7, label="20% Threshold")
    plt.title("Coefficient of Variation (CV) Distribution", fontsize=14, fontweight="bold")
    plt.xlabel("CV (%)", fontsize=12)
    plt.xlim(0, 100)
    plt.ylabel("Density", fontsize=12)
    plt.legend(fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_cv_distribution.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_missingness_heatmap(mat: pd.DataFrame, meta: pd.DataFrame, out_dir: Path):
    """
    [QC 4] Binary heatmap showing data completeness.
    Dark regions indicate missing values. Helps identify failed samples or on/off proteins.
    """
    # Create binary matrix (True = Missing, False = Present)
    missing = mat.isna()

    # Sort by condition for clearer visualization
    cond = meta.set_index("Run")["Condition"]
    sorted_cols = sorted(missing.columns, key=lambda x: (cond.get(x, ""), x))
    missing_sorted = missing[sorted_cols]

    # Map to display names
    name_map = dict(zip(meta["Run"], meta["Sample"]))
    labels = [name_map.get(col, col) for col in missing_sorted.columns]

    # Adaptive figure size
    fig_height = max(8, len(labels) * 0.2)
    plt.figure(figsize=(12, fig_height))

    # Plot: White=Present, Black=Missing
    sns.heatmap(missing_sorted.T, cmap="binary", cbar_kws={"label": "Missing"},
                yticklabels=labels, xticklabels=False, linewidths=0)

    plt.title(f"Missing Value Map (n={mat.shape[0]} proteins)",
              fontsize=14, fontweight="bold")
    plt.xlabel(f"Proteins (sorted)", fontsize=12)
    plt.ylabel("Samples", fontsize=12)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_missingness.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_dynamic_range(mat: pd.DataFrame, out_dir: Path):
    """
    [QC 5] Rank-Abundance curve showing detection dynamic range.
    S-curve shape indicates good coverage from high to low-abundance proteins.
    """
    # Calculate mean intensity per protein across all samples
    means = mat.mean(axis=1, skipna=True).sort_values(ascending=False)

    plt.figure(figsize=(10, 6))

    # Plot rank-abundance curve
    plt.plot(range(len(means)), means.values, color="#2c5aa0", lw=2.5)
    plt.fill_between(range(len(means)), means.values, alpha=0.2, color="#2c5aa0")

    # Add percentile markers
    percentiles = [0, 25, 50, 75, 100]
    for pct in percentiles:
        idx = int(len(means) * pct / 100)
        if idx >= len(means):
            idx = len(means) - 1
        val = means.values[idx]
        plt.scatter(idx, val, s=80, color="red", zorder=5)
        plt.text(idx, val + 0.3, f"P{pct}", ha="center", fontsize=9, fontweight="bold")

    # Calculate span
    span = means.max() - means.min()

    plt.title(f"Dynamic Range (Rank Abundance)\nSpan: {span:.1f} Log2 units ({2**span:.0f}x linear)",
              fontsize=14, fontweight="bold")
    plt.xlabel("Protein Rank (High → Low Abundance)", fontsize=12)
    plt.ylabel("Average Log2 Intensity", fontsize=12)
    plt.grid(alpha=0.3, linestyle="--")
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_dynamic_range.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_ma(stats: pd.DataFrame, out_dir: Path, g1: str, g2: str):
    """
    [Statistical 1] MA Plot (Mean-Average) - Detects intensity-dependent bias.

    X-axis: Average expression (AveExpr)
    Y-axis: Log2 fold change

    A horizontal LOWESS trend line checks for bias: if the trend deviates from y=0,
    fold changes are biased by intensity (e.g., low-abundance proteins artificially downregulated).
    """
    if stats is None or stats.empty:
        return

    # Check required columns exist
    if "log2FC" not in stats.columns or "AveExpr" not in stats.columns:
        print("[WARNING] MA plot skipped: Missing required columns (log2FC or AveExpr)")
        return

    s = stats.dropna(subset=["log2FC", "AveExpr"]).copy()
    if s.empty:
        return

    plt.figure(figsize=(10, 7))

    # Scatter: Significant in red, non-significant in gray
    colors = s["significant"].map({True: "#d62728", False: "#7f7f7f"})
    plt.scatter(s["AveExpr"], s["log2FC"], c=colors, alpha=0.4, s=20, linewidth=0)

    # Add Lowess smoothing to detect bias
    try:
        from statsmodels.nonparametric.smoothers_lowess import lowess
        # Sample for performance if too many points
        sub = s.sample(min(2000, len(s)), random_state=42)
        smoothed = lowess(sub["log2FC"], sub["AveExpr"], frac=0.2)
        plt.plot(smoothed[:,0], smoothed[:,1], color="cyan", lw=3,
                label="LOWESS Trend (Bias Check)", zorder=10)
    except Exception as e:
        print(f"[INFO] LOWESS smoothing skipped: {e}")

    plt.axhline(0, color="black", linestyle="--", lw=1.5, alpha=0.7)
    plt.title(f"MA Plot: {g2} vs {g1}", fontsize=14, fontweight="bold")
    plt.xlabel("Average Expression (Log2)", fontsize=12)
    plt.ylabel("Log2 Fold Change", fontsize=12)
    plt.legend(fontsize=10)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(_figures_dir(out_dir) / "ma_plot.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_pvalue_hist(stats: pd.DataFrame, out_dir: Path):
    """
    [Statistical 2] P-value distribution histogram - Validates statistical assumptions.

    Expected: Flat distribution with spike near 0 (if true positives exist).
    Warning signs:
    - Hill shape (peak in middle): Confounding factors or poor normalization
    - U-shape: Issues with statistical test
    - Flat with no spike: No real signal (all null hypothesis)
    """
    if stats is None or stats.empty or "pvalue" not in stats.columns:
        return

    plt.figure(figsize=(10, 6))

    # Filter symbolic p-values (On/Off proteins with p=1e-300)
    real_p = stats.loc[stats["pvalue"] > 1e-10, "pvalue"].dropna()

    if len(real_p) == 0:
        print("[INFO] P-value histogram skipped: No valid p-values")
        plt.close()
        return

    # Plot histogram
    plt.hist(real_p, bins=50, color="#7f7f7f", edgecolor="black", alpha=0.8, linewidth=1.2)

    # Add expected uniform distribution line
    expected_height = len(real_p) / 50  # 50 bins
    plt.axhline(expected_height, color="red", linestyle="--", linewidth=2,
               label="Expected (Uniform Null)", alpha=0.7)

    plt.title("P-value Distribution (Excluding On/Off Proteins)",
              fontsize=14, fontweight="bold")
    plt.xlabel("P-value", fontsize=12)
    plt.ylabel("Frequency", fontsize=12)
    plt.legend(fontsize=10)
    plt.grid(alpha=0.3, axis="y")
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "pvalue_histogram.png", dpi=300, bbox_inches="tight")
    plt.close()


def export_results(out_dir: Path, mat: pd.DataFrame, stats_df: pd.DataFrame, filtered_long: Optional[pd.DataFrame] = None, duplicate_info: Optional[Dict[str, Any]] = None):
    tables = _tables_dir(out_dir)
    mat.to_csv(tables/"matrix_processed.csv")
    if isinstance(stats_df, pd.DataFrame):
        stats_df.to_csv(tables/"stats.csv", index=False)
        if "significant" in stats_df.columns:
            sig = stats_df[stats_df["significant"]]
            if not sig.empty:
                sig.to_csv(tables/"significant_proteins.csv", index=False)
        # Also export FC-threshold proteins if that column exists (single-replicate mode)
        if "passes_fc_threshold" in stats_df.columns:
            fc_only = stats_df[stats_df["passes_fc_threshold"]]
            if not fc_only.empty:
                fc_only.to_csv(tables/"proteins_passing_fc_threshold.csv", index=False)
                print(f"  [EXPORT] Wrote {len(fc_only)} proteins passing fold-change threshold (single-replicate mode)")

        # Create README explaining the ResultType column
        if "ResultType" in stats_df.columns:
            readme_path = tables / "README_stats.txt"
            with open(readme_path, "w") as f:
                f.write("=" * 70 + "\n")
                f.write("STATISTICAL RESULTS FILES - COLUMN REFERENCE\n")
                f.write("=" * 70 + "\n\n")
                f.write("This directory contains differential analysis results.\n\n")
                f.write("KEY COLUMN: ResultType\n")
                f.write("-" * 70 + "\n")
                f.write("The 'ResultType' column indicates how each protein was analyzed:\n\n")
                f.write("1. 'Statistical'\n")
                f.write("   - Standard differential analysis (limma or t-test)\n")
                f.write("   - Protein had quantitative data in BOTH groups\n")
                f.write("   - p-values and q-values from statistical test\n")
                f.write("   - Significance based on q-value < threshold AND |log2FC| > threshold\n\n")
                f.write("2. 'Only_in_<GroupName>'\n")
                f.write("   - On/Off protein analysis (presence/absence)\n")
                f.write("   - Protein detected in ALL replicates of one group\n")
                f.write("   - Protein absent in ALL replicates of the other group\n")
                f.write("   - Represents complete suppression or unique activation\n")
                f.write("   - p-value/q-value set to symbolic value (1e-300, effectively zero)\n")
                f.write("   - log2FC calculated using per-protein noise floor (min - 1.8)\n")
                f.write("   - Always marked as significant=True (extreme fold-change)\n\n")
                f.write("INTERPRETATION NOTES:\n")
                f.write("-" * 70 + "\n")
                f.write("- On/Off proteins represent the most extreme changes possible\n")
                f.write("- These proteins would be excluded from standard statistical analysis\n")
                f.write("- Strict criteria ensures biological confidence (ALL replicates)\n")
                f.write("- Proxy fold-changes are conservative (based on per-protein baseline)\n\n")
                f.write("FILES IN THIS DIRECTORY:\n")
                f.write("-" * 70 + "\n")
                f.write("- stats.csv: All proteins (Statistical + On/Off combined)\n")
                f.write("- significant_proteins.csv: Subset where significant=True\n")
                f.write("- matrix_processed.csv: Quantitative matrix (log2, normalized)\n\n")
                f.write("=" * 70 + "\n")
            print(f"  [EXPORT] Wrote README_stats.txt explaining ResultType column")

    # Only export filtered_long in main_report mode (not available in pg_matrix mode)
    if filtered_long is not None and QUANT_SOURCE == "main_report":
        filtered_long.to_csv(tables/"filtered_long.csv", index=False)

    # Only export duplicates in main_report mode (not applicable in pg_matrix mode)
    if duplicate_info is not None and QUANT_SOURCE == "main_report":
        duplicate_df = duplicate_info['duplicate_df']
        duplicate_file = tables / "duplicate_protein_run_pairs.csv"
        duplicate_df.to_csv(duplicate_file, index=False)
        n_pairs = duplicate_info['n_unique_pairs']
        print(f"  [EXPORT] {n_pairs} duplicate protein-run pairs exported to: duplicate_protein_run_pairs.csv")


def summarize_results(stats_df: pd.DataFrame, out_dir: Path, progress_tracker=None):
    """Print a clean summary of the analysis results with pipeline metrics."""
    print()
    print("=" * 70)
    print("PIPELINE COMPLETE")
    print("=" * 70)

    # Show timing if progress tracker available
    if progress_tracker is not None:
        total_time = progress_tracker.total_elapsed()
        print(f"Total time: {total_time:.1f}s ({total_time/60:.1f} min)")

    # Differential expression results
    if isinstance(stats_df, pd.DataFrame) and len(stats_df) > 0:
        n_sig = int(stats_df['significant'].sum()) if 'significant' in stats_df.columns else 0
        n_fc = int(stats_df['passes_fc_threshold'].sum()) if 'passes_fc_threshold' in stats_df.columns else 0

        # Breakdown by ResultType if available
        if 'ResultType' in stats_df.columns:
            n_stat = int((stats_df['ResultType'] == 'Statistical').sum())
            n_onoff = int((stats_df['ResultType'].str.startswith('Only_in_')).sum())
            print(f"Proteins quantified: {len(stats_df)}")
            print(f"  ├─ Statistical tests: {n_stat}")
            print(f"  └─ On/Off detected: {n_onoff}")

            if 'passes_fc_threshold' in stats_df.columns and n_fc > 0:
                print(f"Passing FC threshold: {n_fc} (single-replicate mode)")
            elif n_sig > 0:
                n_stat_sig = int(((stats_df['significant']) & (stats_df['ResultType'] == 'Statistical')).sum())
                n_onoff_sig = int(((stats_df['significant']) & (stats_df['ResultType'].str.startswith('Only_in_'))).sum())
                print(f"Significant (q < threshold): {n_sig}")
                if n_stat_sig > 0:
                    print(f"  ├─ Statistical: {n_stat_sig}")
                if n_onoff_sig > 0:
                    print(f"  └─ On/Off: {n_onoff_sig}")
        else:
            # Fallback if ResultType not available
            print(f"Proteins tested: {len(stats_df)}")
            if 'passes_fc_threshold' in stats_df.columns and n_fc > 0:
                print(f"Passing FC threshold: {n_fc} (single-replicate mode)")
            elif n_sig > 0:
                print(f"Significant: {n_sig}")

        # Show top hits if available - separate Statistical from On/Off
        if n_sig > 0 and {'qvalue','log2FC','Feature','ResultType'}.issubset(stats_df.columns):
            sig_df = stats_df[stats_df['significant']]

            # Separate by ResultType
            stat_sig = sig_df[sig_df['ResultType'] == 'Statistical']
            onoff_sig = sig_df[sig_df['ResultType'].str.startswith('Only_in_')]

            # Show statistical hits (real p-values)
            if len(stat_sig) > 0:
                top_stat = stat_sig.nsmallest(min(3, len(stat_sig)), 'qvalue')
                print(f"\nTop {len(top_stat)} statistical hits (real p-values):")
                for _, row in top_stat.iterrows():
                    direction = "↑" if row['log2FC'] > 0 else "↓"
                    print(f"  {direction} {row['Feature']}: log2FC={row['log2FC']:.2f}, q={row['qvalue']:.2e}")

            # Show On/Off proteins (proxy statistics)
            if len(onoff_sig) > 0:
                print(f"\nOn/Off proteins detected: {len(onoff_sig)} (complete presence/absence)")
                # Show top 3 by absolute fold-change magnitude
                top_onoff = onoff_sig.reindex(onoff_sig['log2FC'].abs().sort_values(ascending=False).index).head(3)
                for _, row in top_onoff.iterrows():
                    direction = "↑" if row['log2FC'] > 0 else "↓"
                    print(f"  {direction} {row['Feature']}: log2FC={row['log2FC']:.2f} (proxy, q=symbolic)")
    else:
        print("No differential expression results")

    # Output location
    base = Path(out_dir)
    print(f"\nResults: {display_path(base)}")

    # Count files in each subdirectory
    for sub in ["tables", "qc", "figures", "logs"]:
        p = base / sub
        if p.exists():
            n_files = len(list(p.glob("*")))
            if n_files > 0:
                print(f"  {sub}/: {n_files} files")

    print("=" * 70)


def check_data_quality(mat: pd.DataFrame) -> Dict[str, Any]:
    """
    Perform data quality checks and display informative warnings if issues detected.
    Always warns, never fails - user decides whether to proceed.

    Args:
        mat: The matrix to check

    Returns:
        Dict with quality metrics
    """
    # Calculate quality metrics
    checks: Dict[str, Any] = {
        "has_data": len(mat) > 0,
        "proteins": int(mat.shape[0]) if mat is not None else 0,
        "samples": int(mat.shape[1]) if mat is not None else 0,
        "missing_data_pct": float((mat.isna().sum().sum() / mat.size) * 100) if (mat is not None and mat.size > 0) else 100.0,
    }

    # Collect any quality issues
    issues = []

    if checks["samples"] < 2:
        issues.append(f"Very few samples detected: {checks['samples']} sample(s)")
        issues.append("  -> Differential analysis requires at least 2 samples per condition")

    if checks["missing_data_pct"] > 50:
        issues.append(f"High missing data: {checks['missing_data_pct']:.1f}% missing values")
        issues.append("  -> Consider adjusting FILTERING_FDR or checking input data quality")

    if checks["proteins"] > 0 and checks["proteins"] < 100:
        issues.append(f"Low protein count: {checks['proteins']} proteins detected")
        issues.append("  -> Typical experiments yield 500-5000+ proteins")
        issues.append(f"  -> Check: FDR cutoff (currently {FILTERING_FDR}), FASTA file, or MS data quality")

    # Display consolidated warning if any issues found
    if issues:
        print("\n" + "="*70)
        print("[WARNING] DATA QUALITY WARNINGS")
        print("="*70)
        for issue in issues:
            print(issue)
        print("\nPipeline will continue, but results may be unreliable.")
        print("Review settings and data before interpreting results.")
        print("="*70 + "\n")
    else:
        # Optionally print a brief quality summary when data looks good
        print(f"[QC] Data quality OK: {checks['proteins']} proteins, {checks['samples']} samples, {checks['missing_data_pct']:.1f}% missing")

    return checks

# %%
# [8] Pipeline & Orchestration

def acquire_report(diann_path: str,
                   raw_dir: Path,
                   raw_glob: str,
                   out_dir: Path,
                   report_file: str) -> Tuple[Path, Dict[str, Any]]:
    """Acquire DIA-NN report based on STARTING_POINT setting.
    Returns (report_path, info_dict) where info_dict captures decision and files.

    Uses STARTING_POINT to determine behavior:
    - "raw_files": Run DIA-NN on raw MS files to generate new report
    - "diann_output": Use existing report file (must exist in OUT_DIR)

    Note: DIA-NN 2.0+ only generates .parquet format (no .tsv created)
    """
    report_full_path = out_dir / report_file
    info: Dict[str, Any] = {"mode": None, "resolved_raws": [], "report": str(report_full_path)}

    if STARTING_POINT == "diann_output":
        # Mode: Start from existing report
        report_base_dir = report_full_path.parent
        possible_names = [report_full_path.stem, "diann_report", "report", "Report"]
        # DIA-NN 2.0+ only creates .parquet (check .parquet first, .tsv for legacy compatibility)
        possible_extensions = [".parquet", ".tsv"]

        found_report = None
        for name in possible_names:
            for ext in possible_extensions:
                candidate = report_base_dir / (name + ext)
                if candidate.exists():
                    found_report = candidate
                    break
            if found_report:
                break

        if found_report:
            print(f"[REPORT] Using existing report: {display_path(found_report)}")
            info["mode"] = "reuse"
            info["report"] = str(found_report)
            return found_report, info
        else:
            raise FileNotFoundError(
                f"STARTING_POINT='diann_output' but no report found in: {display_path(report_base_dir)}\n"
                f"Looked for: {', '.join([n + '{.tsv,.parquet}' for n in set(possible_names)])}\n"
                f"Either:\n"
                f"  1. Set STARTING_POINT='raw_files' to run DIA-NN first, OR\n"
                f"  2. Ensure a DIA-NN report exists at the specified location"
            )

    elif STARTING_POINT == "raw_files":
        # Mode: Start from raw files - run DIA-NN
        print("[REPORT] Starting from raw MS files, running DIA-NN...")
        files = resolve_raw_files(raw_dir, raw_glob)
        info["resolved_raws"] = [str(p) for p in files]
        _validate_input_paths(diann_path, [str(p) for p in files])

        rpt = run_diann(diann_path, [str(p) for p in files], out_dir,
                        use_library_free=True if LIBRARY_FILE is None else False,
                        library=LIBRARY_FILE,
                        fasta_file=FASTA_FILE,
                        threads=DIANN_THREADS, fdr=DIANN_FDR, report_file=report_file)
        info["mode"] = "run"
        info["report"] = str(rpt)
        return rpt, info

    else:
        raise ValueError(f"Invalid STARTING_POINT: '{STARTING_POINT}'. Must be 'raw_files' or 'report'")


def write_run_manifest(out_dir: Path, manifest: Dict[str, Any]):
    manifest_path = Path(out_dir)/"run_manifest.json"
    write_text(manifest_path, json.dumps(manifest, indent=2))
    print("[MANIFEST] Wrote:", display_path(manifest_path))


def pipeline(diann_path: str,
             raw_dir: Path,
             raw_glob: str,
             out_dir: Path,
             design_path: Optional[Path],
             params: Dict[str, Any]) -> Tuple[Path, pd.DataFrame]:
    out_dir = Path(out_dir)
    t0_pipeline = time.time()

    # Progress tracker steps
    progress = ProgressTracker()
    progress.start(["Acquire report", "Load report", "Filter FDR", "Create matrix", "Log2/Normalize/Fork",
                    "Attach metadata", "Statistics", "Plots", "Export & Summary", "Manifest"])

    # =========================================================================
    # PHASE 1/2: DIA-NN Search
    # =========================================================================
    print("=" * 70)
    print("PHASE 1/2: DIA-NN Search")
    print("=" * 70)

    # Step 1: Acquire report (run DIA-NN or skip based on STARTING_POINT)
    if STARTING_POINT == "raw_files":
        rpt, rpt_info = acquire_report(diann_path, raw_dir, raw_glob, out_dir,
                                       report_file=REPORT_FILE)
        progress.update("Acquire report")
    else:
        # Skip DIA-NN execution, will load existing files
        rpt_info = {"mode": "skipped", "resolved_raws": [], "report": "N/A"}
        progress.update("Acquire report")

    # =========================================================================
    # PHASE 2/2: Python Analysis
    # =========================================================================
    print("=" * 70)
    print("PHASE 2/2: Python Analysis")
    print("=" * 70)
    print()

    # Step 2-4: Load quantification data (unified path for both modes)
    # Provide raw_dir/raw_glob for validation only when STARTING_POINT='raw_files'
    mat, duplicate_info, df_filt, pr_counts = load_quantification_data(
        source_type=QUANT_SOURCE,
        out_dir=out_dir,
        report_file=REPORT_FILE,
        fdr_cutoff=params["FILTERING_FDR"],
        filter_precursor_fdr=params["FILTER_PRECURSORS"],
        raw_dir=raw_dir if STARTING_POINT == "raw_files" else None,
        raw_glob=raw_glob if STARTING_POINT == "raw_files" else None
    )

    # Update progress tracker (steps may have been skipped internally)
    progress.update("Load report")
    progress.update("Filter FDR")
    progress.update("Create matrix")

    # Step 5: Log2 → Normalize → Fork
    mat_log = safe_log2(mat)
    mat_norm = normalize_matrix(mat_log, mode=params["NORMALIZATION_MODE"])

    # Step 6: Data Forking (Stats vs Visualization)
    # Branch A: Statistics (Honest Data with NaNs)
    # We pass the normalized data with NaNs to the stats engine.
    # Existing upstream filtering ensures rows aren't empty.
    # Stats engines (limma/t-test) handle NaNs natively.
    mat_stats = mat_norm.copy()

    # Quality check on statistical data (honest data with NaNs)
    check_data_quality(mat_stats)

    # Branch B: Visualization (Complete Data via Imputation)
    # PCA and heatmaps require complete matrices (no NaNs).
    # Left-censored imputation fills missing values for plotting only.
    mat_viz = left_censored_impute(mat_norm)

    progress.update("Log2/Normalize/Fork")

    # Step 7: Metadata attach (mandatory design)
    if design_path and Path(design_path).exists():
        design = pd.read_csv(design_path)
    else:
        raise FileNotFoundError("DESIGN_PATH not found. Provide CSV with columns: Filename,Sample,Condition.")
    # Use mat_viz columns for validation (both matrices have same columns)
    _validate_design(design, list(mat_viz.columns))
    meta = match_metadata_to_runs(mat_viz, design); progress.update("Attach metadata")

    # Step 7.5: Advanced QC Plots (using normalized data with NaNs for honest metrics)
    print("\nGenerating advanced QC visualizations...")
    plot_id_counts(mat_log, meta, RESULTS_DIR, df_filt, pr_counts)  # Identification depth per sample
    plot_normalization_check(mat_log, mat_norm, meta, RESULTS_DIR)  # Before/after comparison
    plot_cv_density(mat_norm, meta, RESULTS_DIR)            # Reproducibility assessment
    plot_missingness_heatmap(mat_norm, meta, RESULTS_DIR)   # Data completeness map
    plot_dynamic_range(mat_norm, RESULTS_DIR)               # Detection range curve
    print("  [QC] Generated 5 advanced QC plots in results/qc/")
    progress.update("Advanced QC")

    # Step 8: Statistics (using honest data with NaNs)
    stats = perform_differential_analysis(mat_stats, meta,
                                          log2fc_threshold=params["LOG2FC_THRESHOLD"],
                                          q_threshold=params["Q_THRESHOLD"],
                                          method=params["DEA_METHOD"],
                                          reference_group=params["REFERENCE_GROUP"])
    progress.update("Statistics")

    # Step 9: Plots (using complete imputed data)
    # Note: We pass 'meta' to these functions so they can label plots
    # with the readable 'Sample' name instead of the technical 'Filename'.
    if PLOT_CORRELATION:  plot_correlation(mat_viz, meta, out_dir=RESULTS_DIR)
    if PLOT_PCA:          plot_pca(mat_viz, meta, out_dir=RESULTS_DIR)
    if PLOT_HEATMAP:      plot_heatmap(mat_viz, meta, stats, out_dir=RESULTS_DIR)
    if PLOT_VOLCANO:      plot_volcano(stats, out_dir=RESULTS_DIR, q_thr=params["Q_THRESHOLD"], fc_thr=params["LOG2FC_THRESHOLD"])
    if PLOT_VOLCANO_INTERACTIVE:
        plot_volcano_interactive(stats, out_dir=RESULTS_DIR, q_thr=params["Q_THRESHOLD"], fc_thr=params["LOG2FC_THRESHOLD"])

    # Advanced statistical plots (require AveExpr column in stats)
    # Extract group names for MA plot labeling
    if not stats.empty and "GroupA" in stats.columns and "GroupB" in stats.columns:
        g1_label = stats["GroupA"].iloc[0]
        g2_label = stats["GroupB"].iloc[0]
        plot_ma(stats, out_dir=RESULTS_DIR, g1=g1_label, g2=g2_label)
        plot_pvalue_hist(stats, out_dir=RESULTS_DIR)

    progress.update("Plots")

    # Step 10: Export & Summary
    # Export the visualization matrix (complete data) for user inspection
    export_results(RESULTS_DIR, mat_viz, stats, df_filt, duplicate_info)
    summarize_results(stats, RESULTS_DIR, progress)
    progress.update("Export & Summary")

    # Step 10: Manifest
    manifest = {
        "pipeline_version": "4.1.0",
        "timestamp": datetime.datetime.now().isoformat(timespec='seconds'),
        "total_time_seconds": round(time.time()-t0_pipeline, 2),
        "paths": {
            "DIANN_PATH": str(DIANN_PATH),
            "RAW_DIR": str(RAW_DIR),
            "RAW_GLOB": RAW_GLOB,
            "FASTA_FILE": str(FASTA_FILE) if FASTA_FILE else None,
            "LIBRARY_FILE": str(LIBRARY_FILE) if LIBRARY_FILE else None,
            "REPORT_FILE": REPORT_FILE,
            "OUT_DIR": str(OUT_DIR),
            "RESULTS_DIR": str(RESULTS_DIR),
            "DESIGN_PATH": str(DESIGN_PATH),
        },
        "pipeline_control": {
            "STARTING_POINT": STARTING_POINT,
            "QUANT_SOURCE": QUANT_SOURCE,
        },
        "diann_search": {
            "LIBRARY_MODE": LIBRARY_MODE,
            "SAVE_LIBRARY": SAVE_LIBRARY,
            "DIANN_GENERATE_MATRICES": DIANN_GENERATE_MATRICES,
            "DIANN_THREADS": DIANN_THREADS,
            "DIANN_FDR": DIANN_FDR,
            "DIANN_PROTEASE": DIANN_PROTEASE,
            "DIANN_MISSED_CLEAVAGES": DIANN_MISSED_CLEAVAGES,
            "DIANN_FIXED_MODIFICATIONS": DIANN_FIXED_MODIFICATIONS,
            "DIANN_VARIABLE_MODIFICATIONS": DIANN_VARIABLE_MODIFICATIONS,
            "DIANN_MBR": DIANN_MBR,
            "DIANN_MASS_ACC": DIANN_MASS_ACC,
            "DIANN_MS1_ACCURACY": DIANN_MS1_ACCURACY,
            "DIANN_EXTRA_ARGS": DIANN_EXTRA_ARGS,
        },
        "python_analysis": {
            "FILTERING_FDR": params["FILTERING_FDR"],
            "FILTER_PRECURSORS": params["FILTER_PRECURSORS"],
            "NORMALIZATION_MODE": params["NORMALIZATION_MODE"],
            "DEA_METHOD": params["DEA_METHOD"],
            "LOG2FC_THRESHOLD": params["LOG2FC_THRESHOLD"],
            "Q_THRESHOLD": params["Q_THRESHOLD"],
            "REFERENCE_GROUP": REFERENCE_GROUP,
            "IMPUTATION_STRATEGY": "Hard Fork (Stats: NaNs, Viz: Left-Censored)",
        },
        "plot_toggles": {
            "PLOT_PCA": PLOT_PCA,
            "PLOT_CORRELATION": PLOT_CORRELATION,
            "PLOT_HEATMAP": PLOT_HEATMAP,
            "PLOT_VOLCANO": PLOT_VOLCANO,
            "PLOT_VOLCANO_INTERACTIVE": PLOT_VOLCANO_INTERACTIVE,
        },
        "advanced_plots": {
            "qc_plots": [
                "qc_identifications.png",
                "qc_normalization_check.png",
                "qc_cv_distribution.png",
                "qc_missingness.png",
                "qc_dynamic_range.png"
            ],
            "statistical_plots": [
                "ma_plot.png",
                "pvalue_histogram.png"
            ],
            "note": "Advanced plots always generated (v4.1.0+)"
        },
        "execution_info": rpt_info,
        "data_counts": {
            "n_features": int(mat_viz.shape[0]),
            "n_samples": int(mat_viz.shape[1])
        }
    }
    write_run_manifest(RESULTS_DIR, manifest)
    progress.update("Manifest")

    return out_dir, stats


# %%
# [9] Error Handling

def troubleshoot_error(error: Exception):
    msg = str(error)
    etype = type(error).__name__
    print(f"\n[ERROR] Error encountered:\n        {msg}\n")

    if etype == "FileNotFoundError" and "design" in msg.lower():
        print("[SOLUTION] Provide DESIGN_PATH CSV with columns: Filename,Sample,Condition")
    elif etype == "FileNotFoundError" and "diann" in msg.lower():
        print("[SOLUTION] Install DIA-NN and set DIANN_PATH correctly (e.g., C\\Program Files\\DIA-NN\\diann.exe)")
    elif etype == "PermissionError":
        print("[SOLUTION] Check write permissions for OUT_DIR and RESULTS_DIR")
    elif etype == "RuntimeError" and "DIA-NN failed" in msg:
        print("[SOLUTION] Inspect logs in OUT_DIR\\logs to diagnose DIA-NN errors")
    elif etype == "ValueError" and "Design" in msg:
        print("[SOLUTION] Ensure design.csv 'Sample' column matches DIA-NN Run names exactly")
    elif etype == "ValueError" and "Need exactly 2 conditions" in msg:
        print("[SOLUTION] Pipeline supports 2-group tests; for multi-group, split contrasts or plan a later version")
    elif etype == "ValueError" and "REFERENCE_GROUP" in msg:
        print("[SOLUTION] Check that REFERENCE_GROUP matches one of the condition names in your design file")
    elif "No RAW files found" in msg:
        print("[SOLUTION] Check RAW_DIR and RAW_GLOB - confirm files exist and extensions match")
    elif "[FILTER] n= 0" in msg or "matrix" in msg.lower():
        print("[SOLUTION] Filtering removed all rows or matrix empty - consider a higher FILTERING_FDR (main_report mode only)")
    elif isinstance(error, EmptyDataError):
        print("[SOLUTION] No data in report file - confirm DIA-NN completed and wrote a non-empty report")
    elif "duplicate" in msg.lower() and "Sample" in msg:
        print("[SOLUTION] Duplicate sample names detected - check 'Sample' column in design.csv")
    elif "Report does not match expected RAW files" in msg:
        print("[SOLUTION] The report appears to be from a different experiment than the RAW files")
        print("           Options:")
        print("           - Set STARTING_POINT='raw_files' to generate a fresh report from current RAW files")
        print("           - Or point RAW_DIR to the correct folder that matches this report")

    print("\n[INFO] Logs (if any):", display_path(Path(OUT_DIR)/"logs"))

# %%
# [10] Entrypoint

def main():
    validate_and_display_config()

    params = dict(
        FILTERING_FDR=FILTERING_FDR,
        FILTER_PRECURSORS=FILTER_PRECURSORS,
        NORMALIZATION_MODE=NORMALIZATION_MODE,
        DEA_METHOD=DEA_METHOD,  # Statistical method for differential expression
        LOG2FC_THRESHOLD=LOG2FC_THRESHOLD,
        Q_THRESHOLD=Q_THRESHOLD,
        REFERENCE_GROUP=REFERENCE_GROUP,  # Baseline group for fold change calculation
    )

    try:
        result_dir, stats = pipeline(
            diann_path=DIANN_PATH,
            raw_dir=RAW_DIR,
            raw_glob=RAW_GLOB,
            out_dir=OUT_DIR,
            design_path=DESIGN_PATH,
            params=params,
        )
        print(f"Done. Analysis results in: {display_path(RESULTS_DIR)}")
    except Exception as e:
        try:
            troubleshoot_error(e)
        except NameError:
            print("\n[ERROR] Error encountered:", e)
        raise


if __name__ == "__main__":
    main()