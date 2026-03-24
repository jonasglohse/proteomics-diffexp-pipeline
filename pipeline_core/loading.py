"""
pipeline_core.loading
~~~~~~~~~~~~~~~~~~~~~
Data loading, column resolution, FDR filtering, matrix creation,
and design file validation.
Extracted verbatim from diann_pipeline_full.py (v4.1.0).
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Sequence, Dict, Any, Tuple, List

import numpy as np
import pandas as pd

from .utils import (
    display_path,
    extract_sample_basename,
    _looks_like_path_or_raw,
    _contam_pat,
)


# ---------------------------------------------------------------------------
# Raw file resolution
# ---------------------------------------------------------------------------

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


# ---------------------------------------------------------------------------
# Report loading
# ---------------------------------------------------------------------------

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
            basename = extract_sample_basename(run_str)
        else:
            basename = run_str
        report_basenames.add(basename)

    # Normalize expected RAW files to basenames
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

        error_msg.append("\nThis report appears to be from a different experiment!")
        error_msg.append("   Either re-run DIA-NN or point to the correct RAW_DIR")

        raise ValueError("\n".join(error_msg))

    # If we get here, the report matches
    print(f"  [VALIDATE] [OK] Report matches all {len(expected_basenames)} expected RAW files")


# ---------------------------------------------------------------------------
# Column mapping & filtering
# ---------------------------------------------------------------------------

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


def standardize_columns(df: pd.DataFrame, std: Dict[str, str]) -> pd.DataFrame:
    """Rename DataFrame columns to standardized names defined by std mapping (raw -> std)."""
    rename_map = {raw: std[raw] for raw in std if raw in df.columns}
    return df.rename(columns=rename_map)


def filter_fdr_and_contaminants(df: pd.DataFrame, std: Dict[str, str], fdr: float, filter_precursor_fdr: bool = False) -> pd.DataFrame:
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
        print(f"  [FILTER] Filtering FDR (protein-level) <= {fdr}: {before_prot} -> {after_prot} rows")

    # Only apply precursor-level FDR if requested (for peptide-level analysis)
    if filter_precursor_fdr and "QPrec_Std" in d.columns:
        before_prec = len(d)
        d = d[d["QPrec_Std"] <= fdr]
        after_prec = len(d)
        print(f"  [FILTER] Filtering FDR (precursor-level) <= {fdr}: {before_prec} -> {after_prec} rows")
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


# ---------------------------------------------------------------------------
# Matrix creation
# ---------------------------------------------------------------------------

def create_matrix_from_long(df: pd.DataFrame, std: Dict[str, str], feature_level: str = "protein") -> Tuple[pd.DataFrame, Optional[Dict[str, Any]]]:
    """
    Pivot DIA-NN long-format table to features x runs matrix.

    Requires (after standardization):
      - Run_Std, Protein_Std, Intensity_Std

    Returns:
      - Matrix (features x runs)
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

    # Normalize run names (strip paths/.raw if present)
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

    # Pivot to feature x run (aggfunc="mean" automatically averages duplicates)
    mat = d.pivot_table(index=prot_col, columns=run_col, values=inten_col, aggfunc="mean")
    mat = mat.sort_index()

    print("  [MATRIX] shape:", mat.shape)
    return mat, duplicate_info


# ---------------------------------------------------------------------------
# Precursor counts from pr_matrix
# ---------------------------------------------------------------------------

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


# ---------------------------------------------------------------------------
# High-level loader
# ---------------------------------------------------------------------------

def load_quantification_data(
    source_type: str,
    out_dir: Path,
    report_file: str,
    fdr_cutoff: float,
    filter_precursor_fdr: bool,
    raw_dir: Optional[Path] = None,
    raw_glob: Optional[str] = None
) -> Tuple[pd.DataFrame, Optional[Dict[str, Any]], Optional[pd.DataFrame], Any]:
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

        # Create matrix: proteins x samples
        mat = df.set_index(protein_col)[sample_cols].copy()

        # Clean column names (remove full paths, keep only basename)
        mat.columns = [extract_sample_basename(c) for c in mat.columns]

        print(f"  [MATRIX] Loaded from pg_matrix.tsv: {mat.shape[0]} proteins x {mat.shape[1]} samples")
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

        print(f"  [MATRIX] Created from report: {mat.shape[0]} proteins x {mat.shape[1]} samples")
        print(f"  [MATRIX] Filtering FDR: {fdr_cutoff} (applied by Python)")

        return mat, duplicate_info, df_filt, None

    else:
        raise ValueError(f"Invalid QUANT_SOURCE: '{source_type}'. Must be 'matrix' or 'report'")


# ---------------------------------------------------------------------------
# Design file validation & metadata matching
# ---------------------------------------------------------------------------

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
    design_df = design_df[design_df["Filename"].isin(cols)].copy()

    # We need the output to be indexed by 'Run' (the matrix columns)
    # The 'Run' for the pipeline is the 'Filename' from the design
    design_df = design_df.rename(columns={"Filename": "Run"})

    # Check uniqueness
    if design_df["Run"].duplicated().any():
        raise ValueError("Duplicate runs detected in design filtering.")

    # Reindex to match the exact order of columns in the matrix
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
