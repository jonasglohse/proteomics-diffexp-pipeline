"""
pipeline_core.utils
~~~~~~~~~~~~~~~~~~~
Pure helper functions with no internal cross-dependencies.
Extracted verbatim from diann_pipeline_full.py (v4.1.0).
"""
from __future__ import annotations

import re
import time
from pathlib import Path

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Pattern to identify contaminant/decoy proteins (CONT_, CON__, REV_, DECOY_)
_contam_pat = re.compile(r'^(?:CONT_|CON__|REV_|REV__|DECOY_)', re.IGNORECASE)


# ---------------------------------------------------------------------------
# Path / filename helpers
# ---------------------------------------------------------------------------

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
    return Path(str(filename)).stem


# ---------------------------------------------------------------------------
# I/O helper
# ---------------------------------------------------------------------------

def write_text(p: Path, s: str):
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        f.write(s)


# ---------------------------------------------------------------------------
# Numeric transforms
# ---------------------------------------------------------------------------

def safe_log2(x):
    """Log2 transform preserving pandas type (0->NaN before log)."""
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


# ---------------------------------------------------------------------------
# Progress tracking
# ---------------------------------------------------------------------------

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
