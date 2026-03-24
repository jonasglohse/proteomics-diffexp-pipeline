"""
pipeline_core.stats
~~~~~~~~~~~~~~~~~~~
Statistical analysis: limma, t-test, on/off protein detection.
Extracted verbatim from diann_pipeline_full.py (v4.1.0).
"""
from __future__ import annotations

from typing import Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

# Optional R integration for limma (graceful degradation if unavailable).
# Import is deferred to first use via _ensure_rpy2() to avoid crashing at
# module import time when R is misconfigured.
R_AVAILABLE: Optional[bool] = None  # None = not yet checked
ro = None
importr = None
pandas2ri = None
numpy2ri = None
localconverter = None


def _ensure_rpy2() -> bool:
    """Lazy-load rpy2 on first use. Returns True if available."""
    global R_AVAILABLE, ro, importr, pandas2ri, numpy2ri, localconverter
    if R_AVAILABLE is not None:
        return R_AVAILABLE
    try:
        from rpy2 import robjects as _ro
        from rpy2.robjects import pandas2ri as _p2ri
        from rpy2.robjects import numpy2ri as _n2ri
        from rpy2.robjects.packages import importr as _importr
        from rpy2.robjects.conversion import localconverter as _lc
        ro = _ro
        pandas2ri = _p2ri
        numpy2ri = _n2ri
        importr = _importr
        localconverter = _lc
        R_AVAILABLE = True
    except Exception:
        R_AVAILABLE = False
    return R_AVAILABLE


# ---------------------------------------------------------------------------
# Limma availability check
# ---------------------------------------------------------------------------

def check_limma_available() -> Tuple[bool, str]:
    """
    Check if limma is available via R and rpy2.

    Returns:
        (available: bool, message: str)
    """
    if not _ensure_rpy2():
        return False, "rpy2 not installed or R not available (pip install rpy2)"

    try:
        limma = importr('limma')
        return True, "limma available"
    except Exception as e:
        return False, f"limma not available in R ({str(e)})"


# ---------------------------------------------------------------------------
# Group order resolution
# ---------------------------------------------------------------------------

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
    baseline_keywords = ['control', 'ctrl', 'baseline', 'wt', 'wildtype',
                         'low', 'untreated', 'vehicle', 'mock', 'placebo']

    # Check if exactly one group matches a baseline keyword
    matches = []
    for g in groups:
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


# ---------------------------------------------------------------------------
# Limma analysis
# ---------------------------------------------------------------------------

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
            print("  [WARNING] Only 1 replicate per group. Limma requires n>=2.")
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
        mask_quantifiable = (n_valid_g1 >= 2) & (n_valid_g2 >= 2)

        mat_filtered = mat.loc[mask_quantifiable].copy()

        n_filtered = len(mat) - len(mat_filtered)
        if n_filtered > 0:
            print(f"  [LIMMA] Filtered {n_filtered} proteins (n < 2 in at least one group).")

        if mat_filtered.empty:
            raise ValueError("No quantifiable proteins remaining (n < 2 in all comparisons).")

        # --- ATOMIC R EXECUTION ---
        # [FIX] Use ONLY pandas2ri (not numpy2ri) to prevent recarray conversion.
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

        # Check protein IDs match
        if set(results.index) != set(mat_filtered.index):
            print("  [WARNING] Limma result IDs don't exactly match input (R may have sanitized names)")
            missing = set(mat_filtered.index) - set(results.index)
            extra = set(results.index) - set(mat_filtered.index)
            if missing:
                print(f"  [WARNING] Missing IDs: {list(missing)[:5]}" + (" ..." if len(missing) > 5 else ""))
            if extra:
                print(f"  [WARNING] Extra IDs: {list(extra)[:5]}" + (" ..." if len(extra) > 5 else ""))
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


# ---------------------------------------------------------------------------
# T-test analysis
# ---------------------------------------------------------------------------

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
        if len(a) == 0 or len(b) == 0:
            p = np.nan; l2fc = np.nan
        elif len(a) == 1 and len(b) == 1:
            p = np.nan  # Cannot calculate p-value with single replicates
            l2fc = b[0] - a[0]  # Direct log2 fold change calculation (g2 - g1)
        elif len(a) == 1 or len(b) == 1:
            p = ttest_ind(a, b, equal_var=False, nan_policy="omit").pvalue
            l2fc = np.nanmean(b) - np.nanmean(a)  # g2 - g1
        else:
            p = ttest_ind(a, b, equal_var=False, nan_policy="omit").pvalue
            l2fc = np.nanmean(b) - np.nanmean(a)  # g2 - g1

        rows.append((feat, g1, g2, l2fc, ave_expr, p))

    df = pd.DataFrame(rows, columns=["Feature","GroupA","GroupB","log2FC","AveExpr","pvalue"]).dropna(subset=["log2FC"])

    if len(df):
        if single_replicate_warning:
            df["qvalue"] = np.nan
            df["passes_fc_threshold"] = df["log2FC"].abs() >= log2fc_threshold
            df["significant"] = False  # No statistical significance without replicates
            print(f"  [STATS] tested: {len(df)} proteins")
            print(f"  [STATS] Note: With single replicates, 'passes_fc_threshold' indicates |log2FC| >= {log2fc_threshold}")
            print(f"  [STATS] 'significant' is False for all (no statistical test possible)")
            print(f"  [STATS] Proteins with |log2FC| >= {log2fc_threshold}: {int(df['passes_fc_threshold'].sum())}")
        else:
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


# ---------------------------------------------------------------------------
# On/Off protein detection
# ---------------------------------------------------------------------------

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
    only_in_g1 = has_g1 & (mat[g2_cols].isna().all(axis=1))
    only_in_g2 = (mat[g1_cols].isna().all(axis=1)) & has_g2

    if not only_in_g1.any() and not only_in_g2.any():
        return pd.DataFrame()

    rows = []
    SYMBOLIC_P = 1e-300  # Effectively zero, but valid for logging

    # Process "Only in G1" (Suppressed in G2)
    for feat in mat[only_in_g1].index:
        real_vals = mat.loc[feat, g1_cols]
        mean_g1 = real_vals.mean()

        # Calculate Proxy for G2 (Per-protein noise floor)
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
            "AveExpr": mat.loc[feat].mean(skipna=True),
            "pvalue": SYMBOLIC_P,
            "qvalue": SYMBOLIC_P,
            "significant": True,
            "ResultType": f"Only_in_{g1}"
        })

    # Process "Only in G2" (Appeared in G2)
    for feat in mat[only_in_g2].index:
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
            "AveExpr": mat.loc[feat].mean(skipna=True),
            "pvalue": SYMBOLIC_P,
            "qvalue": SYMBOLIC_P,
            "significant": True,
            "ResultType": f"Only_in_{g2}"
        })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# High-level differential analysis
# ---------------------------------------------------------------------------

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
