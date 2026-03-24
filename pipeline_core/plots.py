"""
pipeline_core.plots
~~~~~~~~~~~~~~~~~~~
All plotting functions plus result export and summary utilities.
Extracted verbatim from diann_pipeline_full.py (v4.1.0).
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional, Dict, Any, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA

from .utils import display_path, extract_sample_basename


# ---------------------------------------------------------------------------
# Visual style constants (colorblind-friendly, based on Okabe-Ito / seaborn)
# ---------------------------------------------------------------------------

DPI = 300

# Core palette
COLOR_PRIMARY   = "#0173B2"   # blue  -- main data, bars panel 1
COLOR_SECONDARY = "#029E73"   # green -- bars panel 2
COLOR_ACCENT    = "#D55E00"   # red-orange -- significant, thresholds
COLOR_NEUTRAL   = "#949494"   # grey  -- non-significant
COLOR_HIGHLIGHT = "#CC78BC"   # purple -- on/off proteins
COLOR_LOWESS    = "#56B4E9"   # light blue -- trend lines

# Reference / threshold lines (neutral — never a condition color)
COLOR_REFERENCE = "#555555"    # dark grey for threshold/reference lines

# Condition palette (ordered list — first condition gets first color, etc.)
CONDITION_COLORS = [COLOR_PRIMARY, COLOR_SECONDARY, "#D55E00", "#CC78BC", "#56B4E9"]

# Font sizes
FONT_TITLE      = 14
FONT_LABEL      = 12
FONT_LEGEND     = 10
FONT_ANNOTATION = 9
TITLE_WEIGHT    = "bold"

# Grid
GRID_ALPHA = 0.3
GRID_STYLE = "--"

# Scatter
SCATTER_SM  = 20
SCATTER_LG  = 60
SCATTER_ALPHA_LO = 0.4
SCATTER_ALPHA_HI = 0.7

_style_applied = False


def _apply_style():
    """Apply global seaborn/matplotlib style (idempotent)."""
    global _style_applied
    if _style_applied:
        return
    sns.set_context("notebook")
    sns.set_style("whitegrid")
    plt.rcParams.update({
        "figure.dpi": DPI,
        "savefig.dpi": DPI,
        "axes.titlesize": FONT_TITLE,
        "axes.titleweight": TITLE_WEIGHT,
        "axes.labelsize": FONT_LABEL,
        "legend.fontsize": FONT_LEGEND,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
    })
    _style_applied = True


def _get_condition_palette(design: pd.DataFrame) -> dict:
    """Return a deterministic {condition: color} mapping.

    Conditions are sorted alphabetically so the first condition always gets
    COLOR_PRIMARY, the second gets COLOR_SECONDARY, etc.  This guarantees
    identical coloring across every plot regardless of DataFrame row order.
    """
    conditions = sorted(design["Condition"].unique())
    return {c: CONDITION_COLORS[i % len(CONDITION_COLORS)] for i, c in enumerate(conditions)}


def _ordered_samples(design: pd.DataFrame) -> list:
    """Return sample display names in a deterministic order.

    Sorted by (condition alphabetical, sample name alphabetical).
    Every per-sample plot should use this ordering.
    """
    ordered = design.sort_values(["Condition", "Sample"])
    return list(ordered["Sample"])


# ---------------------------------------------------------------------------
# Directory helpers
# ---------------------------------------------------------------------------

def _qc_dir(base: Path) -> Path:
    d = Path(base)/"qc"; d.mkdir(parents=True, exist_ok=True); return d


def _figures_dir(base: Path) -> Path:
    d = Path(base)/"figures"; d.mkdir(parents=True, exist_ok=True); return d


def _tables_dir(base: Path) -> Path:
    d = Path(base)/"tables"; d.mkdir(parents=True, exist_ok=True); return d


# ---------------------------------------------------------------------------
# QC plots
# ---------------------------------------------------------------------------

def plot_correlation(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path):
    """
    Plots Pearson correlation between samples.
    Uses 'Sample' from metadata for axis labels.
    """
    _apply_style()
    c = mat.corr()

    # Create mapping: Filename -> Sample Name
    name_map = dict(zip(design["Run"], design["Sample"]))
    labels = [name_map.get(col, col) for col in c.columns]

    plt.figure(figsize=(10, 8))
    sns.heatmap(c, annot=False, cmap="coolwarm",
                xticklabels=labels, yticklabels=labels)
    plt.title("Sample Correlation Matrix")
    plt.xticks(rotation=90)
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir)/"correlation.png")
    plt.close()


def plot_pca(mat: pd.DataFrame, design: pd.DataFrame | pd.Series, out_dir: Path):
    """
    PCA plot using the top 500 variable proteins.
    Annotates points using 'Sample' column from design.
    """
    _apply_style()
    # Filter for top 500 variable features
    m_var = mat.var(axis=1).sort_values(ascending=False).head(500).index
    mat_sub = mat.loc[m_var].dropna(axis=0, how="any")

    if mat_sub.shape[0] < 3:
        print("  [PCA] Not enough variable proteins for PCA.")
        return

    # Transpose for PCA (Samples as rows)
    X = mat_sub.T

    if not isinstance(design, pd.DataFrame):
        print("  [PCA] Skipping PCA (design not provided)")
        return

    palette = _get_condition_palette(design)
    cond = design.set_index("Run").reindex(X.index)

    pca = PCA(n_components=2)
    coords = pca.fit_transform(X)

    # Create DataFrame for plotting
    pca_df = pd.DataFrame(coords, columns=["PC1", "PC2"], index=X.index)
    pca_df["Condition"] = cond["Condition"]
    pca_df["Sample"] = cond["Sample"]  # Add readable name

    plt.figure(figsize=(10, 8))
    sns.scatterplot(data=pca_df, x="PC1", y="PC2", hue="Condition",
                    palette=palette, s=100)

    # Annotate with the readable 'Sample' name
    for i in range(pca_df.shape[0]):
        x_pos = pca_df.iloc[i]["PC1"]
        y_pos = pca_df.iloc[i]["PC2"]
        label = pca_df.iloc[i]["Sample"]

        plt.annotate(
            label,
            (x_pos, y_pos),
            textcoords="offset points",
            xytext=(5, 5),
            ha='left',
            fontsize=FONT_ANNOTATION
        )

    var_exp = pca.explained_variance_ratio_
    plt.title(f"PCA (Top 500 variable proteins)\nPC1: {var_exp[0]:.1%}, PC2: {var_exp[1]:.1%}")
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir)/"pca.png")
    plt.close()


def plot_heatmap(mat: pd.DataFrame, design: pd.DataFrame, stats_df: pd.DataFrame, out_dir: Path, n_top: int = 50):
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
        if len(sig) > 0:
            top = sig.sort_values("qvalue").head(n_top)
            genes = top["Feature"].values if "Feature" in top.columns else top.index
            print(f"  [HEATMAP] Plotting top {len(genes)} significant proteins")
        else:
            print("  [HEATMAP] No significant proteins found. Plotting top variable proteins.")
            genes = mat.var(axis=1).sort_values(ascending=False).head(n_top).index
    else:
        genes = mat.var(axis=1).sort_values(ascending=False).head(n_top).index

    # Subset the data matrix
    sub = mat.loc[genes].dropna()
    if sub.empty:
        print("  [HEATMAP] No data for selected proteins, skipping heatmap")
        return

    # Create Z-score for visualization
    z_score = sub.apply(lambda x: (x - x.mean()) / x.std() if x.std() > 0 else x, axis=1)

    # Map Filenames (columns) to Sample Names
    name_map = dict(zip(design["Run"], design["Sample"]))
    labels = [name_map.get(col, col) for col in sub.columns]

    _apply_style()
    plt.figure(figsize=(12, 10))
    sns.heatmap(z_score, cmap="vlag", center=0, xticklabels=labels, yticklabels=True)
    plt.title(f"Top {len(genes)} Proteins (Z-score)")
    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir)/"heatmap.png")
    plt.close()


# ---------------------------------------------------------------------------
# Volcano plots
# ---------------------------------------------------------------------------

def plot_volcano(stats: pd.DataFrame, out_dir: Path, q_thr: float = 0.05, fc_thr: float = 1.0):
    s = stats.dropna(subset=["qvalue","log2FC"]).copy()
    if s.empty:
        print("  [VOLCANO] Skipping (no stats)"); return

    g1 = s["GroupA"].iloc[0] if "GroupA" in s.columns else "Reference"
    g2 = s["GroupB"].iloc[0] if "GroupB" in s.columns else "Test"

    # Handle symbolic p-values (0.0 and 1e-300)
    non_symbolic = s[s["qvalue"] > 1e-100]["qvalue"]
    if not non_symbolic.empty:
        min_nonzero_q = non_symbolic.min()
        symbolic_replacement = min_nonzero_q / 10
    else:
        symbolic_replacement = 1e-310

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

    _apply_style()
    plt.figure(figsize=(10, 8))

    # Plot Statistical proteins (circles)
    if not stat_df.empty:
        stat_sig = stat_df[stat_df["significant"] == True]
        stat_nonsig = stat_df[stat_df["significant"] == False]

        if not stat_nonsig.empty:
            plt.scatter(stat_nonsig["log2FC"], stat_nonsig["neglog10q"],
                       c=COLOR_NEUTRAL, s=SCATTER_SM, alpha=SCATTER_ALPHA_LO,
                       label="Not Significant (Statistical)")
        if not stat_sig.empty:
            plt.scatter(stat_sig["log2FC"], stat_sig["neglog10q"],
                       c=COLOR_ACCENT, s=SCATTER_SM, alpha=SCATTER_ALPHA_HI,
                       label="Significant (Statistical)")

    # Plot On/Off proteins (triangles)
    if not onoff_df.empty:
        plt.scatter(onoff_df["log2FC"], onoff_df["neglog10q"],
                   c=COLOR_HIGHLIGHT, s=SCATTER_LG, alpha=0.8,
                   marker="^", label="On/Off Proteins")

    # Threshold lines
    plt.axvline(fc_thr, ls=GRID_STYLE, color="black", alpha=0.5)
    plt.axvline(-fc_thr, ls=GRID_STYLE, color="black", alpha=0.5)
    plt.axhline(-np.log10(q_thr), ls=GRID_STYLE, color="black", alpha=0.5)

    plt.xlabel(f"log2 Fold Change ({g2} / {g1})")
    plt.ylabel("-log10(q-value)")
    plt.title(f"Volcano Plot: {g2} vs {g1}")
    plt.legend(loc="best")

    plt.tight_layout()
    plt.savefig(_figures_dir(out_dir)/"volcano.png")
    plt.close()


def plot_volcano_interactive(stats: pd.DataFrame, out_dir: Path, q_thr: float = 0.05, fc_thr: float = 1.0):
    try:
        import plotly.express as px
        import plotly.graph_objects as go

        s = stats.dropna(subset=["qvalue","log2FC"]).copy()
        if s.empty:
            print("  [PLOTLY] Skipping interactive volcano (no stats)"); return

        g1 = s["GroupA"].iloc[0] if "GroupA" in s.columns else "Reference"
        g2 = s["GroupB"].iloc[0] if "GroupB" in s.columns else "Test"

        # Handle symbolic p-values
        non_symbolic = s[s["qvalue"] > 1e-100]["qvalue"]
        if not non_symbolic.empty:
            min_nonzero_q = non_symbolic.min()
            symbolic_replacement = min_nonzero_q / 10
        else:
            symbolic_replacement = 1e-310

        s["qvalue_plot"] = s["qvalue"].replace(0.0, symbolic_replacement)
        s.loc[s["qvalue"] < 1e-100, "qvalue_plot"] = symbolic_replacement
        s["-log10(q)"] = -np.log10(s["qvalue_plot"].clip(lower=np.finfo(float).tiny))

        has_result_type = "ResultType" in s.columns
        if has_result_type:
            s["Category"] = s.apply(
                lambda row: row["ResultType"] if row["ResultType"] != "Statistical"
                else ("Significant" if row["significant"] else "Not Significant"),
                axis=1
            )
            color_map = {
                "Significant": COLOR_ACCENT,
                "Not Significant": COLOR_NEUTRAL,
            }
            onoff_types = [t for t in s["ResultType"].unique() if t != "Statistical"]
            for ot in onoff_types:
                color_map[ot] = COLOR_HIGHLIGHT

            fig = px.scatter(
                s,
                x="log2FC",
                y="-log10(q)",
                hover_name="Feature",
                color="Category",
                color_discrete_map=color_map,
                symbol="Category",
                hover_data={"log2FC": ":.3f", "-log10(q)": ":.2f", "qvalue": ":.2e", "Category": True}
            )
        else:
            s["Category"] = s["significant"].map({True: "Significant", False: "Not Significant"})
            fig = px.scatter(
                s,
                x="log2FC",
                y="-log10(q)",
                hover_name="Feature",
                color="Category",
                color_discrete_map={"Significant": COLOR_ACCENT, "Not Significant": COLOR_NEUTRAL}
            )

        fig.add_hline(y=-np.log10(q_thr), line_dash="dash", line_color="black", opacity=0.5)
        fig.add_vline(x=fc_thr, line_dash="dash", line_color="black", opacity=0.5)
        fig.add_vline(x=-fc_thr, line_dash="dash", line_color="black", opacity=0.5)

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


# ---------------------------------------------------------------------------
# Interactive exploratory plots (plotly)
# ---------------------------------------------------------------------------

def plot_pca_interactive(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path):
    """Interactive PCA plot with hover labels. Saves to qc/pca_interactive.html."""
    try:
        import plotly.express as px

        m_var = mat.var(axis=1).sort_values(ascending=False).head(500).index
        mat_sub = mat.loc[m_var].dropna(axis=0, how="any")
        if mat_sub.shape[0] < 3:
            print("  [PLOTLY] Not enough variable proteins for interactive PCA.")
            return

        X = mat_sub.T
        cond = design.set_index("Run").reindex(X.index)

        pca = PCA(n_components=2)
        coords = pca.fit_transform(X)
        var_exp = pca.explained_variance_ratio_

        pca_df = pd.DataFrame(coords, columns=["PC1", "PC2"], index=X.index)
        pca_df["Condition"] = cond["Condition"].values
        pca_df["Sample"] = cond["Sample"].values

        palette = _get_condition_palette(design)
        fig = px.scatter(
            pca_df, x="PC1", y="PC2", color="Condition",
            color_discrete_map=palette,
            hover_name="Sample",
            hover_data={"PC1": ":.2f", "PC2": ":.2f", "Condition": True},
            title=f"PCA — PC1: {var_exp[0]:.1%}, PC2: {var_exp[1]:.1%}",
        )
        fig.update_traces(marker=dict(size=10))
        fig.update_layout(hovermode="closest")
        fig.write_html(str(_qc_dir(out_dir) / "pca_interactive.html"))
        print("  [PLOTLY] Wrote pca_interactive.html")
    except Exception as e:
        print("  [PLOTLY] Skipping interactive PCA:", e)


def plot_heatmap_interactive(mat: pd.DataFrame, design: pd.DataFrame,
                             stats_df: pd.DataFrame, out_dir: Path, n_top: int = 50):
    """Interactive heatmap of top significant proteins. Saves to qc/heatmap_interactive.html."""
    try:
        import plotly.express as px

        if stats_df is None or stats_df.empty:
            return

        if "qvalue" in stats_df.columns and "significant" in stats_df.columns:
            sig = stats_df[stats_df["significant"]]
            if len(sig) > 0:
                top = sig.sort_values("qvalue").head(n_top)
                genes = top["Feature"].values if "Feature" in top.columns else top.index
            else:
                genes = mat.var(axis=1).sort_values(ascending=False).head(n_top).index
        else:
            genes = mat.var(axis=1).sort_values(ascending=False).head(n_top).index

        sub = mat.loc[genes].dropna()
        if sub.empty:
            return

        z = sub.apply(lambda x: (x - x.mean()) / x.std() if x.std() > 0 else x, axis=1)

        name_map = dict(zip(design["Run"], design["Sample"]))
        z.columns = [name_map.get(c, c) for c in z.columns]

        fig = px.imshow(
            z, color_continuous_scale="RdBu_r",
            aspect="auto",
            labels=dict(x="Sample", y="Protein", color="Z-score"),
            title=f"Top {len(genes)} Proteins (Z-score)",
        )
        fig.update_layout(hovermode="closest")
        fig.write_html(str(_qc_dir(out_dir) / "heatmap_interactive.html"))
        print("  [PLOTLY] Wrote heatmap_interactive.html")
    except Exception as e:
        print("  [PLOTLY] Skipping interactive heatmap:", e)


def plot_ma_interactive(stats: pd.DataFrame, out_dir: Path, g1: str, g2: str):
    """Interactive MA plot with hover. Saves to figures/ma_interactive.html."""
    try:
        import plotly.express as px

        if stats is None or stats.empty:
            return
        if "log2FC" not in stats.columns or "AveExpr" not in stats.columns:
            return

        s = stats.dropna(subset=["log2FC", "AveExpr"]).copy()
        if s.empty:
            return

        # Three-category coloring matching volcano plot
        has_result_type = "ResultType" in s.columns
        if has_result_type:
            s["Category"] = s.apply(
                lambda row: row["ResultType"] if row["ResultType"] != "Statistical"
                else ("Significant" if row["significant"] else "Not Significant"),
                axis=1
            )
            color_map = {
                "Significant": COLOR_ACCENT,
                "Not Significant": COLOR_NEUTRAL,
            }
            onoff_types = [t for t in s["ResultType"].unique() if t != "Statistical"]
            for ot in onoff_types:
                color_map[ot] = COLOR_HIGHLIGHT
        else:
            s["Category"] = s["significant"].map({True: "Significant", False: "Not Significant"})
            color_map = {"Significant": COLOR_ACCENT, "Not Significant": COLOR_NEUTRAL}

        fig = px.scatter(
            s, x="AveExpr", y="log2FC", color="Category",
            color_discrete_map=color_map,
            symbol="Category",
            hover_name="Feature",
            hover_data={"AveExpr": ":.2f", "log2FC": ":.3f",
                        "qvalue": ":.2e", "Category": True},
            title=f"MA Plot: {g2} vs {g1}",
            labels={"AveExpr": "Average Expression (Log2)", "log2FC": "Log2 Fold Change"},
        )
        fig.add_hline(y=0, line_dash="dash", line_color="black", opacity=0.5)
        fig.update_layout(hovermode="closest")
        fig.write_html(str(_figures_dir(out_dir) / "ma_interactive.html"))
        print("  [PLOTLY] Wrote ma_interactive.html")
    except Exception as e:
        print("  [PLOTLY] Skipping interactive MA plot:", e)


# ---------------------------------------------------------------------------
# Advanced QC plots
# ---------------------------------------------------------------------------

def plot_id_counts(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path,
                   filtered_long: Optional[pd.DataFrame] = None,
                   pr_counts: Optional[Tuple[pd.Series, pd.Series]] = None):
    """
    [QC 1] Bar plot of identified proteins, peptides, and precursors per sample.

    Modes:
    - main_report mode: Uses filtered_long (full precursor data)
    - pg_matrix mode with pr_matrix: Uses pr_counts (pre-computed from pr_matrix.tsv)
    - pg_matrix mode without pr_matrix: Proteins only
    """
    _apply_style()
    # Count non-NaN proteins per column (sample)
    protein_counts = mat.notna().sum()

    # Map technical run names to display names
    name_map = dict(zip(design["Run"], design["Sample"]))
    labels = [name_map.get(col, col) for col in protein_counts.index]

    has_filtered_long = filtered_long is not None and 'Precursor.Id' in filtered_long.columns
    has_pr_counts = pr_counts is not None

    palette = _get_condition_palette(design)
    cond_map = dict(zip(design["Run"], design["Condition"]))
    sample_order = _ordered_samples(design)

    def _add_bar_labels(ax):
        for bar in ax.patches:
            if bar.get_height() > 0:
                ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(),
                        f"{int(bar.get_height())}", ha="center", va="bottom",
                        fontsize=FONT_ANNOTATION)

    if has_filtered_long:
        # Detect run column name (DIA-NN uses different names across versions)
        if 'Run' in filtered_long.columns:
            run_col = 'Run'
        elif 'Run_Std' in filtered_long.columns:
            run_col = 'Run_Std'
        elif 'File.Name' in filtered_long.columns:
            run_col = 'File.Name'
        elif 'R.FileName' in filtered_long.columns:
            run_col = 'R.FileName'
        else:
            possible_cols = [c for c in filtered_long.columns if 'file' in c.lower() or 'run' in c.lower()]
            if possible_cols:
                run_col = possible_cols[0]
            else:
                run_col = filtered_long.columns[0]
                print(f"  [WARNING] Could not detect run column, using '{run_col}'")

        # Clean filenames to match matrix column names
        filtered_long_clean = filtered_long.copy()
        filtered_long_clean[run_col] = filtered_long_clean[run_col].apply(lambda x: extract_sample_basename(str(x)))

        # Three-panel figure: Proteins | Peptides | Precursors
        fig_width = max(18, len(protein_counts) * 1.2)
        fig, axes = plt.subplots(1, 3, figsize=(fig_width, 6))

        # Panel 1: Protein counts
        df_prot = pd.DataFrame({"Sample": labels, "Count": protein_counts.values,
                                 "Condition": [cond_map.get(r, "") for r in protein_counts.index]})
        sns.barplot(data=df_prot, x="Sample", y="Count", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    ax=axes[0], edgecolor="black", linewidth=1.2)
        axes[0].set_title("Protein Groups")
        axes[0].set_ylabel("Count")
        axes[0].set_xlabel("")
        axes[0].tick_params(axis='x', rotation=45)
        axes[0].grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        axes[0].get_legend().remove()
        _add_bar_labels(axes[0])

        # Panel 2: Peptide counts
        peptide_counts = filtered_long_clean.groupby(run_col)['Modified.Sequence'].nunique()
        peptide_counts = peptide_counts.reindex(protein_counts.index, fill_value=0)
        peptide_labels = [name_map.get(run, run) for run in peptide_counts.index]
        df_pep = pd.DataFrame({"Sample": peptide_labels, "Count": peptide_counts.values,
                                "Condition": [cond_map.get(r, "") for r in peptide_counts.index]})
        sns.barplot(data=df_pep, x="Sample", y="Count", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    ax=axes[1], edgecolor="black", linewidth=1.2)
        axes[1].set_title("Unique Peptides")
        axes[1].set_ylabel("Count")
        axes[1].set_xlabel("")
        axes[1].tick_params(axis='x', rotation=45)
        axes[1].grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        axes[1].get_legend().remove()
        _add_bar_labels(axes[1])

        # Panel 3: Precursor counts
        precursor_counts = filtered_long_clean.groupby(run_col)['Precursor.Id'].nunique()
        precursor_counts = precursor_counts.reindex(protein_counts.index, fill_value=0)
        precursor_labels = [name_map.get(run, run) for run in precursor_counts.index]
        df_prec = pd.DataFrame({"Sample": precursor_labels, "Count": precursor_counts.values,
                                 "Condition": [cond_map.get(r, "") for r in precursor_counts.index]})
        sns.barplot(data=df_prec, x="Sample", y="Count", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    ax=axes[2], edgecolor="black", linewidth=1.2)
        axes[2].set_title("Precursors")
        axes[2].set_ylabel("Count")
        axes[2].set_xlabel("")
        axes[2].tick_params(axis='x', rotation=45)
        axes[2].grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        axes[2].legend(title="Condition", fontsize=FONT_LEGEND)
        _add_bar_labels(axes[2])

        plt.tight_layout()
        plt.savefig(_qc_dir(out_dir) / "qc_identifications.png", bbox_inches="tight")
        plt.close()

    elif has_pr_counts:
        peptide_counts, precursor_counts = pr_counts

        peptide_counts = peptide_counts.reindex(protein_counts.index, fill_value=0)
        precursor_counts = precursor_counts.reindex(protein_counts.index, fill_value=0)

        fig_width = max(18, len(protein_counts) * 1.2)
        fig, axes = plt.subplots(1, 3, figsize=(fig_width, 6))

        # Panel 1: Protein counts
        df_prot = pd.DataFrame({"Sample": labels, "Count": protein_counts.values,
                                 "Condition": [cond_map.get(r, "") for r in protein_counts.index]})
        sns.barplot(data=df_prot, x="Sample", y="Count", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    ax=axes[0], edgecolor="black", linewidth=1.2)
        axes[0].set_title("Protein Groups")
        axes[0].set_ylabel("Count")
        axes[0].set_xlabel("")
        axes[0].tick_params(axis='x', rotation=45)
        axes[0].grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        axes[0].get_legend().remove()
        _add_bar_labels(axes[0])

        # Panel 2: Peptide counts
        df_pep = pd.DataFrame({"Sample": labels, "Count": peptide_counts.values,
                                "Condition": [cond_map.get(r, "") for r in peptide_counts.index]})
        sns.barplot(data=df_pep, x="Sample", y="Count", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    ax=axes[1], edgecolor="black", linewidth=1.2)
        axes[1].set_title("Unique Peptides")
        axes[1].set_ylabel("Count")
        axes[1].set_xlabel("")
        axes[1].tick_params(axis='x', rotation=45)
        axes[1].grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        axes[1].get_legend().remove()
        _add_bar_labels(axes[1])

        # Panel 3: Precursor counts
        df_prec = pd.DataFrame({"Sample": labels, "Count": precursor_counts.values,
                                 "Condition": [cond_map.get(r, "") for r in precursor_counts.index]})
        sns.barplot(data=df_prec, x="Sample", y="Count", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    ax=axes[2], edgecolor="black", linewidth=1.2)
        axes[2].set_title("Precursors")
        axes[2].set_ylabel("Count")
        axes[2].set_xlabel("")
        axes[2].tick_params(axis='x', rotation=45)
        axes[2].grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        axes[2].legend(title="Condition", fontsize=FONT_LEGEND)
        _add_bar_labels(axes[2])

        plt.tight_layout()
        plt.savefig(_qc_dir(out_dir) / "qc_identifications.png", bbox_inches="tight")
        plt.close()

    else:
        # Single-panel figure: Proteins only
        palette = _get_condition_palette(design)
        cond_map = dict(zip(design["Run"], design["Condition"]))
        sample_order = _ordered_samples(design)
        df_plot = pd.DataFrame({
            "Sample": labels,
            "Proteins": protein_counts.values,
            "Condition": [cond_map.get(r, "") for r in protein_counts.index],
        })

        fig_width = max(8, len(protein_counts) * 0.6)
        plt.figure(figsize=(fig_width, 6))

        ax = sns.barplot(data=df_plot, x="Sample", y="Proteins", hue="Condition",
                    palette=palette, order=sample_order, dodge=False,
                    edgecolor="black", linewidth=1.2)
        # Value labels on bars
        for bar in ax.patches:
            if bar.get_height() > 0:
                ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height(),
                        f"{int(bar.get_height())}",
                        ha="center", va="bottom", fontsize=FONT_ANNOTATION)
        plt.xticks(rotation=45, ha="right")
        plt.title("Identified Protein Groups per Sample")
        plt.ylabel("Number of Protein Groups")
        plt.xlabel("")
        plt.grid(axis="y", linestyle="--", alpha=GRID_ALPHA)
        plt.legend(title="Condition", fontsize=FONT_LEGEND)
        plt.tight_layout()
        plt.savefig(_qc_dir(out_dir) / "qc_identifications.png", bbox_inches="tight")
        plt.close()


def plot_normalization_check(mat_raw: pd.DataFrame, mat_norm: pd.DataFrame,
                             design: pd.DataFrame, out_dir: Path):
    """
    [QC 2] Side-by-side boxplots: Before vs After Normalization.
    Boxes colored by condition with consistent ordering.
    """
    _apply_style()
    palette = _get_condition_palette(design)
    name_map = dict(zip(design["Run"], design["Sample"]))
    cond_map = dict(zip(design["Run"], design["Condition"]))
    sample_order = _ordered_samples(design)

    # Build color list for boxplot (one color per sample, in order)
    box_colors = []
    for s in sample_order:
        run = next((r for r, n in name_map.items() if n == s), None)
        cond = cond_map.get(run, "")
        box_colors.append(palette.get(cond, COLOR_NEUTRAL))

    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    for ax, mat_data, title in [(axes[0], mat_raw, "Before Normalization"),
                                 (axes[1], mat_norm, "After Normalization")]:
        renamed = mat_data.rename(columns=name_map)
        # Reorder columns to match sample_order
        renamed = renamed[[s for s in sample_order if s in renamed.columns]]
        bp = ax.boxplot([renamed[col].dropna().values for col in renamed.columns],
                        showfliers=False, patch_artist=True, widths=0.6)
        for patch, color in zip(bp["boxes"], box_colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)
        for median in bp["medians"]:
            median.set_color("black")
            median.set_linewidth(1.5)
        ax.set_xticklabels(renamed.columns, rotation=45, ha="right")
        ax.set_title(title)
        ax.set_xlabel("")
        ax.set_ylabel("Log2 Intensity")
        ax.grid(axis="y", linestyle="--", alpha=GRID_ALPHA)

    # Add a condition legend to the right panel
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=palette[c], edgecolor="black", alpha=0.7, label=c)
                       for c in sorted(palette)]
    axes[1].legend(handles=legend_elements, title="Condition", fontsize=FONT_LEGEND)

    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_normalization_check.png", bbox_inches="tight")
    plt.close()


def plot_intensity_distributions(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path):
    """
    [QC 2b] Per-sample violin plots of log2 intensities, colored by condition.
    Catches bimodal distributions and outlier samples.
    """
    _apply_style()
    palette = _get_condition_palette(design)
    name_map = dict(zip(design["Run"], design["Sample"]))
    cond_map = dict(zip(design["Run"], design["Condition"]))
    sample_order = _ordered_samples(design)

    # Build long-format dataframe for seaborn
    long = mat.melt(var_name="Run", value_name="Log2 Intensity")
    long = long.dropna(subset=["Log2 Intensity"])
    long["Sample"] = long["Run"].map(name_map)
    long["Condition"] = long["Run"].map(cond_map)

    fig_width = max(10, len(name_map) * 1.2)
    plt.figure(figsize=(fig_width, 6))
    sns.violinplot(data=long, x="Sample", y="Log2 Intensity", hue="Condition",
                   palette=palette, order=sample_order, dodge=False,
                   inner="box", linewidth=1, saturation=0.8, cut=0)
    plt.title("Intensity Distributions per Sample")
    plt.xlabel("")
    plt.ylabel("Log2 Intensity")
    plt.xticks(rotation=45, ha="right")
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.legend(title="Condition", fontsize=FONT_LEGEND)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_intensity_distributions.png", bbox_inches="tight")
    plt.close()


def plot_cv_density(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path):
    """
    [QC 3] Coefficient of Variation (CV) distribution per condition.
    """
    _apply_style()
    palette = _get_condition_palette(design)
    cond = design.set_index("Run")["Condition"]

    plt.figure(figsize=(10, 6))

    for group in sorted(cond.unique()):
        runs = cond[cond == group].index
        sub = mat[runs]

        if len(runs) < 2:
            print(f"  [WARNING] Skipping CV for '{group}': Only {len(runs)} replicate(s)")
            continue

        sub_valid = sub.dropna(thresh=2, axis=0)
        if sub_valid.empty:
            print(f"  [WARNING] No proteins with >=2 values in '{group}'")
            continue

        # Convert log2 -> linear for CV calculation
        lin = 2 ** sub_valid
        means = lin.mean(axis=1)
        stds = lin.std(axis=1)

        valid_mask = means > 0.01
        cvs = (stds[valid_mask] / means[valid_mask]) * 100
        cvs_clean = cvs[cvs < 150]

        if len(cvs_clean) == 0:
            print(f"  [WARNING] No valid CVs for '{group}' after filtering")
            continue

        median_cv = cvs_clean.median()
        pct_below_20 = (cvs_clean < 20).sum() / len(cvs_clean) * 100

        sns.kdeplot(cvs_clean, label=f"{group} (Median: {median_cv:.1f}%, <20%: {pct_below_20:.0f}%)",
                   color=palette[group], fill=True, alpha=0.15, linewidth=2)

    plt.axvline(20, color=COLOR_REFERENCE, linestyle=GRID_STYLE, linewidth=1.5, alpha=0.7, label="20% Threshold")
    plt.title("Coefficient of Variation (CV) Distribution")
    plt.xlabel("CV (%)")
    plt.xlim(0, 100)
    plt.ylabel("Density")
    plt.legend()
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_cv_distribution.png", bbox_inches="tight")
    plt.close()


def plot_missingness_heatmap(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path):
    """
    [QC 4] Binary heatmap showing data completeness.
    """
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    _apply_style()

    # Sort proteins by mean intensity (descending) — aligns with dynamic range plot
    protein_order = mat.mean(axis=1, skipna=True).sort_values(ascending=False).index
    mat_sorted = mat.reindex(protein_order)
    missing = mat_sorted.isna().astype(int)  # 0 = present, 1 = missing

    # Use consistent sample ordering
    ordered_design = design.sort_values(["Condition", "Sample"])
    sorted_cols = list(ordered_design["Run"])
    sorted_cols = [c for c in sorted_cols if c in missing.columns]
    missing_sorted = missing[sorted_cols]

    name_map = dict(zip(design["Run"], design["Sample"]))
    labels = [name_map.get(col, col) for col in missing_sorted.columns]

    fig_height = max(8, len(labels) * 0.2)
    plt.figure(figsize=(12, fig_height))

    # Binary colormap: white = present, vivid color = missing
    cmap_binary = ListedColormap(["white", COLOR_ACCENT])
    ax = plt.gca()
    ax.imshow(missing_sorted.T.values, aspect="auto", cmap=cmap_binary,
              interpolation="none", vmin=0, vmax=1)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.set_xticks([])

    # Discrete legend instead of continuous colorbar
    legend_elements = [Patch(facecolor="white", edgecolor="black", label="Present"),
                       Patch(facecolor=COLOR_ACCENT, edgecolor="black", label="Missing")]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=FONT_LEGEND)

    plt.title(f"Missing Value Map (n={mat.shape[0]} proteins)")
    plt.xlabel("Proteins (by abundance rank)")
    plt.ylabel("Samples")
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_missingness.png", bbox_inches="tight")
    plt.close()


def plot_missing_per_sample(mat: pd.DataFrame, design: pd.DataFrame, out_dir: Path):
    """
    [QC 4b] Bar chart of percent missing values per sample, colored by condition.
    Reference lines at 20% and 50%. Dynamic y-axis + value labels.
    """
    _apply_style()
    palette = _get_condition_palette(design)
    name_map = dict(zip(design["Run"], design["Sample"]))
    cond_map = dict(zip(design["Run"], design["Condition"]))
    sample_order = _ordered_samples(design)

    pct_missing = (mat.isna().sum() / mat.shape[0]) * 100

    df = pd.DataFrame({
        "Sample": [name_map.get(r, r) for r in pct_missing.index],
        "Missing (%)": pct_missing.values,
        "Condition": [cond_map.get(r, "") for r in pct_missing.index],
    })

    fig_width = max(8, len(df) * 0.6)
    plt.figure(figsize=(fig_width, 6))
    ax = sns.barplot(data=df, x="Sample", y="Missing (%)", hue="Condition",
                palette=palette, order=sample_order, dodge=False,
                edgecolor="black", linewidth=1.2)

    # Value labels on bars
    for bar in ax.patches:
        h = bar.get_height()
        if h >= 0:
            ax.text(bar.get_x() + bar.get_width() / 2, h,
                    f"{h:.1f}%", ha="center", va="bottom", fontsize=FONT_ANNOTATION)

    # Dynamic y-axis: cap at reasonable level above the data
    max_val = df["Missing (%)"].max()
    if max_val < 10:
        y_max = max(max_val * 2.5, 5)  # readable when values are very low
    elif max_val < 30:
        y_max = max_val * 1.5
    else:
        y_max = min(max_val * 1.3, 100)
    plt.ylim(0, y_max)

    # Reference lines in neutral grey (not condition colors)
    if y_max >= 20:
        plt.axhline(20, color=COLOR_REFERENCE, linestyle=GRID_STYLE, linewidth=1.5,
                    alpha=0.7, label="20% threshold")
    if y_max >= 50:
        plt.axhline(50, color=COLOR_REFERENCE, linestyle=":", linewidth=1.5,
                    alpha=0.7, label="50% threshold")

    plt.title("Missing Values per Sample")
    plt.xlabel("")
    plt.ylabel("Missing (%)")
    plt.xticks(rotation=45, ha="right")
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.legend(title="Condition", fontsize=FONT_LEGEND)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_missing_per_sample.png", bbox_inches="tight")
    plt.close()


def plot_dynamic_range(mat: pd.DataFrame, out_dir: Path):
    """
    [QC 5] Rank-Abundance curve showing detection dynamic range.
    """
    _apply_style()
    means = mat.mean(axis=1, skipna=True).sort_values(ascending=False)

    plt.figure(figsize=(10, 6))

    plt.plot(range(len(means)), means.values, color=COLOR_PRIMARY, lw=2.5)

    # Percentile annotations with small markers
    percentiles = [0, 25, 50, 75, 100]
    for pct in percentiles:
        idx = int(len(means) * pct / 100)
        if idx >= len(means):
            idx = len(means) - 1
        val = means.values[idx]
        plt.plot(idx, val, "o", color=COLOR_PRIMARY, markersize=5, zorder=5)
        plt.annotate(f"P{pct}", (idx, val), textcoords="offset points",
                     xytext=(0, 8), ha="center", fontsize=FONT_ANNOTATION)

    span = means.max() - means.min()

    # Round the linear fold-change for cleaner display
    linear_fc = 2 ** span
    if linear_fc >= 1e6:
        linear_str = f"~{linear_fc:.1e}x"
    elif linear_fc >= 1000:
        linear_str = f"~{linear_fc/1000:.0f},000x"
    else:
        linear_str = f"~{linear_fc:.0f}x"

    plt.title(f"Dynamic Range (Rank Abundance)\nSpan: {span:.1f} Log2 units ({linear_str} linear)")

    # Y-axis starts near data minimum, not at 0
    y_min = np.floor(means.min()) - 1
    y_max = np.ceil(means.max()) + 1
    plt.ylim(y_min, y_max)

    plt.xlabel("Protein Rank (High -> Low Abundance)")
    plt.ylabel("Average Log2 Intensity")
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "qc_dynamic_range.png", bbox_inches="tight")
    plt.close()


# ---------------------------------------------------------------------------
# Statistical diagnostic plots
# ---------------------------------------------------------------------------

def plot_ma(stats: pd.DataFrame, out_dir: Path, g1: str, g2: str):
    """
    [Statistical 1] MA Plot (Mean-Average) - Detects intensity-dependent bias.
    """
    if stats is None or stats.empty:
        return

    if "log2FC" not in stats.columns or "AveExpr" not in stats.columns:
        print("[WARNING] MA plot skipped: Missing required columns (log2FC or AveExpr)")
        return

    _apply_style()
    s = stats.dropna(subset=["log2FC", "AveExpr"]).copy()
    if s.empty:
        return

    plt.figure(figsize=(10, 7))

    # Separate Statistical vs On/Off proteins
    has_result_type = "ResultType" in s.columns
    if has_result_type:
        stat_df = s[s["ResultType"] == "Statistical"].copy()
        onoff_df = s[s["ResultType"] != "Statistical"].copy()
    else:
        stat_df = s.copy()
        onoff_df = pd.DataFrame()

    # Plot Statistical proteins (circles)
    if not stat_df.empty:
        stat_sig = stat_df[stat_df["significant"] == True]
        stat_nonsig = stat_df[stat_df["significant"] == False]
        if not stat_nonsig.empty:
            plt.scatter(stat_nonsig["AveExpr"], stat_nonsig["log2FC"],
                       c=COLOR_NEUTRAL, s=SCATTER_SM, alpha=SCATTER_ALPHA_LO,
                       linewidth=0, label="Not Significant")
        if not stat_sig.empty:
            plt.scatter(stat_sig["AveExpr"], stat_sig["log2FC"],
                       c=COLOR_ACCENT, s=SCATTER_SM, alpha=SCATTER_ALPHA_HI,
                       linewidth=0, label="Significant")

    # Plot On/Off proteins (triangles)
    if not onoff_df.empty:
        plt.scatter(onoff_df["AveExpr"], onoff_df["log2FC"],
                   c=COLOR_HIGHLIGHT, s=SCATTER_LG, alpha=0.8,
                   marker="^", linewidth=0, label="On/Off Proteins")

    try:
        from statsmodels.nonparametric.smoothers_lowess import lowess
        # LOWESS on statistical proteins only
        lowess_src = stat_df if not stat_df.empty else s
        sub = lowess_src.sample(min(2000, len(lowess_src)), random_state=42)
        smoothed = lowess(sub["log2FC"], sub["AveExpr"], frac=0.2)
        plt.plot(smoothed[:,0], smoothed[:,1], color=COLOR_LOWESS, lw=3,
                label="LOWESS Trend (Bias Check)", zorder=10)
    except Exception as e:
        print(f"[INFO] LOWESS smoothing skipped: {e}")

    plt.axhline(0, color="black", linestyle="--", lw=1.5, alpha=0.7)
    plt.title(f"MA Plot: {g2} vs {g1}")
    plt.xlabel("Average Expression (Log2)")
    plt.ylabel("Log2 Fold Change")
    plt.legend()
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.tight_layout()
    plt.savefig(_figures_dir(out_dir) / "ma_plot.png", bbox_inches="tight")
    plt.close()


def plot_fc_distribution(stats: pd.DataFrame, out_dir: Path):
    """
    [Statistical 1b] KDE of log2 fold-changes split by significance.
    Checks fold-change symmetry around zero.
    """
    if stats is None or stats.empty or "log2FC" not in stats.columns:
        return

    _apply_style()
    s = stats.dropna(subset=["log2FC"]).copy()

    # Exclude on/off proteins (symbolic FC) for a cleaner distribution
    if "ResultType" in s.columns:
        s = s[s["ResultType"] == "Statistical"]

    if s.empty:
        return

    plt.figure(figsize=(10, 6))

    if "significant" in s.columns:
        ns = s[~s["significant"]]
        sig = s[s["significant"]]
        if not ns.empty:
            sns.kdeplot(ns["log2FC"], color=COLOR_NEUTRAL, fill=True, alpha=0.2,
                        linewidth=2, label="Not Significant")
        if not sig.empty:
            sns.kdeplot(sig["log2FC"], color=COLOR_ACCENT, fill=True, alpha=0.25,
                        linewidth=2, label="Significant")
    else:
        sns.kdeplot(s["log2FC"], color=COLOR_PRIMARY, fill=True, alpha=0.25, linewidth=2)

    plt.axvline(0, color="black", linestyle="--", lw=1.5, alpha=0.7)
    plt.title("Fold-Change Distribution")
    plt.xlabel("Log2 Fold Change")
    plt.ylabel("Density")
    plt.legend(fontsize=FONT_LEGEND)
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.tight_layout()
    plt.savefig(_figures_dir(out_dir) / "fc_distribution.png", bbox_inches="tight")
    plt.close()


def plot_pvalue_hist(stats: pd.DataFrame, out_dir: Path):
    """
    [Statistical 2] P-value distribution histogram.
    """
    if stats is None or stats.empty or "pvalue" not in stats.columns:
        return

    _apply_style()
    plt.figure(figsize=(10, 6))

    # Filter symbolic p-values (On/Off proteins with p=1e-300)
    real_p = stats.loc[stats["pvalue"] > 1e-10, "pvalue"].dropna()

    if len(real_p) == 0:
        print("[INFO] P-value histogram skipped: No valid p-values")
        plt.close()
        return

    plt.hist(real_p, bins=50, color=COLOR_NEUTRAL, edgecolor="black", alpha=0.8, linewidth=1.2)

    expected_height = len(real_p) / 50
    plt.axhline(expected_height, color=COLOR_REFERENCE, linestyle=GRID_STYLE, linewidth=2,
               label="Expected (Uniform Null)", alpha=0.7)

    plt.title("P-value Distribution (Excluding On/Off Proteins)",
)
    plt.xlabel("P-value")
    plt.ylabel("Frequency")
    plt.legend()
    plt.grid(axis="y", linestyle=GRID_STYLE, alpha=GRID_ALPHA)
    plt.tight_layout()
    plt.savefig(_qc_dir(out_dir) / "pvalue_histogram.png", bbox_inches="tight")
    plt.close()


# ---------------------------------------------------------------------------
# Export & summary
# ---------------------------------------------------------------------------

def export_results(out_dir: Path, mat: pd.DataFrame, stats_df: pd.DataFrame,
                   quant_source: str = "pg_matrix",
                   filtered_long: Optional[pd.DataFrame] = None,
                   duplicate_info: Optional[Dict[str, Any]] = None):
    """Export analysis results to CSV files.

    Args:
        out_dir: Results output directory
        mat: Processed quantification matrix
        stats_df: Differential expression results
        quant_source: "pg_matrix" or "main_report" (controls which extras to export)
        filtered_long: Filtered long-format data (main_report mode only)
        duplicate_info: Duplicate protein-run pair info (main_report mode only)
    """
    tables = _tables_dir(out_dir)
    mat.to_csv(tables/"matrix_processed.csv")
    if isinstance(stats_df, pd.DataFrame):
        # Add Direction column for easy filtering
        if "log2FC" in stats_df.columns and "significant" in stats_df.columns:
            def _direction(row):
                is_onoff = "ResultType" in row.index and str(row.get("ResultType", "")).startswith("Only_in_")
                if not row.get("significant", False):
                    return "Not Significant"
                suffix = " (On/Off)" if is_onoff else ""
                return ("Up" if row["log2FC"] > 0 else "Down") + suffix
            stats_df = stats_df.copy()
            stats_df["Direction"] = stats_df.apply(_direction, axis=1)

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

        # Enrichment-ready exports
        if "significant" in stats_df.columns and "log2FC" in stats_df.columns and "Feature" in stats_df.columns:
            sig = stats_df[stats_df["significant"]]
            up = sig.loc[sig["log2FC"] > 0, "Feature"]
            down = sig.loc[sig["log2FC"] < 0, "Feature"]
            if not up.empty:
                up.to_csv(tables / "enrichment_up.txt", index=False, header=False)
            if not down.empty:
                down.to_csv(tables / "enrichment_down.txt", index=False, header=False)
            # GSEA-compatible ranked list (all proteins, sorted by FC)
            ranked = stats_df.dropna(subset=["log2FC"])[["Feature", "log2FC"]].copy()
            ranked = ranked.sort_values("log2FC", ascending=False)
            ranked.to_csv(tables / "enrichment_ranked.rnk", sep="\t", index=False, header=False)
            n_up, n_down = len(up), len(down)
            print(f"  [EXPORT] Enrichment files: {n_up} up, {n_down} down, {len(ranked)} ranked")

        # Create README explaining the columns and files
        if "ResultType" in stats_df.columns:
            readme_path = tables / "README_stats.txt"
            with open(readme_path, "w") as f:
                f.write("=" * 70 + "\n")
                f.write("STATISTICAL RESULTS FILES - COLUMN REFERENCE\n")
                f.write("=" * 70 + "\n\n")
                f.write("This directory contains differential analysis results.\n\n")
                f.write("KEY COLUMNS:\n")
                f.write("-" * 70 + "\n")
                f.write("ResultType  - How the protein was analyzed:\n")
                f.write("  'Statistical'          Standard limma/t-test\n")
                f.write("  'Only_in_<GroupName>'  On/Off (presence/absence)\n\n")
                f.write("Direction   - Easy-filter column:\n")
                f.write("  'Up', 'Down'                    Quantitative change\n")
                f.write("  'Up (On/Off)', 'Down (On/Off)'  Presence/absence change\n")
                f.write("  'Not Significant'               Below thresholds\n\n")
                f.write("AveExpr     - Average log2 intensity across samples.\n")
                f.write("              For On/Off proteins: mean of the 'On' group only.\n\n")
                f.write("FILES IN THIS DIRECTORY:\n")
                f.write("-" * 70 + "\n")
                f.write("- stats.csv                  All proteins with full statistics\n")
                f.write("- significant_proteins.csv   Subset where significant=True\n")
                f.write("- matrix_processed.csv       Quantitative matrix (log2, normalized)\n")
                f.write("- enrichment_up.txt          Upregulated protein IDs (one per line)\n")
                f.write("- enrichment_down.txt        Downregulated protein IDs (one per line)\n")
                f.write("- enrichment_ranked.rnk      All proteins ranked by log2FC (GSEA format)\n")
                f.write("- summary.csv                Single-row analysis summary\n\n")
                f.write("ENRICHMENT FILE USAGE:\n")
                f.write("-" * 70 + "\n")
                f.write("- enrichment_up/down.txt: Paste into DAVID, g:Profiler, EnrichR, STRING\n")
                f.write("- enrichment_ranked.rnk:  Load into GSEA as pre-ranked gene list\n\n")
                f.write("=" * 70 + "\n")
            print(f"  [EXPORT] Wrote README_stats.txt")

    # Only export filtered_long in main_report mode
    if filtered_long is not None and quant_source == "main_report":
        filtered_long.to_csv(tables/"filtered_long.csv", index=False)

    # Only export duplicates in main_report mode
    if duplicate_info is not None and quant_source == "main_report":
        duplicate_df = duplicate_info['duplicate_df']
        duplicate_file = tables / "duplicate_protein_run_pairs.csv"
        duplicate_df.to_csv(duplicate_file, index=False)
        n_pairs = duplicate_info['n_unique_pairs']
        print(f"  [EXPORT] {n_pairs} duplicate protein-run pairs exported to: duplicate_protein_run_pairs.csv")


def export_summary_csv(out_dir: Path, mat: pd.DataFrame, stats_df: pd.DataFrame,
                       quant_source: str, dea_method: str, normalization: str,
                       log2fc_thr: float, q_thr: float, groups: Tuple[str, str],
                       version: str = "5.1.0"):
    """Export a single-row summary CSV for slides and lab notebooks."""
    import datetime

    tables = _tables_dir(out_dir)
    n_proteins = int(mat.shape[0])
    n_samples = int(mat.shape[1])
    missing_pct = float((mat.isna().sum().sum() / mat.size) * 100) if mat.size > 0 else 0.0

    n_sig = n_up = n_down = n_onoff = 0
    if isinstance(stats_df, pd.DataFrame) and "significant" in stats_df.columns:
        sig = stats_df[stats_df["significant"]]
        n_sig = len(sig)
        if "log2FC" in sig.columns:
            n_up = int((sig["log2FC"] > 0).sum())
            n_down = int((sig["log2FC"] < 0).sum())
        if "ResultType" in sig.columns:
            n_onoff = int(sig["ResultType"].str.startswith("Only_in_").sum())

    summary = pd.DataFrame([{
        "date": datetime.date.today().isoformat(),
        "pipeline_version": version,
        "quant_source": quant_source,
        "dea_method": dea_method,
        "normalization": normalization,
        "group_reference": groups[0],
        "group_test": groups[1],
        "n_proteins": n_proteins,
        "n_samples": n_samples,
        "missing_pct": round(missing_pct, 1),
        "n_significant": n_sig,
        "n_up": n_up,
        "n_down": n_down,
        "n_onoff": n_onoff,
        "log2fc_threshold": log2fc_thr,
        "q_threshold": q_thr,
    }])
    summary.to_csv(tables / "summary.csv", index=False)
    print(f"  [EXPORT] Wrote summary.csv")
    return summary


def summarize_results(stats_df: pd.DataFrame, out_dir: Path, progress_tracker=None):
    """Print a clean summary of the analysis results with pipeline metrics."""
    print()
    print("=" * 70)
    print("PIPELINE COMPLETE")
    print("=" * 70)

    if progress_tracker is not None:
        total_time = progress_tracker.total_elapsed()
        print(f"Total time: {total_time:.1f}s ({total_time/60:.1f} min)")

    if isinstance(stats_df, pd.DataFrame) and len(stats_df) > 0:
        n_sig = int(stats_df['significant'].sum()) if 'significant' in stats_df.columns else 0
        n_fc = int(stats_df['passes_fc_threshold'].sum()) if 'passes_fc_threshold' in stats_df.columns else 0

        if 'ResultType' in stats_df.columns:
            n_stat = int((stats_df['ResultType'] == 'Statistical').sum())
            n_onoff = int((stats_df['ResultType'].str.startswith('Only_in_')).sum())
            print(f"Proteins quantified: {len(stats_df)}")
            print(f"  |- Statistical tests: {n_stat}")
            print(f"  \\- On/Off detected: {n_onoff}")

            if 'passes_fc_threshold' in stats_df.columns and n_fc > 0:
                print(f"Passing FC threshold: {n_fc} (single-replicate mode)")
            elif n_sig > 0:
                n_stat_sig = int(((stats_df['significant']) & (stats_df['ResultType'] == 'Statistical')).sum())
                n_onoff_sig = int(((stats_df['significant']) & (stats_df['ResultType'].str.startswith('Only_in_'))).sum())
                print(f"Significant (q < threshold): {n_sig}")
                if n_stat_sig > 0:
                    print(f"  |- Statistical: {n_stat_sig}")
                if n_onoff_sig > 0:
                    print(f"  \\- On/Off: {n_onoff_sig}")
        else:
            print(f"Proteins tested: {len(stats_df)}")
            if 'passes_fc_threshold' in stats_df.columns and n_fc > 0:
                print(f"Passing FC threshold: {n_fc} (single-replicate mode)")
            elif n_sig > 0:
                print(f"Significant: {n_sig}")

        if n_sig > 0 and {'qvalue','log2FC','Feature','ResultType'}.issubset(stats_df.columns):
            sig_df = stats_df[stats_df['significant']]

            stat_sig = sig_df[sig_df['ResultType'] == 'Statistical']
            onoff_sig = sig_df[sig_df['ResultType'].str.startswith('Only_in_')]

            if len(stat_sig) > 0:
                top_stat = stat_sig.nsmallest(min(3, len(stat_sig)), 'qvalue')
                print(f"\nTop {len(top_stat)} statistical hits (real p-values):")
                for _, row in top_stat.iterrows():
                    direction = "up" if row['log2FC'] > 0 else "down"
                    print(f"  {direction} {row['Feature']}: log2FC={row['log2FC']:.2f}, q={row['qvalue']:.2e}")

            if len(onoff_sig) > 0:
                print(f"\nOn/Off proteins detected: {len(onoff_sig)} (complete presence/absence)")
                top_onoff = onoff_sig.reindex(onoff_sig['log2FC'].abs().sort_values(ascending=False).index).head(3)
                for _, row in top_onoff.iterrows():
                    direction = "up" if row['log2FC'] > 0 else "down"
                    print(f"  {direction} {row['Feature']}: log2FC={row['log2FC']:.2f} (proxy, q=symbolic)")
    else:
        print("No differential expression results")

    base = Path(out_dir)
    print(f"\nResults: {display_path(base)}")

    for sub in ["tables", "qc", "figures", "logs"]:
        p = base / sub
        if p.exists():
            n_files = len(list(p.glob("*")))
            if n_files > 0:
                print(f"  {sub}/: {n_files} files")

    print("=" * 70)


def check_data_quality(mat: pd.DataFrame, fdr_cutoff: float = 0.01) -> Dict[str, Any]:
    """
    Perform data quality checks and display informative warnings if issues detected.

    Args:
        mat: The matrix to check
        fdr_cutoff: FDR cutoff used for filtering (for display in warning messages)

    Returns:
        Dict with quality metrics
    """
    checks: Dict[str, Any] = {
        "has_data": len(mat) > 0,
        "proteins": int(mat.shape[0]) if mat is not None else 0,
        "samples": int(mat.shape[1]) if mat is not None else 0,
        "missing_data_pct": float((mat.isna().sum().sum() / mat.size) * 100) if (mat is not None and mat.size > 0) else 100.0,
    }

    issues = []

    if checks["samples"] < 2:
        issues.append(f"Very few samples detected: {checks['samples']} sample(s)")
        issues.append("  -> Differential analysis requires at least 2 samples per condition")

    if checks["missing_data_pct"] > 50:
        issues.append(f"High missing data: {checks['missing_data_pct']:.1f}% missing values")
        issues.append("  -> Consider adjusting FDR cutoff or checking input data quality")

    if checks["proteins"] > 0 and checks["proteins"] < 100:
        issues.append(f"Low protein count: {checks['proteins']} proteins detected")
        issues.append("  -> Typical experiments yield 500-5000+ proteins")
        issues.append(f"  -> Check: FDR cutoff (currently {fdr_cutoff}), FASTA file, or MS data quality")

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
        print(f"[QC] Data quality OK: {checks['proteins']} proteins, {checks['samples']} samples, {checks['missing_data_pct']:.1f}% missing")

    return checks
