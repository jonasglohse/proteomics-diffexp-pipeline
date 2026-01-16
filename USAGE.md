# Daily Analysis Guide

*Follow these steps for each new dataset*

---

## Pre-Analysis Setup

### Step 1: Create Project Folder Structure

For each new experiment, create this layout:

```
PROJECT_NAME/
├── raw/            # Your .raw or .mzML files go here
├── fasta/          # Protein database (for library-free mode)
├── library/        # Spectral library (for library-based mode)
├── design/         # design.csv file goes here
├── notebook/       # Jupyter notebook file goes here
├── diann_output/   # DIA-NN outputs (auto-created: report, matrices)
│   └── logs/       # DIA-NN execution logs
└── results/        # Analysis outputs (auto-created: figures, qc, tables, manifest)
    ├── figures/    # Volcano plots, MA plot
    ├── qc/         # Standard plots: PCA, correlation, heatmap
    │               # Advanced QC (v4.1.0+): identifications, normalization, CV, missingness, dynamic range, p-value histogram
    └── tables/     # CSV files (matrix, stats, significant proteins)
```

Example using **PowerShell**:

```powershell
$root = "C:\Proteomics\PROJECT_NAME"
mkdir $root, "$root\raw", "$root\fasta", "$root\library", "$root\design", "$root\notebook", "$root\diann_output", "$root\results" -Force
```

Note: Subdirectories under results/ are created automatically by the pipeline.

---

### Step 2: Prepare Your Files

**Raw Data Files:**
- Copy your mass spectrometry files to `raw/` folder
- Supported: .raw, .mzML, .mzML.gz, .wiff, .d files

**Design File:**

Create `design/design.csv` with this format:

```csv
Filename,Sample,Condition
2024_Control_A,Ctrl_1,Control
2024_Control_B,Ctrl_2,Control
2024_Treatment_A,Treat_1,Treatment
2024_Treatment_B,Treat_2,Treatment
```

**Important Notes:**
- **Three columns required**: `Filename`, `Sample`, `Condition`
- **`Filename`**: Technical raw file name (without extension) - must match your data files exactly
  - Example: For file `2024_Control_A.raw`, use `2024_Control_A`
- **`Sample`**: Human-readable display name used in plots and reports
  - Example: `Ctrl_1`, `Treat_1`, `Patient_01`
- **`Condition`**: Experimental group assignment (e.g., `Control`, `Treatment`)
- Supports 2-group comparisons (including single-replicate experiments)
- No duplicate `Filename` or `Sample` values allowed
- All conditions must be non-empty

**Reference Database (choose one):**
- **Library-free mode (default):** Place FASTA file in `fasta/` folder
  - Default: Single-pass workflow (fast, in-memory library generation)
  - Optional: Set `LIBRARY_MODE="two_pass"` to save library for reuse
- **Library-based mode:** Place spectral library (.tsv or .speclib) in `library/` folder

---

### Step 3: Launch Notebook

1. Open **Anaconda Prompt**
2. Run: `conda activate diann-py`
3. Run: `jupyter lab`
4. Navigate to your project folder and open this notebook

---

### Step 4: Configure Analysis Settings

Configure settings following the script's cell structure:

#### From [2] DIA-NN Search Configuration:

**Pipeline Starting Point (MOST IMPORTANT DECISION):**
| Setting | Options | When to Use |
|---------|---------|-------------|
| `STARTING_POINT` | `"raw_files"` (default) | Run DIA-NN search + analysis from scratch |
|  | `"diann_output"` | Reuse existing DIA-NN output, regenerate analysis only |

**File Paths (update these):**
| Setting | What to Change | Example Value |
|---------|----------------|---------------|
| `DIANN_PATH` | Path to DIA-NN executable | `r"C:\Program Files\DIA-NN\2.2.0\diann.exe"` |
| `RAW_DIR` | Your raw files folder | `Path(r"C:\Data\PROJECT_NAME\raw")` |
| `OUT_DIR` | DIA-NN output folder | `Path(r"C:\Data\PROJECT_NAME\diann_output")` |
| `RESULTS_DIR` | Analysis results folder | `Path(r"C:\Data\PROJECT_NAME\results")` |
| `DESIGN_PATH` | Your design file | `Path(r"C:\Data\PROJECT_NAME\design\design.csv")` |

**Search Mode Selection (choose ONE):**

For **library-free** analysis (single-pass, default):
```python
FASTA_FILE = Path(r"C:\Data\PROJECT_NAME\fasta\human.fasta")
LIBRARY_FILE = None
LIBRARY_MODE = "single_pass"  # Fast: generates library in-memory
SAVE_LIBRARY = True  # Optionally save library to disk
```

For **library-free** analysis (two-pass, for library reuse):
```python
FASTA_FILE = Path(r"C:\Data\PROJECT_NAME\fasta\human.fasta")
LIBRARY_FILE = None
LIBRARY_MODE = "two_pass"  # Builds permanent library first
```

For **library-based** analysis:
```python
LIBRARY_FILE = Path(r"C:\Data\PROJECT_NAME\library\spectral_lib.tsv")
FASTA_FILE = None
```

#### From [3] Downstream Analysis Configuration:

**Quantification Data Source:**
| Setting | Options | Description |
|---------|---------|-------------|
| `QUANT_SOURCE` | `"pg_matrix"` (default) | Use DIA-NN's pg_matrix.tsv (fast, 1%+5% FDR) |
|  | `"main_report"` | Use main report.parquet (custom FDR control) |

---

### Step 5: Run Analysis

Execute the notebook:
- **Option A:** Click Cell → Run All
- **Option B:** Run cells sequentially with Shift+Enter

**Monitor Progress:**
- Watch console output for progress messages
- Two-phase structure: **PHASE 1/2: DIA-NN Search** → **PHASE 2/2: Python Analysis**
- Each step shows duration: `[DONE] Load report (1.4s)`
- Typical completion time: 10 minutes to several hours depending on dataset size

---

### Step 6: Review Results

Check the output folders:

| Folder | Contents | Key Files |
|--------|----------|-----------|
| `results/tables/` | Quantitative data | `matrix_processed.csv`, `stats.csv`, `significant_proteins.csv` |
| `results/qc/` | QC & statistical plots | **Standard:** `pca.png`, `correlation.png`, `heatmap.png`<br>**Advanced QC (v4.1.0+):** `qc_identifications.png`, `qc_normalization_check.png`, `qc_cv_distribution.png`, `qc_missingness.png`, `qc_dynamic_range.png`, `pvalue_histogram.png` |
| `results/figures/` | Analysis visualizations | `volcano.png`, `volcano_interactive.html`, `ma_plot.png` (v4.1.0+) |
| `diann_output/` | DIA-NN outputs | `diann_report.parquet`, `diann_report.pg_matrix.tsv`, logs |

The pipeline also generates `run_manifest.json` in `results/` with complete analysis metadata.

---

## Analysis Parameters

Adjust these in the configuration cells if needed:

**Core Pipeline Settings:**
| Parameter | Purpose | Default | Options |
|-----------|---------|---------|---------|
| `STARTING_POINT` | Pipeline entry point | `"raw_files"` | `"raw_files"`, `"diann_output"` |
| `QUANT_SOURCE` | Data source for quantification | `"pg_matrix"` | `"pg_matrix"`, `"main_report"` |
| `LIBRARY_MODE` | Library generation strategy (library-free only) | `"single_pass"` | `"single_pass"`, `"two_pass"` |

**DIA-NN Search Parameters (applies when STARTING_POINT='raw_files'):**
| Parameter | Purpose | Default | Range/Options |
|-----------|---------|---------|---------------|
| `DIANN_THREADS` | CPU cores for DIA-NN | 8 | 1 - 32 |
| `DIANN_FDR` | DIA-NN search FDR threshold | 0.01 | 0.001 - 0.05 |
| `DIANN_MBR` | Match-between-runs | **True** | True/False |
| `DIANN_GENERATE_MATRICES` | Generate pg_matrix.tsv | True | True/False |
| `DIANN_MASS_ACC` | MS2 mass tolerance (ppm) | None (auto) | 10.0-20.0 for high-res |
| `DIANN_MS1_ACCURACY` | MS1 mass tolerance (ppm) | None (auto) | 4.0-15.0 for high-res |

**Python Analysis Parameters:**
| Parameter | Purpose | Default | Range/Options |
|-----------|---------|---------|---------------|
| `FILTERING_FDR` | Python-side FDR (main_report mode only) | 0.01 | 0.001 - 0.05 |
| `FILTER_PRECURSORS` | Precursor FDR filter (main_report mode only) | False | True/False |
| `NORMALIZATION_MODE` | Normalization method | `"median"` | `"median"`, `"none"` |
| `DEA_METHOD` | Statistical method for differential analysis | `"limma"` | `"limma"`, `"ttest"` |
| `ENABLE_IMPUTATION` | Impute missing values for visualization | True | True/False |
| `LOG2FC_THRESHOLD` | Fold-change cutoff for significance | 1.0 | 0.5 - 2.0 |
| `Q_THRESHOLD` | Adjusted p-value cutoff | 0.05 | 0.01 - 0.1 |
| `REFERENCE_GROUP` | Baseline group for fold change | None | Any condition name |

**Missing Value Handling (Automatic):**
The pipeline automatically implements a **dual-path architecture** for missing values:
- **Statistics:** Uses raw data with NaNs preserved (honest p-values, no artificial certainty)
- **Visualization:** Uses imputed data via left-censored method (complete matrices for PCA/heatmaps)
- **Method:** Left-censored imputation (row_min - 1.8 in log2 space, ~3.5-fold below minimum)
- **No user configuration needed** - scientifically optimal strategy applied automatically

**Plot Generation Toggles:**
| Parameter | Purpose | Default |
|-----------|---------|---------|
| `PLOT_PCA` | Generate PCA plot | True |
| `PLOT_CORRELATION` | Generate correlation heatmap | True |
| `PLOT_HEATMAP` | Generate top proteins heatmap | True |
| `PLOT_VOLCANO` | Generate static volcano plot | True |
| `PLOT_VOLCANO_INTERACTIVE` | Generate interactive volcano plot | True |

⚠️ **Note:** When `QUANT_SOURCE="pg_matrix"` (default), `FILTERING_FDR` and `FILTER_PRECURSORS` are ignored. DIA-NN applies fixed 1% global + 5% run-specific FDR. To use custom FDR thresholds, set `QUANT_SOURCE="main_report"`.

📊 **Statistical Methods:** The pipeline defaults to `DEA_METHOD="limma"` (requires R + rpy2), which uses empirical Bayes moderation for improved statistical power. If R/limma is unavailable, the pipeline automatically falls back to `"ttest"` (scipy t-test). Both methods apply Benjamini-Hochberg FDR correction. See SETUP.md for R installation instructions.

---

## Configuration Rationale: Why These Parameter Values?

| Parameter | Default | Scientific Basis |
|-----------|---------|------------------|
| `LOG2FC_THRESHOLD` | 1.0 | **2-fold change** = minimum biologically relevant effect size in proteomics (standard across literature) |
| `Q_THRESHOLD` | 0.05 | **5% FDR** = balance between sensitivity (detecting true effects) and specificity (avoiding false discoveries) |
| **n ≥ 2 per group** | Required | Variance estimation is mathematically undefined for n=1 (limma requirement) |
| `NORMALIZATION_MODE` | median | **Median centering** is robust to outliers, removes technical shifts without distorting biological signal |
| Imputation offset | min - 1.8 | **Left-censored approach** (~3.5-fold below minimum) matches Perseus default for detection-limit missing data |

---

## How R/Limma Integration Works

The pipeline uses **atomic R execution** for stability and correctness:

**Data Flow:**
1. Python pushes data to R (using `pandas2ri` converter only)
2. All limma operations run in a single R script block (lmFit → contrasts → eBayes)
3. Python pulls final results table back

**Why This Approach:**
- Prevents data conversion bugs during R↔Python transfer
- Using both `pandas2ri` + `numpy2ri` converters causes conflicts (NumPy converts results to recarrays, which lack pandas methods)
- Atomic execution keeps all R operations isolated, ensuring stability

**What You'll See:**
```
[LIMMA] Using 'Low' as reference group (baseline) vs 'High'
[LIMMA] Filtered 29 proteins (n < 2 in at least one group).
[LIMMA] Tested: 2116 proteins, Significant: 30
```

If limma fails (R unavailable or error), automatic fallback:
```
[WARNING] limma execution failed: [error message]
[WARNING] Falling back to t-test method
[STATS] tested: 2116 sig: 26
```

Both methods are scientifically valid. Limma provides better statistical power with small sample sizes (n=3-5) by borrowing variance information across all proteins (empirical Bayes).

---

## Technical Limitations

### Two-Group Comparisons Only
- **Current**: Compares exactly 2 experimental conditions
- **Future**: Multi-group support planned for v5.0.0

### Single-Replicate Analysis
- **Allowed**: n=1 vs n=1 comparisons are permitted
- **Result**: Fold-changes calculated, p-values set to NaN
- **Interpretation**: Use with caution - no statistical validation possible, biological replicates strongly recommended

### On/Off Protein Statistics
- **Detection Method**: Identifies proteins with complete presence/absence
  - ALL replicates in one group have the protein (detected)
  - ALL replicates in other group lack the protein (not detected)
- **Statistical Treatment**:
  - P-values: Symbolic 1e-300 (marks extreme detection, not real statistics)
  - Fold-changes: Proxy calculation using noise floor (minimum - 1.8)
  - AveExpr: Mean of "On" group only
- **Interpretation**: Biologically valid for on/off regulation (e.g., pathway activation) but not statistically tested like quantitative changes

---

## Understanding Results: ResultType Column

Your output tables include a `ResultType` column that distinguishes different kinds of significant proteins:

**"Statistical"** - Standard differential expression
- Tested by limma or t-test with real p-values
- Both groups have quantified values
- Standard interpretation: fold-change reflects quantitative difference

**"Only_in_[GroupName]"** - Presence/absence detection
- Protein detected in ALL replicates of one group
- Completely absent in ALL replicates of other group
- P-values are symbolic (1e-300) to mark extreme detection
- These proteins appear in "top results" but represent different biology

**Biological Meaning:**
- **"Statistical" proteins**: Quantitative up/down-regulation (enzyme expression changes, protein abundance shifts)
- **"Only_in" proteins**: On/off regulation (pathway activation/suppression, cell-type-specific proteins, post-translational modifications)

Both types are valid discoveries. When reporting results:
```
Total significant: 42
  - Statistical (quantitative changes): 30 proteins
  - On/Off (presence/absence): 12 proteins
```

---

## Expected Processing Times

| Dataset Size | Approximate Time |
|--------------|------------------|
| 5-10 samples | 10-30 minutes |
| 20-50 samples | 1-3 hours |
| 100+ samples | 4+ hours |

Processing time depends on file size, computer specs, and analysis complexity.

---

## Common Issues and Solutions

| Problem | Likely Cause | Solution |
|---------|--------------|----------|
| "DIA-NN not found" | Wrong path in DIANN_PATH | Verify DIA-NN installation path in **[2] Configuration** |
| "No RAW files found" | Files not in RAW_DIR | Check file location and RAW_GLOB pattern |
| "Design file missing" | Wrong DESIGN_PATH | Verify design.csv exists with Filename,Sample,Condition columns |
| "Matrix file not found" | QUANT_SOURCE='pg_matrix' but no matrix | Set DIANN_GENERATE_MATRICES=True or use QUANT_SOURCE='main_report' |
| "Empty matrix after filtering" | Too strict FDR (main_report mode) | Increase FILTERING_FDR to 0.05 or check data quality |
| "Need exactly 2 conditions" | Wrong condition count | Current version supports pairwise comparisons only |
| "limma not available" warning | R or limma not installed | Pipeline auto-falls back to t-test. To use limma, see SETUP.md Step 2 |
| "rpy2 not installed" warning | Python-R bridge missing | Pipeline auto-falls back to t-test. Install: `conda install rpy2 -y` |
| Out of memory errors | Insufficient RAM | Reduce dataset size or increase system RAM |
| Very slow processing | High CPU usage | Reduce DIANN_THREADS parameter |
| "Report does not match RAW files" | Using wrong report | Check STARTING_POINT and paths are correct |

---

## Quality Control Checks

After analysis completion, verify:

- **Sample count:** Check that all expected samples appear in results
- **Protein count:** Typical range 1,000-10,000 proteins depending on organism and depth
- **Missing data:** Check `run_manifest.json` for missing data percentage
- **PCA plot:** Samples should cluster by condition, replicates should group together
- **Volcano plot:** Should show clear separation between significant and non-significant proteins

---

## Single-Replicate Experiments

The pipeline supports single-replicate comparisons (n=1 vs n=1):
- Fold-changes are calculated normally
- Statistical significance (p-values, q-values) cannot be calculated
- Results saved to `proteins_passing_fc_threshold.csv` instead of `significant_proteins.csv`
- Use with caution - no statistical validation possible

---

## Data Management Best Practices

- Keep raw files read-only after acquisition
- Document analysis parameters and DIA-NN version used in lab notebook
- Export conda environment for reproducibility:
  ```bash
  conda activate diann-py
  conda env export > environment.yml
  ```
- Archive complete project folders with results for future reference
- Save `run_manifest.json` with your published data for reproducibility

---

## Getting Help

If you encounter persistent issues:

1. Check the `logs/` folder for detailed error messages
2. Verify all file paths are correct and files exist
3. Ensure adequate disk space (>10 GB free recommended)
4. Try with a smaller test dataset first (2-3 samples)
5. Review `run_manifest.json` for configuration details
6. Consult with your local bioinformatics support

For DIA-NN specific issues, see: https://github.com/vdemichev/DiaNN
