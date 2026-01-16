# First-Time Setup Guide

*Complete this section once per computer/user*

---

## System Requirements

- **OS:** Windows 10/11 (64-bit)
- **RAM:** 16 GB minimum, 32 GB recommended
- **Storage:** 50+ GB free space
- **Access:** Administrator privileges for installation

---

## Installation Steps

### 1. Install Python Environment

Download Miniconda from: https://docs.conda.io/en/latest/miniconda.html

Run installer with defaults:
- Install type: "Just Me"
- Add to PATH: OFF (unchecked)
- Register as default Python: OFF (unchecked) - avoid conflicts with system Python

Open **Anaconda Prompt** and run these commands:

```bash
conda create -y -n diann-py python=3.12
conda activate diann-py
conda install -c conda-forge jupyterlab pandas numpy scipy scikit-learn matplotlib statsmodels pyarrow seaborn openpyxl plotly rpy2 -y
python -m ipykernel install --user --name diann-py --display-name "Python (diann-py)"
```

### 2. Optional: Install R for Advanced Statistics

**Why install R?**
The pipeline uses R's limma package (Linear Models for Microarray Data) for differential expression analysis. Limma provides superior statistical performance compared to standard t-tests, especially for small sample sizes (n=3-5 replicates). It uses empirical Bayes moderation to borrow information across all proteins for more stable variance estimates.

**What if I skip this step?**
The pipeline will automatically fall back to Python's scipy t-test method if R is unavailable. The pipeline remains fully functional, but you'll miss out on limma's improved statistical power.

**Installation Steps:**

#### 2a. Install R for Windows

1. Download R from: https://cran.r-project.org/bin/windows/base/
2. Run the installer (R-4.4.x-win.exe or newer)
3. Use these settings:
   - Installation path: Default (e.g., `C:\Program Files\R\R-4.4.2`)
   - Select components: **Full installation** (default)
   - Startup options: Default (No customization needed)
   - Start Menu shortcuts: Yes (default)
4. Complete installation and close installer

#### 2b. Install Bioconductor and limma Package

Open **Anaconda Prompt** and run these commands:

```bash
# Activate your environment
conda activate diann-py

# Launch R console
R
```

You should see the R prompt (`>`). Now run these commands **inside R**:

```r
# Install Bioconductor package manager (first time only)
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install limma package
BiocManager::install("limma")

# Verify installation
library(limma)

# If you see "Welcome to limma..." message, installation succeeded!
# Exit R console
q()
```

When prompted "Save workspace image?", type `n` and press Enter.

#### 2c. Verify R Integration

Back in **Anaconda Prompt** (not R console), test the integration:

```bash
conda activate diann-py
python -c "from rpy2.robjects.packages import importr; limma = importr('limma'); print('limma available via rpy2!')"
```

If you see "limma available via rpy2!" without errors, R integration is working correctly.

**Troubleshooting R Installation:**
- If R console won't launch: Verify R is in system PATH or use full path (e.g., `"C:\Program Files\R\R-4.4.2\bin\R.exe"`)
- If BiocManager install fails: Check internet connection, or try different CRAN mirror in R: `chooseCRANmirror()`
- If rpy2 can't find R: Restart your computer after R installation
- If limma import fails: Ensure you installed limma in the same R installation that rpy2 detects

### 3. Install DIA-NN

- Download from: https://github.com/vdemichev/DiaNN/releases
- Run MSI installer (accept defaults)
- **Record the installation path** - you'll need this later
- Typical path: `C:\Program Files\DIA-NN\1.8\diann.exe` or `C:\Program Files\DIA-NN\2.2.0\diann.exe`

### 4. Install Required Dependencies

These are often needed on fresh Windows installations:

- **Visual C++ Redistributable (x64):** https://learn.microsoft.com/en-us/cpp/windows/latest-supported-vc-redist

**Optional (only if converting vendor files):**
- **.NET SDK 8 (x64):** https://dotnet.microsoft.com/download/dotnet/8.0
- Required only if you plan to use ProteoWizard's msconvert tool

Download and install, then restart your computer.

### 5. Optional: ProteoWizard

Only needed if you plan to convert vendor files (.raw, .wiff) to .mzML:

- Download from: https://proteowizard.sourceforge.io/download.html
- Install with defaults (includes msconvert tool)

---

## Setup Verification

Test your installation by opening **Anaconda Prompt** and running:

```bash
conda activate diann-py
jupyter lab --version
python -c "import pyarrow; print('pyarrow:', pyarrow.__version__)"
python -c "import rpy2; print('rpy2:', rpy2.__version__)"
```

You should see version numbers without errors.

**Optional:** If you installed R (Step 2), verify limma integration:

```bash
python -c "from rpy2.robjects.packages import importr; importr('limma'); print('limma: OK')"
```

If all tests pass, close the prompt - setup is complete.

---

## Troubleshooting

**"jupyter lab" not found:**
- Ensure you ran `conda activate diann-py` first
- Reinstall: `conda install -c conda-forge jupyterlab -y`

**"pyarrow" import error:**
- Install: `conda install -c conda-forge pyarrow -y`

**DIA-NN won't run:**
- Verify Visual C++ Redistributable is installed
- Check DIA-NN path is correct in notebook CONFIG cell

**"rpy2" import error:**
- Install: `conda install -c conda-forge rpy2 -y`
- If persists, ensure R is installed (see Step 2)

**limma not available / R integration fails:**
- Verify R is installed: Run `R --version` in Anaconda Prompt
- Reinstall limma: Launch R console and run `BiocManager::install("limma")`
- Restart computer after R installation
- Pipeline will automatically use t-test method if limma unavailable