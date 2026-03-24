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
conda install -c conda-forge jupyterlab pandas numpy scipy scikit-learn matplotlib statsmodels pyarrow seaborn openpyxl plotly -y
pip install rpy2
python -m ipykernel install --user --name diann-py --display-name "Python (diann-py)"
```

> **Note:** rpy2 is installed via pip, not conda. Using `conda install rpy2` would pull in
> conda-forge's `r-base` as a dependency, which has a known bug on Windows (`stats.dll` fails to load).
> Installing rpy2 via pip avoids this — it connects to your separately installed CRAN R instead.

### 2. Optional: Install R for Advanced Statistics

**Why install R?**
The pipeline uses R's limma package (Linear Models for Microarray Data) for differential expression analysis. Limma provides superior statistical performance compared to standard t-tests, especially for small sample sizes (n=3-5 replicates). It uses empirical Bayes moderation to borrow information across all proteins for more stable variance estimates.

**What if I skip this step?**
The pipeline will automatically fall back to Python's scipy t-test method if R is unavailable. The pipeline remains fully functional, but you'll miss out on limma's improved statistical power.

**Installation Steps:**

#### 2a. Install R for Windows

> **Important:** Install R from CRAN (the official source), not from conda-forge.
> The conda-forge `r-base` Windows package has a known bug where `stats.dll` fails to load.

1. Download R from: https://cran.r-project.org/bin/windows/base/
2. Run the installer (R-4.3.x recommended; R-4.4.x also works)
3. Use these settings:
   - Installation path: Default (e.g., `C:\Program Files\R\R-4.3.2`)
   - Select components: **Full installation** (default)
   - Startup options: Default (No customization needed)
   - Start Menu shortcuts: Yes (default)
4. Complete installation and close installer

#### 2b. Set R_HOME for the Conda Environment

rpy2 needs to know where R is installed. Set the `R_HOME` environment variable:

```bash
conda activate diann-py
conda env config vars set R_HOME="C:\Program Files\R\R-4.3.2" -n diann-py
conda activate diann-py
```

Replace `R-4.3.2` with your actual R version folder name.

> **Why is this needed?** Jupyter notebook kernels don't always inherit the system PATH,
> so rpy2 may not find R automatically. Setting `R_HOME` explicitly ensures it works
> in all contexts (command line, VS Code, JupyterLab).

#### 2c. Install Bioconductor and limma Package

Open **Anaconda Prompt** and run:

```bash
conda activate diann-py
Rscript -e "install.packages('BiocManager', repos='https://cloud.r-project.org')"
Rscript -e "BiocManager::install('limma', ask=FALSE)"
```

#### 2d. Verify R Integration

Test the full chain — rpy2 connecting to R and loading limma:

```bash
conda activate diann-py
python -c "from rpy2.robjects.packages import importr; limma = importr('limma'); print('limma available via rpy2!')"
```

If you see "limma available via rpy2!" without errors, R integration is working correctly.

**Troubleshooting R Installation:**
- **rpy2 can't find R / crashes on import:** Verify `R_HOME` is set correctly: `conda env config vars list -n diann-py`
- **"stats" package not found at startup:** Your R installation may be corrupted. Reinstall R from CRAN (not conda-forge).
- **R console won't launch:** Verify R is in system PATH or use full path (e.g., `"C:\Program Files\R\R-4.3.2\bin\R.exe"`)
- **BiocManager install fails:** Check internet connection, or try different CRAN mirror in R: `chooseCRANmirror()`
- **limma import fails:** Ensure you installed limma in the same R installation that `R_HOME` points to
- **"make: command not found" warnings:** These are harmless and can be ignored — rpy2 falls back to direct DLL loading on Windows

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
python -c "import rpy2; print('rpy2 installed')"
```

You should see version numbers without errors.

**Optional:** If you installed R (Step 2), verify limma integration:

```bash
python -c "from rpy2.robjects.packages import importr; importr('limma'); print('limma: OK')"
```

If all tests pass, close the prompt - setup is complete.

> **Note:** You may see "make: command not found" and "R was not built as a library" warnings
> during rpy2 import. These are harmless on Windows and do not affect functionality.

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
- Install: `pip install rpy2` (not conda)
- Ensure R is installed from CRAN (see Step 2)

**limma not available / R integration fails:**
- Verify `R_HOME` is set: `conda env config vars list -n diann-py`
- Verify R works: `Rscript -e "library(stats); cat('OK\n')"`
- Reinstall limma: `Rscript -e "BiocManager::install('limma', ask=FALSE)"`
- Pipeline will automatically use t-test method if limma unavailable