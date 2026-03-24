# %% [markdown]
# # DIA-NN Search Runner
#
# Configure and execute DIA-NN mass spectrometry search.
#
# **Usage:**
# 1. Edit the config cell below (Cell 2) with your paths and parameters
# 2. Run All cells
# 3. When done, open `02_two_group_analysis.py` for downstream analysis
#
# **Requirements:** DIA-NN 2.0+ installed, .raw/.mzML files in RAW_DIR

# %%
# Imports
from __future__ import annotations
import warnings; warnings.filterwarnings("ignore")

from pathlib import Path
from typing import Optional

from pipeline_core.diann import run_diann, _validate_input_paths, clean_old_logs
from pipeline_core.loading import resolve_raw_files
from pipeline_core.utils import display_path

# %%
# ============================================================
# CONFIGURATION — Edit this cell
# ============================================================

# --- Paths ---
DIANN_PATH: str = r"C:\Program Files\DIA-NN\2.2.0\diann.exe"
RAW_DIR: Path = Path(r"C:\Data\PROJECT_NAME\raw")
RAW_GLOB: str = "*.raw"                     # Pattern to match raw files
OUT_DIR: Path = Path(r"C:\Data\PROJECT_NAME\diann_output")

# --- Search mode (choose ONE) ---
# Option 1: Library-free (recommended)
FASTA_FILE: Optional[Path] = Path(r"C:\Data\PROJECT_NAME\fasta\organism.fasta")
LIBRARY_FILE: Optional[Path] = None

# Option 2: Library-based (uncomment below, comment out Option 1)
# FASTA_FILE: Optional[Path] = None
# LIBRARY_FILE: Optional[Path] = Path(r"C:\Data\PROJECT_NAME\library\spectral_lib.tsv")

# --- Library generation strategy (library-free mode only) ---
LIBRARY_MODE: str = "single_pass"     # "single_pass" (fast) or "two_pass" (reusable library)
SAVE_LIBRARY: bool = True             # Save generated library to disk

# --- Search parameters ---
REPORT_FILE: str = "diann_report.parquet"
DIANN_THREADS: int = 8
DIANN_FDR: float = 0.01

# Digestion (None = DIA-NN defaults)
DIANN_PROTEASE: Optional[str] = None           # e.g. "K*,R*" for trypsin
DIANN_MISSED_CLEAVAGES: Optional[int] = None   # e.g. 1

# Modifications (None = DIA-NN defaults)
DIANN_FIXED_MODIFICATIONS: Optional[str] = None      # e.g. "Carbamidomethyl (C)"
DIANN_VARIABLE_MODIFICATIONS: Optional[str] = None    # e.g. "Oxidation (M)"

# Instrument settings (None = auto-optimize)
DIANN_MASS_ACC: Optional[float] = None    # MS2 ppm, e.g. 15.0 for timsTOF
DIANN_MS1_ACCURACY: Optional[float] = None  # MS1 ppm, e.g. 15.0 for timsTOF

# Algorithm
DIANN_MBR: bool = True                    # Match-between-runs
DIANN_GENERATE_MATRICES: bool = True      # Generate pg_matrix.tsv, pr_matrix.tsv

# Free-form extra flags (advanced)
DIANN_EXTRA_ARGS: str = ""
# Examples: "--min-pr-charge 2 --speed Fast --peptidoforms"

# %%
# Validate configuration
errors = []

if not Path(DIANN_PATH).exists():
    errors.append(f"DIA-NN not found: {DIANN_PATH}")

if not RAW_DIR.exists():
    errors.append(f"RAW_DIR not found: {display_path(RAW_DIR)}")

if (FASTA_FILE is None) == (LIBRARY_FILE is None):
    errors.append("Set exactly ONE of FASTA_FILE or LIBRARY_FILE (not both, not neither)")
else:
    if FASTA_FILE is not None and not Path(FASTA_FILE).exists():
        errors.append(f"FASTA file not found: {display_path(Path(FASTA_FILE))}")
    if LIBRARY_FILE is not None and not Path(LIBRARY_FILE).exists():
        errors.append(f"Library file not found: {display_path(Path(LIBRARY_FILE))}")

if errors:
    print("CONFIGURATION ERRORS:")
    for e in errors:
        print(f"  [X] {e}")
    raise SystemExit("Fix configuration errors above before proceeding.")

# Display summary
print("=" * 60)
print("DIA-NN Search Configuration")
print("=" * 60)
print(f"  DIA-NN:       {DIANN_PATH}")
print(f"  RAW dir:      {display_path(RAW_DIR)}")
print(f"  Output dir:   {display_path(OUT_DIR)}")
if FASTA_FILE:
    print(f"  Search mode:  Library-free ({LIBRARY_MODE})")
    print(f"  FASTA:        {display_path(Path(FASTA_FILE))}")
else:
    print(f"  Search mode:  Library-based")
    print(f"  Library:      {display_path(Path(LIBRARY_FILE))}")
print(f"  Threads:      {DIANN_THREADS}")
print(f"  FDR:          {DIANN_FDR}")
print(f"  MBR:          {DIANN_MBR}")
print(f"  Matrices:     {DIANN_GENERATE_MATRICES}")
print("=" * 60)

# %%
# Resolve raw files
raw_files = resolve_raw_files(RAW_DIR, RAW_GLOB)
print(f"Found {len(raw_files)} raw files in {display_path(RAW_DIR)}:")
for f in raw_files:
    print(f"  {f.name}")

if len(raw_files) == 0:
    raise FileNotFoundError(
        f"No files matching '{RAW_GLOB}' in {display_path(RAW_DIR)}\n"
        "Check RAW_DIR and RAW_GLOB settings."
    )

# %%
# Run DIA-NN search
# This cell takes a long time — typically 10 min to several hours depending on data size.

_validate_input_paths(DIANN_PATH, [str(f) for f in raw_files])

report_path = run_diann(
    diann_path=DIANN_PATH,
    files=[str(f) for f in raw_files],
    out_dir=OUT_DIR,
    library=LIBRARY_FILE,
    fasta_file=FASTA_FILE,
    library_mode=LIBRARY_MODE,
    save_library=SAVE_LIBRARY,
    threads=DIANN_THREADS,
    fdr=DIANN_FDR,
    report_file=REPORT_FILE,
    protease=DIANN_PROTEASE,
    missed_cleavages=DIANN_MISSED_CLEAVAGES,
    fixed_modifications=DIANN_FIXED_MODIFICATIONS,
    variable_modifications=DIANN_VARIABLE_MODIFICATIONS,
    mass_acc=DIANN_MASS_ACC,
    ms1_accuracy=DIANN_MS1_ACCURACY,
    generate_matrices=DIANN_GENERATE_MATRICES,
    mbr=DIANN_MBR,
    extra_args_str=DIANN_EXTRA_ARGS,
)

print(f"\nDIA-NN complete! Report: {display_path(report_path)}")

# %%
# Verify outputs
print("Output files:")
for p in sorted(OUT_DIR.rglob("*")):
    if p.is_file():
        size_mb = p.stat().st_size / (1024 * 1024)
        print(f"  {p.relative_to(OUT_DIR)}  ({size_mb:.1f} MB)")

# %% [markdown]
# ## Next steps
#
# Open `02_two_group_analysis.py` and set:
# - `DIANN_OUTPUT_DIR` to the output directory above
# - `DESIGN_PATH` to your experimental design CSV
