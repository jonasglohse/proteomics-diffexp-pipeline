"""
pipeline_core.diann
~~~~~~~~~~~~~~~~~~~
DIA-NN execution and related I/O functions.
Extracted from diann_pipeline_full.py (v4.1.0).

NOTE: run_diann() signature changed — all DIA-NN search parameters are now
explicit keyword arguments instead of reading module-level globals.
"""
from __future__ import annotations

import datetime
import shlex
import subprocess
from pathlib import Path
from typing import Optional, Sequence

from .utils import display_path, write_text


# ---------------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------------

def _validate_input_paths(diann_path: str, files: Sequence[str]):
    p = Path(diann_path)
    if not p.exists():
        raise FileNotFoundError(f"DIANN_PATH not found: {p}")
    if not files:
        raise FileNotFoundError("No RAW files found. Check RAW_DIR and RAW_GLOB.")
    for f in files:
        if not Path(f).exists():
            raise FileNotFoundError(f"Missing RAW: {f}")


# ---------------------------------------------------------------------------
# Log management
# ---------------------------------------------------------------------------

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


# ---------------------------------------------------------------------------
# DIA-NN execution
# ---------------------------------------------------------------------------

def run_diann(
    diann_path: str,
    files: Sequence[str],
    out_dir: Path,
    *,
    # Search mode
    use_library_free: bool = True,
    library: Optional[Path] = None,
    fasta_file: Optional[Path] = None,
    library_mode: str = "single_pass",
    save_library: bool = True,
    # Run parameters
    threads: int = 8,
    fdr: float = 0.01,
    report_file: str = "diann_report.parquet",
    # Digestion parameters
    protease: Optional[str] = None,
    missed_cleavages: Optional[int] = None,
    # Modifications
    fixed_modifications: Optional[str] = None,
    variable_modifications: Optional[str] = None,
    # Instrument settings
    mass_acc: Optional[float] = None,
    ms1_accuracy: Optional[float] = None,
    # Feature flags
    generate_matrices: bool = True,
    mbr: bool = True,
    # Free-form override
    extra_args_str: Optional[str] = None,
    extra_args: Optional[Sequence[str]] = None,
) -> Path:
    """
    Execute DIA-NN and return the path to the produced *main* report.

    Implements configurable library-free workflow based on library_mode:

    SINGLE-PASS MODE (default, recommended):
    - One command with --fasta, --fasta-search, --predictor, and raw files
    - Generates library in-memory and quantifies in one step (fastest)
    - Optionally saves library to disk if save_library=True

    TWO-PASS MODE (advanced, for library reuse):
    - Pass 1: Generate library (--fasta, --fasta-search, --predictor, NO raw files)
    - Pass 2: Quantify using generated library (--lib, raw files)

    LIBRARY-BASED MODE:
    - Single pass using pre-built spectral library
    """
    out_dir = Path(out_dir)
    logs = out_dir / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    clean_old_logs(logs, keep_last=5)

    report = out_dir / report_file

    # Detect library-free mode
    is_library_free = (library is None and fasta_file is not None)

    # Build extra_args from explicit config parameters
    extra_args_list = []

    # Digestion parameters
    if protease is not None:
        extra_args_list += ["--cut", protease]
    if missed_cleavages is not None:
        extra_args_list += ["--missed-cleavages", str(missed_cleavages)]

    # Modifications
    if fixed_modifications is not None:
        extra_args_list += ["--fixed-mod", fixed_modifications]
    if variable_modifications is not None:
        extra_args_list += ["--var-mod", variable_modifications]

    # Instrument-specific settings
    if mass_acc is not None:
        extra_args_list += ["--mass-acc", str(mass_acc)]
    if ms1_accuracy is not None:
        extra_args_list += ["--ms1-accuracy", str(ms1_accuracy)]

    # Boolean flags
    if generate_matrices:
        extra_args_list += ["--matrices"]
    if mbr:
        extra_args_list += ["--reanalyse"]

    # Free-form override (comes last so it can override explicit params)
    if extra_args_str:
        extra_args_list += shlex.split(extra_args_str)

    # Merge with any extra_args passed to function (for backward compatibility)
    if extra_args is not None:
        extra_args_list = list(extra_args) + extra_args_list

    if is_library_free:
        is_single_pass = (library_mode == "single_pass")

        if is_single_pass:
            # ============================================================
            # SINGLE-PASS MODE (default, recommended)
            # ============================================================
            print("  [DIA-NN] Library-free mode detected")
            print(f"  [DIA-NN] Library mode: {library_mode} (recommended)")
            print("  [DIA-NN] Generating library and quantifying in one step...")
            if save_library:
                print(f"  [DIA-NN] Library will be saved to: library.predicted.speclib")
            else:
                print("  [DIA-NN] Library will be generated in-memory only")

            cmd = [str(diann_path)]

            for f in files:
                cmd += ["--f", str(f)]

            cmd += [
                "--fasta", str(fasta_file),
                "--fasta-search",
                "--predictor",
            ]

            if save_library:
                cmd += ["--out-lib", str(out_dir / "library")]

            cmd += [
                "--out", str(report),
                "--qvalue", str(fdr),
                "--threads", str(threads)
            ]

            if extra_args_list:
                cmd += extra_args_list

            write_text(logs / "diann_command.txt", " ".join(shlex.quote(c) for c in cmd))

            ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
            log_out = logs / f"diann_stdout_{ts}.log"
            log_err = logs / f"diann_stderr_{ts}.log"

            with log_out.open("w", encoding="utf-8") as fo, log_err.open("w", encoding="utf-8") as fe:
                proc = subprocess.run(cmd, stdout=fo, stderr=fe, check=False, shell=False, cwd=str(out_dir))

            if proc.returncode != 0:
                raise RuntimeError(f"DIA-NN single-pass failed (exit {proc.returncode}). See logs in {display_path(logs)}")

            print("  [DIA-NN] Analysis complete")

            if save_library:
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
            print(f"  [DIA-NN] Library mode: {library_mode} (advanced)")

            # --- PASS 1: Generate library WITHOUT quantifying ---
            print("  [DIA-NN] Pass 1: Generating spectral library (no quantification)...")

            cmd1 = [str(diann_path)]

            cmd1 += [
                "--fasta", str(fasta_file),
                "--fasta-search",
                "--predictor",
                "--out-lib", str(out_dir / "library"),
                "--qvalue", str(fdr),
                "--threads", str(threads)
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

            # Find the generated library
            library_path = out_dir / "library.predicted.speclib"
            if not library_path.exists():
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

            for f in files:
                cmd2 += ["--f", str(f)]

            cmd2 += [
                "--lib", str(library_path),
            ]

            if fasta_file:
                cmd2.append("--fasta")
                cmd2.append(str(fasta_file))

            cmd2 += [
                "--out", str(report),
                "--qvalue", str(fdr),
                "--threads", str(threads)
            ]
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
            cmd += ["--fasta", str(fasta_file), "--fasta-search", "--predictor"]

        cmd += ["--out", str(report), "--qvalue", str(fdr), "--threads", str(threads)]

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

    raise FileNotFoundError(
        f"DIA-NN reported success but expected report file not found.\n"
        f"Expected: {display_path(report)}\n"
        f"Check DIA-NN logs in: {display_path(logs)}"
    )
