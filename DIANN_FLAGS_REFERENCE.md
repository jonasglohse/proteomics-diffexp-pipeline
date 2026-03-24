# DIA-NN Command-Line Flags Reference

**Version:** For DIA-NN 2.2+
**Last Updated:** 2025-10-31

---

## Purpose

This document provides a comprehensive reference for all DIA-NN command-line flags that can be used with the `DIANN_EXTRA_ARGS` configuration parameter in the proteomics data analysis pipeline.

The `DIANN_EXTRA_ARGS` parameter allows you to pass any DIA-NN command-line arguments directly to the DIA-NN executable, providing full access to advanced features not exposed as explicit configuration parameters.

---

## Usage Example

In your pipeline configuration cell, set `DIANN_EXTRA_ARGS` as a space-separated string:

```python
# Basic usage - single flag
DIANN_EXTRA_ARGS: str = "--matrices"

# Multiple flags
DIANN_EXTRA_ARGS: str = "--matrices --mbr --reannotate"

# Flags with arguments
DIANN_EXTRA_ARGS: str = "--mass-acc 15.0 --ms1-accuracy 10.0 --speed Fast"

# Complex example
DIANN_EXTRA_ARGS: str = "--matrices --mbr --mass-acc 15.0 --peptidoforms --export-quant"
```

**Note:** Flags specified in `DIANN_EXTRA_ARGS` will be appended to the DIA-NN command after any explicitly configured parameters, allowing you to override defaults if needed.

---

## Quick Reference: Most Useful Flags

| Flag | Description | Example | When to Use |
|------|-------------|---------|-------------|
| `--matrices` | Generate protein/precursor matrices | `--matrices` | Want direct matrix outputs from DIA-NN |
| `--mbr` | Enable match-between-runs | `--mbr` | Increase identifications across similar samples |
| `--mass-acc` | MS2 mass accuracy (ppm) | `--mass-acc 15.0` | Instrument-specific optimization |
| `--ms1-accuracy` | MS1 mass accuracy (ppm) | `--ms1-accuracy 10.0` | Instrument-specific optimization |
| `--reannotate` | Update protein info from FASTA | `--reannotate` | Ensure latest protein annotations |
| `--missed-cleavages` | Max missed cleavages | `--missed-cleavages 2` | Allow more peptide variants |
| `--peptidoforms` | Enable peptidoform confidence | `--peptidoforms` | Distinguish modified peptides |
| `--speed` | Processing speed mode | `--speed Fast` | Balance speed vs. accuracy |
| `--export-quant` | Export raw fragment data | `--export-quant` | Deep dive into quantification |
| `--no-maxlfq` | Disable MaxLFQ | `--no-maxlfq` | Use alternative quantification |
| `--unrelated-runs` | Optimize for diverse samples | `--unrelated-runs` | Analyzing mixed sample types |
| `--report-decoys` | Include decoys in output | `--report-decoys` | QC and FDR validation |
| `--min-pep-len` | Minimum peptide length | `--min-pep-len 6` | Include shorter peptides |
| `--generate-spectral-library` | Create empirical library | `--generate-spectral-library` | Build project-specific library |
| `--dl-no-rt` | Disable RT prediction | `--dl-no-rt` | Use only experimental RT |

---

## Comprehensive Flag Reference

### Mass Accuracy & Calibration

#### `--mass-acc [ppm]`
**Description:** Sets MS2 (fragment ion) mass tolerance in ppm.
**Type:** Float
**Default:** 0 (auto-optimized on first run)
**Example:** `--mass-acc 15.0`
**Use when:** Optimizing for specific instrument types (timsTOF: 15.0, Orbitrap Astral: 10.0, TripleTOF/ZenoTOF: 20.0)

#### `--ms1-accuracy [ppm]`
**Description:** Sets MS1 (precursor ion) mass tolerance in ppm.
**Type:** Float
**Default:** 0 (auto-optimized)
**Example:** `--ms1-accuracy 10.0`
**Use when:** Instrument-specific optimization (timsTOF: 15.0, Orbitrap Astral: 4.0, TripleTOF: 12.0)

#### `--mass-acc-cal [ppm]`
**Description:** Sets mass accuracy used during calibration phase.
**Type:** Float
**Default:** Auto-detected
**Example:** `--mass-acc-cal 20.0`
**Use when:** Initial calibration needs broader tolerance

#### `--scan-window [N]`
**Description:** Approximate number of DIA cycles during average peptide elution.
**Type:** Integer
**Default:** 0 (auto-optimized)
**Example:** `--scan-window 8`
**Use when:** Fine-tuning for specific gradient lengths

---

### Digestion & Peptide Generation

#### `--cut [specification]`
**Description:** Customizes enzyme digest specificity beyond pre-configured options.
**Type:** String (enzyme specificity pattern)
**Default:** Trypsin (K*,R* except before P)
**Example:** `--cut K*,R*`
**Use when:** Using non-standard proteases or semi-specific searches

#### `--missed-cleavages [N]`
**Description:** Maximum number of allowed missed cleavage sites.
**Type:** Integer
**Default:** 1
**Example:** `--missed-cleavages 2`
**Use when:** Expecting incomplete digestion or modified peptides blocking cleavage

#### `--min-pep-len [N]`
**Description:** Minimum peptide length to consider in predicted library.
**Type:** Integer
**Default:** 7
**Example:** `--min-pep-len 6`
**Use when:** Including shorter peptides (caution: may increase FDR)

#### `--max-pep-len [N]`
**Description:** Maximum peptide length to consider in predicted library.
**Type:** Integer
**Default:** 30
**Example:** `--max-pep-len 40`
**Use when:** Including longer peptides or non-tryptic searches

#### `--min-prec-mz [m/z]`
**Description:** Minimum precursor m/z value to consider.
**Type:** Float
**Default:** Instrument-dependent
**Example:** `--min-prec-mz 300.0`
**Use when:** Limiting search space to specific m/z range

#### `--max-prec-mz [m/z]`
**Description:** Maximum precursor m/z value to consider.
**Type:** Float
**Default:** Instrument-dependent
**Example:** `--max-prec-mz 1800.0`
**Use when:** Limiting search space or excluding high m/z artifacts

#### `--min-prec-charge [Z]`
**Description:** Minimum precursor charge state.
**Type:** Integer
**Default:** 1
**Example:** `--min-prec-charge 2`
**Use when:** Excluding singly-charged precursors (common in proteomics)

#### `--max-prec-charge [Z]`
**Description:** Maximum precursor charge state.
**Type:** Integer
**Default:** 4
**Example:** `--max-prec-charge 5`
**Use when:** Including higher charge states for larger peptides

---

### Modifications

#### `--fixed-mod [name, mass, amino acids, label]`
**Description:** Declares fixed modifications affecting all specified amino acids.
**Type:** String (comma-separated)
**Example:** `--fixed-mod Carbamidomethyl,57.021464,C,fix`
**Use when:** Defining non-standard fixed modifications

#### `--var-mod [name, mass, amino acids, max count]`
**Description:** Declares variable modifications that may or may not be present.
**Type:** String (comma-separated)
**Example:** `--var-mod Oxidation,15.994915,M,3`
**Use when:** Searching for oxidation, phosphorylation, ubiquitination, etc.

#### `--lib-fixed-mod [modification]`
**Description:** Applies fixed modifications in silico to spectral library entries.
**Type:** String
**Example:** `--lib-fixed-mod Carbamidomethyl@C`
**Use when:** Library doesn't have required fixed modifications

#### `--full-unimod`
**Description:** Loads complete UniMod database for modification recognition.
**Type:** Boolean flag
**Example:** `--full-unimod`
**Use when:** Searching for rare or uncommon modifications

#### `--no-cut-after-mod`
**Description:** Prevents enzymatic cleavage after modified amino acids.
**Type:** Boolean flag
**Example:** `--no-cut-after-mod`
**Use when:** K-GG ubiquitin remnants or other modifications blocking cleavage

#### `--mod [modification declarations]`
**Description:** Declares modifications not automatically recognized by DIA-NN.
**Type:** String
**Example:** `--mod TMT,229.162932,K,fix`
**Use when:** Custom or non-standard modifications

#### `--original-mods`
**Description:** Prevents automatic conversion of declared modifications to UniMod format.
**Type:** Boolean flag
**Example:** `--original-mods`
**Use when:** Need exact control over modification definitions

---

### Deep Learning Predictions

#### `--dl-no-fr`
**Description:** Prevents replacement of library spectra with predicted values.
**Type:** Boolean flag
**Example:** `--dl-no-fr`
**Use when:** Trust experimental spectra more than predictions

#### `--dl-no-rt`
**Description:** Prevents replacement of retention time values with predictions.
**Type:** Boolean flag
**Example:** `--dl-no-rt`
**Use when:** Library has high-quality experimental RT values

#### `--dl-no-im`
**Description:** Prevents replacement of ion mobility values with predictions.
**Type:** Boolean flag
**Example:** `--dl-no-im`
**Use when:** Library has accurate experimental ion mobility data

#### `--tune-lib [filename]`
**Description:** Specifies spectral library for fine-tuning RT and IM models.
**Type:** Path to library file
**Example:** `--tune-lib C:\Data\calibration.speclib`
**Use when:** Have high-quality library for instrument-specific tuning

#### `--tune-rt`
**Description:** Enables fine-tuning of retention time predictor.
**Type:** Boolean flag
**Example:** `--tune-rt`
**Use when:** Adapting RT model to specific chromatography conditions

#### `--tune-im`
**Description:** Enables fine-tuning of ion mobility predictor.
**Type:** Boolean flag
**Example:** `--tune-im`
**Use when:** Adapting IM model to specific instrument

#### `--tune-fr`
**Description:** Enables fine-tuning of fragmentation predictor (DIA-NN 2.3+).
**Type:** Boolean flag
**Example:** `--tune-fr`
**Use when:** Optimizing fragmentation patterns for specific instrument

#### `--tune-lr [learning rate]`
**Description:** Sets learning rate for fine-tuning process.
**Type:** Float
**Example:** `--tune-lr 0.001`
**Use when:** Controlling speed of model adaptation

#### `--tune-restrict-layers`
**Description:** Limits fragmentation model fine-tuning to specific layers.
**Type:** Boolean flag
**Example:** `--tune-restrict-layers`
**Use when:** Preventing overfitting during fine-tuning

#### `--tokens [filename]`
**Description:** References custom token dictionary from fine-tuning.
**Type:** Path to tokens file
**Example:** `--tokens C:\Data\custom_tokens.txt`
**Use when:** Using previously fine-tuned models

#### `--rt-model [filename]`
**Description:** Specifies fine-tuned retention time model file (.pt format).
**Type:** Path to .pt file
**Example:** `--rt-model C:\Models\rt_model.pt`
**Use when:** Applying pre-trained RT model

#### `--im-model [filename]`
**Description:** Specifies fine-tuned ion mobility model file (.pt format).
**Type:** Path to .pt file
**Example:** `--im-model C:\Models\im_model.pt`
**Use when:** Applying pre-trained IM model

---

### Quantification

#### `--quant-strategy [mode]`
**Description:** Selects between QuantUMS (precision) and Legacy (direct) quantification.
**Type:** String ("QuantUMS" or "Legacy")
**Example:** `--quant-strategy Legacy`
**Use when:** Comparing quantification approaches or troubleshooting

#### `--quant-train-runs [first:last]`
**Description:** Trains QuantUMS parameters on specific run range by index.
**Type:** String (colon-separated indices)
**Example:** `--quant-train-runs 1:10`
**Use when:** Using specific runs as training set for QuantUMS

#### `--quant-sel-runs [N]`
**Description:** Automatically selects N representative runs for QuantUMS training.
**Type:** Integer
**Example:** `--quant-sel-runs 5`
**Use when:** Want automated selection of training runs

#### `--quant-params [parameters]`
**Description:** Applies pre-calculated QuantUMS parameters, skipping training.
**Type:** String (parameter values)
**Example:** `--quant-params "0.5,0.8,1.2"`
**Use when:** Reusing previously calculated QuantUMS parameters

#### `--quant-tims-sum`
**Description:** Sums signals across frames within DIA cycles for Synchro-PASEF.
**Type:** Boolean flag
**Example:** `--quant-tims-sum`
**Use when:** Analyzing timsTOF Synchro-PASEF data

#### `--no-maxlfq`
**Description:** Disables MaxLFQ protein quantity calculations.
**Type:** Boolean flag
**Example:** `--no-maxlfq`
**Use when:** Using alternative quantification methods or troubleshooting

#### `--site-ms1-quant`
**Description:** Uses MS1 apex intensities instead of fragment sums for PTM site quantification.
**Type:** Boolean flag
**Example:** `--site-ms1-quant`
**Use when:** Quantifying PTM sites with better MS1 signal

---

### FDR & Filtering

#### `--precursor-fdr [threshold]`
**Description:** Sets precursor-level FDR threshold.
**Type:** Float (0.0 to 1.0)
**Default:** 0.01 (1%)
**Example:** `--precursor-fdr 0.005`
**Use when:** Stricter or looser precursor identification criteria

#### `--protein-fdr [threshold]`
**Description:** Sets protein-level FDR threshold.
**Type:** Float (0.0 to 1.0)
**Default:** 0.01 (1%)
**Example:** `--protein-fdr 0.01`
**Use when:** Controlling protein-level false discoveries

#### `--pg-level-fdr`
**Description:** Applies FDR filtering at protein group level.
**Type:** Boolean flag
**Example:** `--pg-level-fdr`
**Use when:** Want group-level rather than individual protein FDR

#### `--gg-level-fdr`
**Description:** Applies FDR filtering at gene group level.
**Type:** Boolean flag
**Example:** `--gg-level-fdr`
**Use when:** Gene-centric analysis

#### `--peptidoforms`
**Description:** Enables peptidoform-specific confidence scoring with target-decoy approach.
**Type:** Boolean flag
**Example:** `--peptidoforms`
**Use when:** Need to distinguish between modified forms of same peptide

---

### Output & Reporting

#### `--matrices`
**Description:** Generates protein and precursor intensity matrices.
**Type:** Boolean flag
**Example:** `--matrices`
**Use when:** Want direct matrix outputs from DIA-NN (very useful for downstream analysis)

#### `--report-decoys`
**Description:** Includes decoy identifications in output files.
**Type:** Boolean flag
**Example:** `--report-decoys`
**Use when:** Quality control and FDR validation

#### `--export-quant`
**Description:** Exports raw fragment intensities and quality metrics.
**Type:** Boolean flag
**Example:** `--export-quant`
**Use when:** Deep dive into quantification or custom downstream analysis

#### `--matrix-spec-q [threshold]`
**Description:** Sets run-specific protein-level FDR filter for output matrices.
**Type:** Float (0.0 to 1.0)
**Default:** 0.05 (5%)
**Example:** `--matrix-spec-q 0.01`
**Use when:** Stricter filtering for matrix outputs

#### `--xic [N]`
**Description:** Extracts chromatograms within N seconds of elution apex.
**Type:** Integer (seconds)
**Default:** 10
**Example:** `--xic 15`
**Use when:** Wider or narrower extraction windows needed

#### `--xic-theoretical-fr`
**Description:** Extracts theoretical y/b-series fragments including common neutral losses.
**Type:** Boolean flag
**Example:** `--xic-theoretical-fr`
**Use when:** Comprehensive fragment extraction for validation

#### `--out [filename]`
**Description:** Sets main output report filename (.parquet format preferred).
**Type:** Path
**Example:** `--out C:\Data\custom_report.parquet`
**Use when:** Custom output naming (usually handled by pipeline)

#### `--output-library [filename]`
**Description:** Specifies empirical library output location and naming template.
**Type:** Path
**Example:** `--output-library C:\Data\empirical.speclib`
**Use when:** Generating empirical libraries

#### `--predicted-library [filename]`
**Description:** Names predicted library file (.predicted.speclib format).
**Type:** Path
**Example:** `--predicted-library C:\Data\predicted.speclib`
**Use when:** Custom naming for predicted libraries

---

### Performance

#### `--threads [N]`
**Description:** Sets number of CPU threads for processing.
**Type:** Integer
**Default:** System-dependent
**Example:** `--threads 16`
**Use when:** Optimizing CPU usage (≤16 cores: use logical cores; >16: use physical cores)
**Note:** Already exposed as `THREADS` parameter in pipeline config

#### `--speed [mode]`
**Description:** Controls peak filtering and RT/IM filtering stringency.
**Type:** String
**Options:** "Optimal results", "Fast", "Ultra-fast"
**Example:** `--speed Fast`
**Use when:** Balancing processing time vs. identification depth

#### `--auto-aff`
**Description:** Automatically assigns threads to CPU cores/NUMA nodes optimally.
**Type:** Boolean flag
**Example:** `--auto-aff`
**Use when:** Multi-socket systems or complex CPU topologies

#### `--aff [core specification]`
**Description:** Sets CPU affinity for specific thread groups (Enterprise version).
**Type:** String (core specification)
**Example:** `--aff 0-15,32-47`
**Use when:** Manual CPU core assignment needed

#### `--unrelated-runs`
**Description:** Optimizes parameters assuming runs are biologically unrelated.
**Type:** Boolean flag
**Example:** `--unrelated-runs`
**Use when:** Analyzing diverse sample types or parameter optimization datasets

---

### Library-Free & Advanced Features

#### `--ref [filename]`
**Description:** Specifies calibration library for mass/RT/IM alignment.
**Type:** Path to library file
**Example:** `--ref C:\Data\calibration.speclib`
**Use when:** Improving alignment with high-quality reference library

#### `--pre-search`
**Description:** Activates InfinDIA pre-search mode.
**Type:** Boolean flag
**Example:** `--pre-search`
**Use when:** Ultra-deep proteome coverage with library-free search

#### `--pre-select [N]`
**Description:** Limits InfinDIA pre-search results to top N precursors.
**Type:** Integer
**Example:** `--pre-select 1000`
**Use when:** Controlling InfinDIA search depth

#### `--pre-select-force`
**Description:** Forces InfinDIA to select exactly specified number of precursors.
**Type:** Boolean flag
**Example:** `--pre-select-force`
**Use when:** Strict control over InfinDIA output size

#### `--mbr`
**Description:** Enables match-between-runs to improve identifications.
**Type:** Boolean flag
**Example:** `--mbr`
**Use when:** Similar samples where chromatography is reproducible

#### `--generate-spectral-library`
**Description:** Creates empirical DIA-based library during analysis.
**Type:** Boolean flag
**Example:** `--generate-spectral-library`
**Use when:** Building project-specific empirical libraries

#### `--reannotate`
**Description:** Updates protein information for library precursors using FASTA database.
**Type:** Boolean flag
**Example:** `--reannotate`
**Use when:** Library has outdated protein annotations

#### `--reuse-quant-files`
**Description:** Reuses pre-calculated .quant files from previous runs.
**Type:** Boolean flag
**Example:** `--reuse-quant-files`
**Use when:** Fast reanalysis with different downstream parameters

---

### plexDIA (Multiplexing)

#### `--channels [specification]`
**Description:** Declares mass shifts for multiplexed channels.
**Type:** String (format: "ModName,ChannelName,AminoAcids,MassShifts")
**Example:** `--channels "TMT,TMT126,K,229.162932"`
**Use when:** Analyzing multiplexed samples (SILAC, TMT, etc.)

#### `--channel-run-norm`
**Description:** Normalizes quantities across channels for pulsed SILAC/turnover experiments.
**Type:** Boolean flag
**Example:** `--channel-run-norm`
**Use when:** Pulsed SILAC or protein turnover experiments

#### `--channel-spec-norm`
**Description:** Normalizes quantities across channels for independent multiplexed samples.
**Type:** Boolean flag
**Example:** `--channel-spec-norm`
**Use when:** Standard multiplexed sample comparisons

#### `--decoy-channel [specification]`
**Description:** Specifies custom decoy channel for channel confidence estimation.
**Type:** String
**Example:** `--decoy-channel "Decoy,D,K,0.0"`
**Use when:** Custom decoy strategies for multiplexed data

---

### Miscellaneous

#### `--cfg [filename]`
**Description:** Reads commands from configuration file.
**Type:** Path to config file
**Example:** `--cfg C:\Config\diann_config.txt`
**Use when:** Complex parameter sets stored in files

#### `--regex [pattern] [replacement]`
**Description:** Uses regular expression matching to modify file paths in pipelines.
**Type:** Two strings (pattern and replacement)
**Example:** `--regex "old_path" "new_path"`
**Use when:** Batch path modifications

#### `--ignore-case`
**Description:** Makes regex pattern matching case-insensitive.
**Type:** Boolean flag
**Example:** `--ignore-case`
**Use when:** Used with --regex for case-insensitive matching

#### `--dda`
**Description:** Enables beta-stage Data-Dependent Acquisition analysis mode (DIA-NN 2.3+).
**Type:** Boolean flag
**Example:** `--dda`
**Use when:** Analyzing DDA data (experimental feature)

#### `--cont-quant-exclude`
**Description:** Excludes identified contaminants from quantification.
**Type:** Boolean flag
**Example:** `--cont-quant-exclude`
**Use when:** Using contaminant database and want to exclude them from quant

#### `--cross-run-norm`
**Description:** Applies cross-run normalization for quantity calculations.
**Type:** Boolean flag
**Example:** `--cross-run-norm`
**Use when:** Additional normalization across runs needed

#### `--lib [filename]`
**Description:** Specifies input spectral library.
**Type:** Path to library (.parquet, .tsv, .csv, .xls, .txt, .speclib)
**Example:** `--lib C:\Data\library.speclib`
**Use when:** Library-based search (usually handled by LIBRARY_FILE parameter)

#### `--fasta [filename]`
**Description:** Specifies FASTA sequence database.
**Type:** Path to FASTA file
**Example:** `--fasta C:\Data\uniprot.fasta`
**Use when:** Library-free search (usually handled by FASTA_FILE parameter)

#### `--fasta-digest`
**Description:** Activates in silico digestion of FASTA database.
**Type:** Boolean flag
**Example:** `--fasta-digest`
**Use when:** Generating predicted library from FASTA

---

## Real-World Usage Examples

### Example 1: High-Speed Processing for Large Cohorts
```python
DIANN_EXTRA_ARGS = "--speed Fast --unrelated-runs --threads 32"
```
**Scenario:** Processing 100+ samples from diverse tissue types
**Effect:** Faster processing, optimized for sample diversity

### Example 2: Deep Proteome Coverage with MBR
```python
DIANN_EXTRA_ARGS = "--mbr --matrices --mass-acc 12.0 --ms1-accuracy 8.0"
```
**Scenario:** Analyzing replicate samples with good chromatography reproducibility
**Effect:** Increased identifications via match-between-runs, generates matrix outputs

### Example 3: PTM Analysis with Peptidoform Confidence
```python
DIANN_EXTRA_ARGS = "--peptidoforms --site-ms1-quant --export-quant"
```
**Scenario:** Phosphoproteomics or other PTM studies
**Effect:** Better confidence for modified peptides, MS1-based site quantification

### Example 4: Quality Control and Method Development
```python
DIANN_EXTRA_ARGS = "--report-decoys --export-quant --xic 20"
```
**Scenario:** Method validation and troubleshooting
**Effect:** Access to decoy scores, raw data, wider extraction windows

### Example 5: Instrument-Optimized Search (Orbitrap Astral)
```python
DIANN_EXTRA_ARGS = "--mass-acc 10.0 --ms1-accuracy 4.0 --scan-window 10"
```
**Scenario:** Data from Orbitrap Astral with specific acquisition method
**Effect:** Instrument-specific mass accuracy and cycle optimization

### Example 6: Library Generation and Reannotation
```python
DIANN_EXTRA_ARGS = "--generate-spectral-library --reannotate --full-unimod"
```
**Scenario:** Building project-specific library with latest annotations
**Effect:** Creates empirical library with updated protein info and comprehensive mods

---

## Tips & Best Practices

### General Guidelines

1. **Start Simple:** Begin with default settings and add flags incrementally as needed
2. **Check Logs:** DIA-NN logs show the exact command used - verify your flags are applied
3. **Instrument-Specific:** Mass accuracy flags should match your instrument capabilities
4. **Flag Order:** Generally doesn't matter, but last value wins for duplicate flags
5. **Quote Complex Values:** Use quotes for flags with spaces: `--speed "Optimal results"`

### Common Pitfalls

- **Over-specifying parameters:** Let DIA-NN auto-optimize when possible (mass accuracy defaults to 0)
- **Conflicting flags:** Some flags are mutually exclusive (check DIA-NN docs)
- **Path issues:** Use absolute paths or ensure relative paths are correct
- **Boolean flags:** Don't add values to boolean flags (wrong: `--matrices true`, correct: `--matrices`)

### Performance Optimization

- **CPU Usage:** For systems with >16 cores, use physical core count for `--threads`
- **Speed Modes:** "Fast" mode typically gives 95%+ of identifications in 50% of time
- **MBR Consideration:** Adds processing time but can increase IDs by 10-30%
- **Auto-affinity:** Use `--auto-aff` on multi-socket systems for better performance

### Quality Control

- **Always save logs:** Pipeline automatically saves DIA-NN logs to `logs/` folder
- **Use `--report-decoys`** for initial runs to validate FDR control
- **Check `--matrices` output** against pipeline-generated matrices for consistency

### Advanced Usage

- **Combine with explicit parameters:** Explicit config parameters are set first, `DIANN_EXTRA_ARGS` can override
- **Parameter inheritance:** Some flags affect multiple analysis stages (e.g., `--mass-acc` affects search and quantification)
- **Version compatibility:** Some flags are version-specific (e.g., `--tune-fr` requires DIA-NN 2.3+)

### When to Use Free-Form vs. Explicit Parameters

**Use explicit parameters (when available) for:**
- Core settings used in every analysis
- Parameters that need validation
- Settings frequently changed between runs

**Use `DIANN_EXTRA_ARGS` for:**
- Experimental or advanced features
- One-off parameter tests
- DIA-NN version-specific features
- Complex parameter combinations

---

## Additional Resources

- **Official Documentation:** https://github.com/vdemichev/DiaNN
- **DIA-NN Website:** https://vdemichev.github.io/DiaNN/
- **Issue Tracker:** https://github.com/vdemichev/DiaNN/issues
- **Discussions:** https://github.com/vdemichev/DiaNN/discussions

---

## Version History

- **2025-10-31:** Initial comprehensive reference for DIA-NN 2.2+

---

**Note:** This reference is based on DIA-NN 2.2+ documentation. Always consult the official DIA-NN documentation for the most up-to-date information and version-specific features.
