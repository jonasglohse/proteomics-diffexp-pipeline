"""
pipeline_core — shared library for proteomics data analysis notebooks.
"""
__version__ = "5.1.0"

# Convenience re-exports for common usage
from .loading import load_quantification_data, match_metadata_to_runs, _validate_design
from .utils import safe_log2, normalize_matrix, left_censored_impute
# stats imports deferred to avoid rpy2 initialization at package import time.
# Use: from pipeline_core.stats import perform_differential_analysis
