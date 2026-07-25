"""Statistical validation: null models, survival analysis, and replication."""
from __future__ import annotations

from .null_models import run_null_model_suite
from .bootstrap_survival import bootstrap_c_index, fit_cox_model
from .split_validation import run_cross_validation
from .cptac_replication import compute_correlations, apply_fdr

__all__ = [
    "run_null_model_suite",
    "bootstrap_c_index",
    "fit_cox_model",
    "run_cross_validation",
    "compute_correlations",
    "apply_fdr",
]
