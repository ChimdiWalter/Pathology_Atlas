"""Bootstrap C-index, Cox proportional hazards, and Kaplan-Meier analysis."""
from __future__ import annotations

import logging
from typing import Any, Sequence

import numpy as np
import pandas as pd

try:
    from lifelines import CoxPHFitter, KaplanMeierFitter
    from lifelines.statistics import logrank_test

    _HAS_LIFELINES = True
except ImportError:  # pragma: no cover
    _HAS_LIFELINES = False

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Cox model fitting
# ---------------------------------------------------------------------------

def fit_cox_model(
    df: pd.DataFrame,
    covariates: Sequence[str],
    duration_col: str,
    event_col: str,
    penalizer: float = 0.01,
) -> Any | None:
    """Fit a Cox proportional-hazards model via *lifelines*.

    Parameters
    ----------
    df : DataFrame
        Must contain *duration_col*, *event_col*, and all *covariates*.
    covariates : sequence of str
        Column names to include as predictors.
    duration_col : str
        Name of the time-to-event column.
    event_col : str
        Name of the binary event indicator column.
    penalizer : float
        L2 regularisation strength for :class:`CoxPHFitter`.

    Returns
    -------
    cph : CoxPHFitter or None
        Fitted model, or ``None`` when there are too few events (<5) or
        too few samples (<20).
    """
    if not _HAS_LIFELINES:
        raise ImportError("lifelines is required for survival analysis")

    cols = [duration_col, event_col] + list(covariates)
    df_model = df[cols].dropna()
    if df_model[event_col].sum() < 5 or len(df_model) < 20:
        return None
    try:
        cph = CoxPHFitter(penalizer=penalizer)
        cph.fit(df_model, duration_col=duration_col, event_col=event_col)
        return cph
    except Exception:  # noqa: BLE001
        return None


# ---------------------------------------------------------------------------
# Bootstrap C-index
# ---------------------------------------------------------------------------

def bootstrap_c_index(
    df: pd.DataFrame,
    covariates: Sequence[str],
    duration_col: str,
    event_col: str,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[float | None, float | None, float | None]:
    """Bootstrap resampling of the concordance index.

    Draws *n_boot* samples with replacement, fits a Cox model on each, and
    collects the concordance index.

    Parameters
    ----------
    df : DataFrame
    covariates : sequence of str
    duration_col, event_col : str
    n_boot : int
        Number of bootstrap iterations.
    seed : int
        Random seed for reproducibility.

    Returns
    -------
    median : float or None
    ci_lower : float or None
        2.5th percentile.
    ci_upper : float or None
        97.5th percentile.

    If no successful fits are obtained, returns ``(None, None, None)``.
    """
    rng = np.random.RandomState(seed)
    c_indices: list[float] = []

    for _ in range(n_boot):
        idx = rng.choice(len(df), size=len(df), replace=True)
        boot_df = df.iloc[idx].reset_index(drop=True)
        cph = fit_cox_model(boot_df, covariates, duration_col, event_col)
        if cph is not None:
            c_indices.append(cph.concordance_index_)

    if not c_indices:
        return None, None, None

    arr = np.array(c_indices)
    return (
        float(np.median(arr)),
        float(np.percentile(arr, 2.5)),
        float(np.percentile(arr, 97.5)),
    )


# ---------------------------------------------------------------------------
# Multi-model survival analysis
# ---------------------------------------------------------------------------

def run_survival_analysis(
    df: pd.DataFrame,
    model_specs: dict[str, list[str]],
    duration_col: str = "os_months",
    event_col: str = "os_event",
) -> dict[str, dict[str, Any]]:
    """Fit multiple Cox models and report summary statistics.

    Parameters
    ----------
    df : DataFrame
    model_specs : dict
        Mapping of model name to list of covariate column names.
    duration_col, event_col : str

    Returns
    -------
    results : dict
        ``model_name`` -> ``{"c_index", "log_likelihood", ...}``.
        For models containing a ``"pc1"`` covariate the dict also includes
        ``atlas_hr``, ``atlas_p``, and ``atlas_hr_ci``.
    """
    results: dict[str, dict[str, Any]] = {}

    for model_name, covariates in model_specs.items():
        cph = fit_cox_model(df, covariates, duration_col, event_col)
        if cph is None:
            results[model_name] = {"error": "failed"}
            continue

        model_res: dict[str, Any] = {
            "c_index": float(cph.concordance_index_),
            "log_likelihood": float(cph.log_likelihood_),
        }

        summary = cph.summary
        if "pc1" in covariates and "pc1" in summary.index:
            coef = summary.loc["pc1", "coef"]
            se = summary.loc["pc1", "se(coef)"]
            model_res["atlas_hr"] = float(np.exp(coef))
            model_res["atlas_p"] = float(summary.loc["pc1", "p"])
            model_res["atlas_hr_ci"] = [
                float(np.exp(coef - 1.96 * se)),
                float(np.exp(coef + 1.96 * se)),
            ]

        results[model_name] = model_res

    return results


# ---------------------------------------------------------------------------
# Kaplan-Meier log-rank test
# ---------------------------------------------------------------------------

def km_logrank_test(
    df: pd.DataFrame,
    group_col: str,
    duration_col: str,
    event_col: str,
) -> float | None:
    """Kaplan-Meier log-rank test between two groups.

    The two groups are defined by the unique values in *group_col* (e.g.
    atlas tertile labels ``"low"`` vs ``"high"``).  If more than two groups
    are present, only the first and last (alphabetically) are compared.

    Parameters
    ----------
    df : DataFrame
    group_col : str
        Column with categorical group labels.
    duration_col, event_col : str

    Returns
    -------
    p_value : float or None
        Log-rank p-value, or ``None`` if the test could not be performed.
    """
    if not _HAS_LIFELINES:
        raise ImportError("lifelines is required for log-rank test")

    groups = sorted(df[group_col].dropna().unique())
    if len(groups) < 2:
        return None

    g_low = df[df[group_col] == groups[0]]
    g_high = df[df[group_col] == groups[-1]]

    try:
        lr = logrank_test(
            g_low[duration_col],
            g_high[duration_col],
            g_low[event_col],
            g_high[event_col],
        )
        return float(lr.p_value)
    except Exception:  # noqa: BLE001
        return None
