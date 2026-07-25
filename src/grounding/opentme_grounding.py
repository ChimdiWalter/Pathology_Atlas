"""OpenTME cell density correlation analysis for biological grounding."""

from __future__ import annotations

import re
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

try:
    from huggingface_hub import hf_hub_download

    _HAS_HF_HUB = True
except ImportError:
    _HAS_HF_HUB = False


# ---------------------------------------------------------------------------
# TCGA barcode utilities
# ---------------------------------------------------------------------------

_TCGA_RE = re.compile(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})")


def extract_tcga_patient_id(raw_id: str) -> str | None:
    """Extract the 12-character TCGA patient barcode from a full barcode.

    The canonical format is ``TCGA-XX-XXXX`` (project-TSS-participant).

    Parameters
    ----------
    raw_id : str
        Full TCGA barcode or slide identifier.

    Returns
    -------
    str or None
        12-character patient barcode, or ``None`` if no match is found.
    """
    m = _TCGA_RE.search(str(raw_id))
    return m.group(1) if m else None


# ---------------------------------------------------------------------------
# OpenTME dataset loading
# ---------------------------------------------------------------------------

_OPENTME_REPO = "Aignostics/OpenTME"
_OPENTME_PATH = "data/breast_cancer/tme_features_breast_cancer_RUO.csv"


def load_opentme() -> tuple[pd.DataFrame, list[str]]:
    """Download breast cancer TME features from the OpenTME dataset.

    Uses ``huggingface_hub.hf_hub_download`` to fetch the CSV from
    ``Aignostics/OpenTME``.

    Returns
    -------
    df : pd.DataFrame
        TME feature table with a ``patient_id`` column extracted from
        the TCGA barcodes in the index / first column.
    numeric_cols : list[str]
        Names of numeric feature columns.

    Raises
    ------
    ImportError
        If ``huggingface_hub`` is not installed.
    """
    if not _HAS_HF_HUB:
        raise ImportError(
            "huggingface_hub is required to download the OpenTME dataset. "
            "Install it with: pip install huggingface_hub"
        )

    local_path = hf_hub_download(
        repo_id=_OPENTME_REPO,
        filename=_OPENTME_PATH,
        repo_type="dataset",
    )

    df = pd.read_csv(local_path)

    # Extract patient ID from the first column that looks like a TCGA barcode
    id_col = df.columns[0]
    df["patient_id"] = df[id_col].apply(extract_tcga_patient_id)

    # Identify numeric feature columns (exclude the original ID and patient_id)
    numeric_cols = [
        c
        for c in df.select_dtypes(include=[np.number]).columns
        if c not in {id_col, "patient_id"}
    ]

    return df, list(numeric_cols)


# ---------------------------------------------------------------------------
# Correlation analysis
# ---------------------------------------------------------------------------


def compute_tme_correlations(
    atlas_df: pd.DataFrame,
    tme_df: pd.DataFrame,
    tme_features: list[str],
    atlas_coord_cols: list[str],
) -> list[dict]:
    """Spearman correlations between atlas coordinates and TME features.

    The two DataFrames are merged on ``patient_id``. For each pair of
    (atlas coordinate, TME feature), the Spearman correlation is computed
    only when *n >= 10* and both columns have non-zero variance.

    Parameters
    ----------
    atlas_df : pd.DataFrame
        Must contain ``patient_id`` and the columns in *atlas_coord_cols*.
    tme_df : pd.DataFrame
        Must contain ``patient_id`` and the columns in *tme_features*.
    tme_features : list[str]
        TME feature column names to correlate.
    atlas_coord_cols : list[str]
        Atlas coordinate column names (e.g. PCA components).

    Returns
    -------
    list[dict]
        Each dict contains ``atlas_coord``, ``tme_feature``, ``rho``,
        ``p_value``, and ``n``.
    """
    merged = pd.merge(atlas_df, tme_df, on="patient_id", how="inner")

    results: list[dict] = []
    for acol in atlas_coord_cols:
        if acol not in merged.columns:
            continue
        for tcol in tme_features:
            if tcol not in merged.columns:
                continue

            pair = merged[[acol, tcol]].dropna()
            n = len(pair)
            if n < 10:
                continue

            a_vals = pair[acol].values
            t_vals = pair[tcol].values

            # Require non-zero variance in both columns
            if np.std(a_vals) == 0 or np.std(t_vals) == 0:
                continue

            rho, pval = spearmanr(a_vals, t_vals)
            results.append(
                {
                    "atlas_coord": acol,
                    "tme_feature": tcol,
                    "rho": float(rho),
                    "p_value": float(pval),
                    "n": int(n),
                }
            )

    return results


def apply_fdr(
    results: list[dict],
    alpha: float = 0.05,
) -> list[dict]:
    """Apply Benjamini-Hochberg FDR correction to correlation results.

    Adds ``q_value`` and ``fdr_significant`` keys to each result dict
    (modified in place and returned).

    Parameters
    ----------
    results : list[dict]
        Each dict must contain a ``p_value`` key.
    alpha : float
        FDR threshold.

    Returns
    -------
    list[dict]
        The same list, augmented with ``q_value`` and ``fdr_significant``.
    """
    if not results:
        return results

    m = len(results)
    p_values = np.array([r["p_value"] for r in results])

    # Rank p-values (1-based, ties use the maximum rank for conservatism)
    sorted_indices = np.argsort(p_values)
    ranks = np.empty_like(sorted_indices)
    ranks[sorted_indices] = np.arange(1, m + 1)

    # Benjamini-Hochberg adjusted p-values
    q_values = np.minimum(1.0, p_values * m / ranks)

    # Enforce monotonicity: walk from largest rank down
    sorted_q = q_values[sorted_indices]
    for i in range(m - 2, -1, -1):
        sorted_q[i] = min(sorted_q[i], sorted_q[i + 1])
    q_values[sorted_indices] = sorted_q

    for r, q in zip(results, q_values):
        r["q_value"] = float(q)
        r["fdr_significant"] = bool(q < alpha)

    return results


# ---------------------------------------------------------------------------
# Feature categorisation
# ---------------------------------------------------------------------------

_CATEGORY_KEYWORDS: dict[str, list[str]] = {
    "density": ["density"],
    "percentage": ["percentage", "percent", "fraction", "ratio"],
    "lymphocyte": ["lymphocyte", "lymph", "cd3", "cd4", "cd8", "t_cell", "b_cell"],
    "inflammatory": ["inflammatory", "inflamm", "immune", "macrophage", "neutrophil"],
    "proliferative": ["prolif", "ki67", "mitot", "cycling"],
}


def identify_feature_categories(
    numeric_cols: list[str],
) -> dict[str, list[str]]:
    """Categorise TME feature names by biological keyword matching.

    Categories: ``density``, ``percentage``, ``lymphocyte``,
    ``inflammatory``, ``proliferative``.

    Parameters
    ----------
    numeric_cols : list[str]
        TME feature column names.

    Returns
    -------
    dict[str, list[str]]
        Mapping from category name to the list of matching column names.
    """
    categories: dict[str, list[str]] = {cat: [] for cat in _CATEGORY_KEYWORDS}

    for col in numeric_cols:
        col_lower = col.lower()
        for cat, keywords in _CATEGORY_KEYWORDS.items():
            if any(kw in col_lower for kw in keywords):
                categories[cat].append(col)

    return categories


# ---------------------------------------------------------------------------
# Pre-registered hypothesis testing
# ---------------------------------------------------------------------------


def test_preregistered_hypotheses(
    merged_df: pd.DataFrame,
    atlas_coord_cols: list[str],
) -> list[dict]:
    """Test four pre-registered hypotheses linking atlas geometry to TME.

    Hypotheses
    ----------
    H1 (lymphocyte): Atlas coordinates correlate with lymphocyte features.
    H2 (inflammatory): Atlas coordinates correlate with inflammatory features.
    H3 (proliferative): Atlas coordinates correlate with proliferative features.
    H4 (percentage): Atlas coordinates correlate with cell-type percentage features.

    For each hypothesis the relevant TME feature columns are identified by
    keyword matching, correlations are computed, and FDR correction is applied.

    Parameters
    ----------
    merged_df : pd.DataFrame
        DataFrame already merged on ``patient_id``, containing both atlas
        coordinate columns and TME feature columns.
    atlas_coord_cols : list[str]
        Atlas coordinate column names.

    Returns
    -------
    list[dict]
        One dict per hypothesis with keys: ``hypothesis``, ``category``,
        ``n_features``, ``n_significant``, ``results`` (list of per-pair
        dicts), ``fraction_significant``.
    """
    # Identify all numeric columns that are not atlas coordinates
    numeric_cols = [
        c
        for c in merged_df.select_dtypes(include=[np.number]).columns
        if c not in set(atlas_coord_cols) and c != "patient_id"
    ]

    categories = identify_feature_categories(numeric_cols)

    hypotheses = [
        ("H1", "lymphocyte"),
        ("H2", "inflammatory"),
        ("H3", "proliferative"),
        ("H4", "percentage"),
    ]

    hypothesis_results: list[dict] = []

    for h_name, category in hypotheses:
        features = categories.get(category, [])
        if not features:
            hypothesis_results.append(
                {
                    "hypothesis": h_name,
                    "category": category,
                    "n_features": 0,
                    "n_significant": 0,
                    "results": [],
                    "fraction_significant": 0.0,
                }
            )
            continue

        # Build minimal DataFrames for the correlation function
        tme_cols = [c for c in features if c in merged_df.columns]
        corr_results = compute_tme_correlations(
            atlas_df=merged_df[["patient_id"] + atlas_coord_cols],
            tme_df=merged_df[["patient_id"] + tme_cols],
            tme_features=tme_cols,
            atlas_coord_cols=atlas_coord_cols,
        )

        corr_results = apply_fdr(corr_results)
        n_sig = sum(1 for r in corr_results if r.get("fdr_significant", False))

        hypothesis_results.append(
            {
                "hypothesis": h_name,
                "category": category,
                "n_features": len(tme_cols),
                "n_significant": n_sig,
                "results": corr_results,
                "fraction_significant": (
                    n_sig / len(corr_results) if corr_results else 0.0
                ),
            }
        )

    return hypothesis_results
