"""CPTAC molecular replication and OpenTME correlation analysis."""
from __future__ import annotations

import logging
import re
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# TCGA barcode extraction
# ---------------------------------------------------------------------------

_TCGA_BARCODE_RE = re.compile(r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})")


def extract_tcga_patient_id(raw_id: str) -> str | None:
    """Extract the 12-character TCGA patient barcode from a full barcode.

    Parameters
    ----------
    raw_id : str
        A full TCGA barcode such as ``"TCGA-A1-A0SB-01A-11R-A144-07"``.

    Returns
    -------
    patient_id : str or None
        The 12-character prefix (e.g. ``"TCGA-A1-A0SB"``), or ``None``
        if the pattern is not found.
    """
    m = _TCGA_BARCODE_RE.search(str(raw_id))
    return m.group(1) if m else None


# ---------------------------------------------------------------------------
# Spearman correlations between atlas coordinates and TME features
# ---------------------------------------------------------------------------

def compute_correlations(
    atlas_df: pd.DataFrame,
    tme_df: pd.DataFrame,
    tme_features: Sequence[str],
    atlas_coord_cols: Sequence[str],
) -> list[dict[str, Any]]:
    """Spearman correlations between atlas coordinates and TME features.

    The two DataFrames are joined on their index (which should represent
    matched patient identifiers).  Only patients present in both frames
    are included.

    Parameters
    ----------
    atlas_df : DataFrame
        Must contain the columns listed in *atlas_coord_cols*.
    tme_df : DataFrame
        Must contain the columns listed in *tme_features*.
    tme_features : sequence of str
        TME feature column names to test.
    atlas_coord_cols : sequence of str
        Atlas coordinate column names (e.g. ``["pc1", "pc2"]``).

    Returns
    -------
    results : list of dict
        Each dict contains ``atlas_coord``, ``tme_feature``, ``rho``,
        ``p_value``, and ``n`` (number of non-NaN pairs).
    """
    merged = atlas_df.join(tme_df, how="inner")
    results: list[dict[str, Any]] = []

    for coord_col in atlas_coord_cols:
        if coord_col not in merged.columns:
            continue
        for feat in tme_features:
            if feat not in merged.columns:
                continue
            valid = merged[[coord_col, feat]].dropna()
            n = len(valid)
            if n < 10:
                continue
            rho, pval = spearmanr(valid[coord_col], valid[feat])
            if np.isnan(rho):
                continue
            results.append({
                "atlas_coord": coord_col,
                "tme_feature": feat,
                "rho": float(rho),
                "p_value": float(pval),
                "n": n,
            })

    return results


# ---------------------------------------------------------------------------
# FDR correction
# ---------------------------------------------------------------------------

def apply_fdr(
    results: list[dict[str, Any]],
    alpha: float = 0.05,
) -> list[dict[str, Any]]:
    """Apply Benjamini-Hochberg FDR correction to correlation results.

    Modifies each dict in *results* in place, adding ``q_value`` and
    ``fdr_significant`` fields.

    Parameters
    ----------
    results : list of dict
        Each dict must contain a ``"p_value"`` key.
    alpha : float
        FDR significance threshold.

    Returns
    -------
    results : list of dict
        The same list, updated in place with ``q_value`` and
        ``fdr_significant``.
    """
    if not results:
        return results

    pvals = np.array([r["p_value"] for r in results])
    reject, qvals, _, _ = multipletests(pvals, alpha=alpha, method="fdr_bh")

    for r, q, sig in zip(results, qvals, reject):
        r["q_value"] = float(q)
        r["fdr_significant"] = bool(sig)

    return results


# ---------------------------------------------------------------------------
# TME feature categorisation
# ---------------------------------------------------------------------------

_CATEGORY_KEYWORDS: dict[str, list[str]] = {
    "density": ["density", "count", "cells_per"],
    "percentage": ["percentage", "pct", "fraction", "ratio", "proportion"],
    "lymphocyte": ["lymphocyte", "cd8", "cd4", "t_cell", "b_cell", "nk_cell",
                   "tcell", "bcell", "nkcell", "lymph"],
    "inflammatory": ["inflammatory", "macrophage", "monocyte", "neutrophil",
                     "myeloid", "immune", "inflam"],
    "proliferative": ["proliferat", "mki67", "ki67", "mitotic", "cycling",
                      "cell_cycle", "s_phase", "g2m"],
}


def identify_feature_categories(
    numeric_cols: Sequence[str],
) -> dict[str, list[str]]:
    """Categorise TME feature column names into biological groups.

    Categories: density, percentage, lymphocyte, inflammatory, proliferative.
    A column may appear in more than one category.

    Parameters
    ----------
    numeric_cols : sequence of str
        TME feature column names.

    Returns
    -------
    categories : dict
        Mapping of category name to list of matching column names.
    """
    categories: dict[str, list[str]] = {cat: [] for cat in _CATEGORY_KEYWORDS}

    for col in numeric_cols:
        col_lower = col.lower()
        for category, keywords in _CATEGORY_KEYWORDS.items():
            if any(kw in col_lower for kw in keywords):
                categories[category].append(col)

    return categories


# ---------------------------------------------------------------------------
# Pre-registered hypothesis tests
# ---------------------------------------------------------------------------

def preregistered_hypotheses(
    merged_df: pd.DataFrame,
    atlas_coord_cols: Sequence[str],
) -> list[dict[str, Any]]:
    """Test four pre-registered hypotheses against the merged atlas-TME data.

    The hypotheses test whether atlas coordinates correlate with specific
    TME feature categories:

    - **H1** (lymphocyte): atlas coordinates correlate with lymphocyte
      density/infiltration markers.
    - **H2** (inflammatory): atlas coordinates correlate with inflammatory
      cell markers.
    - **H3** (proliferative): atlas coordinates correlate with
      proliferation markers.
    - **H4** (percentage): atlas coordinates correlate with cell-type
      percentage/composition features.

    Parameters
    ----------
    merged_df : DataFrame
        Joined atlas + TME data.  Must contain columns named in
        *atlas_coord_cols* and TME feature columns.
    atlas_coord_cols : sequence of str
        Atlas coordinate column names.

    Returns
    -------
    hypothesis_results : list of dict
        One dict per hypothesis, containing ``hypothesis``, ``category``,
        ``n_features_tested``, ``n_significant``, ``significant_features``,
        ``best_rho``, ``best_feature``, and ``supported`` (bool).
    """
    # Identify TME feature columns (everything that is numeric and not an
    # atlas coordinate).
    atlas_set = set(atlas_coord_cols)
    numeric_cols = [
        c for c in merged_df.select_dtypes(include=[np.number]).columns
        if c not in atlas_set
    ]

    categories = identify_feature_categories(numeric_cols)

    hypothesis_defs = [
        ("H1", "lymphocyte", "Atlas coordinates correlate with lymphocyte markers"),
        ("H2", "inflammatory", "Atlas coordinates correlate with inflammatory markers"),
        ("H3", "proliferative", "Atlas coordinates correlate with proliferation markers"),
        ("H4", "percentage", "Atlas coordinates correlate with cell-type percentages"),
    ]

    hypothesis_results: list[dict[str, Any]] = []

    for h_id, category, description in hypothesis_defs:
        cat_features = categories.get(category, [])
        if not cat_features:
            hypothesis_results.append({
                "hypothesis": h_id,
                "description": description,
                "category": category,
                "n_features_tested": 0,
                "n_significant": 0,
                "significant_features": [],
                "best_rho": None,
                "best_feature": None,
                "supported": False,
            })
            continue

        # Compute correlations for this category
        corr_results = compute_correlations(
            merged_df[list(atlas_coord_cols)],
            merged_df[cat_features],
            cat_features,
            atlas_coord_cols,
        )
        corr_results = apply_fdr(corr_results)

        sig_results = [r for r in corr_results if r.get("fdr_significant", False)]
        sig_features = sorted({r["tme_feature"] for r in sig_results})

        # Best absolute correlation
        best_rho = None
        best_feature = None
        if corr_results:
            best = max(corr_results, key=lambda r: abs(r["rho"]))
            best_rho = best["rho"]
            best_feature = best["tme_feature"]

        hypothesis_results.append({
            "hypothesis": h_id,
            "description": description,
            "category": category,
            "n_features_tested": len(cat_features),
            "n_significant": len(sig_features),
            "significant_features": sig_features,
            "best_rho": best_rho,
            "best_feature": best_feature,
            "supported": len(sig_features) > 0,
        })

        log.info(
            "%s (%s): %d/%d features significant (best rho=%.3f, %s) -> %s",
            h_id,
            category,
            len(sig_features),
            len(cat_features),
            best_rho if best_rho is not None else 0.0,
            best_feature or "N/A",
            "SUPPORTED" if sig_features else "NOT SUPPORTED",
        )

    return hypothesis_results
