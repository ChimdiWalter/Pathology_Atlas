"""Spearman correlation of gene expression along geodesic paths."""
from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy.stats import spearmanr


def path_monotonic_genes(
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    chart_member_lists: list[np.ndarray],
    rho_thresh: float = 0.7,
    max_genes: int = 100,
) -> list[dict]:
    """Find genes with monotonic expression along a sequence of charts.

    For each gene the per-chart mean expression is computed, then Spearman
    correlation of these means against chart position (0, 1, 2, ...) is
    evaluated.

    Parameters
    ----------
    X_expr : np.ndarray
        Expression matrix, shape (n_samples, n_genes).
    gene_names : sequence of str
        Gene identifiers matching columns of *X_expr*.
    chart_member_lists : list[np.ndarray]
        Ordered list of index arrays, one per chart along the path.
    rho_thresh : float
        Minimum |rho| to retain a gene.
    max_genes : int
        Cap on number of returned genes.

    Returns
    -------
    list[dict]
        Sorted by descending |rho|.  Keys: gene, spearman_rho, pval,
        direction, values.
    """
    n_charts = len(chart_member_lists)
    if n_charts < 3:
        return []

    positions = np.arange(n_charts, dtype=np.float64)
    results: list[dict] = []

    for j, gene in enumerate(gene_names):
        chart_means = np.array(
            [float(np.mean(X_expr[members, j])) for members in chart_member_lists],
            dtype=np.float64,
        )

        rho, pval = spearmanr(positions, chart_means)

        if np.isnan(rho):
            continue

        if abs(rho) >= rho_thresh and pval < 0.05:
            direction = "increasing" if rho > 0 else "decreasing"
            results.append(
                {
                    "gene": gene,
                    "spearman_rho": float(rho),
                    "pval": float(pval),
                    "direction": direction,
                    "values": chart_means.tolist(),
                }
            )

    results.sort(key=lambda d: abs(d["spearman_rho"]), reverse=True)
    return results[:max_genes]
