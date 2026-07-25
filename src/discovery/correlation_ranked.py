"""Correlation of gene expression with atlas PCA ordering."""
from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy.stats import spearmanr


def compute_ordering(X: np.ndarray, n_comp: int = 10) -> np.ndarray:
    """PCA on embeddings, L2 norm of first 3 PCs, normalized to [0, 1].

    Parameters
    ----------
    X : np.ndarray
        Embedding matrix, shape (n_samples, n_features).
    n_comp : int
        Number of PCA components to compute (only the first 3 are used for
        the ordering norm).

    Returns
    -------
    np.ndarray
        1-D array of length n_samples with values in [0, 1].
    """
    X_centered = X - X.mean(axis=0)

    # Compact SVD -- compute at most n_comp components
    k = min(n_comp, *X_centered.shape)
    U, S, Vt = np.linalg.svd(X_centered, full_matrices=False)

    # Project onto first 3 PCs
    n_use = min(3, k)
    scores = U[:, :n_use] * S[:n_use]

    # L2 norm of the 3-PC scores
    ordering = np.linalg.norm(scores, axis=1)

    # Normalise to [0, 1]
    lo, hi = ordering.min(), ordering.max()
    if hi - lo > 0:
        ordering = (ordering - lo) / (hi - lo)
    else:
        ordering = np.zeros_like(ordering)

    return ordering


def ordering_correlation(
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    ordering: np.ndarray,
    axes: dict[str, np.ndarray] | None = None,
    pval_thresh: float = 0.05,
) -> dict:
    """Spearman correlation of each gene with the atlas ordering.

    When *axes* is provided (a dict mapping axis-name to 1-D value arrays),
    each gene is tested against every axis and the best (lowest) p-value is
    kept.

    Parameters
    ----------
    X_expr : np.ndarray
        Expression matrix, shape (n_samples, n_genes).
    gene_names : sequence of str
        Gene identifiers matching columns of *X_expr*.
    ordering : np.ndarray
        1-D sample ordering from :func:`compute_ordering`.
    axes : dict[str, np.ndarray] or None
        Optional additional orderings to test against.
    pval_thresh : float
        Significance threshold for the per-gene best p-value.

    Returns
    -------
    dict
        ``ordering_pvals`` -- np.ndarray of best p-value per gene.
        ``results`` -- list of per-gene dicts (gene, best_pval, best_axis,
        rho) for genes passing *pval_thresh*.
    """
    all_axes: dict[str, np.ndarray] = {"ordering": ordering}
    if axes is not None:
        all_axes.update(axes)

    n_genes = X_expr.shape[1]
    best_pvals = np.ones(n_genes, dtype=np.float64)
    best_rhos = np.zeros(n_genes, dtype=np.float64)
    best_axis_names: list[str] = [""] * n_genes

    for axis_name, axis_values in all_axes.items():
        for j in range(n_genes):
            rho, pval = spearmanr(X_expr[:, j], axis_values)
            if np.isnan(pval):
                continue
            if pval < best_pvals[j]:
                best_pvals[j] = pval
                best_rhos[j] = float(rho)
                best_axis_names[j] = axis_name

    gene_results: list[dict] = []
    for j, gene in enumerate(gene_names):
        if best_pvals[j] <= pval_thresh:
            gene_results.append(
                {
                    "gene": gene,
                    "best_pval": float(best_pvals[j]),
                    "best_axis": best_axis_names[j],
                    "rho": float(best_rhos[j]),
                }
            )

    gene_results.sort(key=lambda d: d["best_pval"])

    return {
        "ordering_pvals": best_pvals,
        "results": gene_results,
    }
