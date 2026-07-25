"""Mann-Whitney U differential expression between adjacent atlas charts."""
from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy.stats import ranksums


def transition_de(
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    members_a: np.ndarray,
    members_b: np.ndarray,
    pval_thresh: float = 0.05,
    lfc_thresh: float = 0.5,
    max_genes: int = 50,
) -> list[dict]:
    """Wilcoxon rank-sum DE between two sample sets.

    Parameters
    ----------
    X_expr : np.ndarray
        Expression matrix, shape (n_samples, n_genes).
    gene_names : sequence of str
        Gene identifiers matching columns of *X_expr*.
    members_a, members_b : np.ndarray
        Integer index arrays for the two groups.
    pval_thresh : float
        Maximum raw p-value to retain a gene.
    lfc_thresh : float
        Minimum absolute log2 fold-change to retain a gene.
    max_genes : int
        Cap on number of returned genes.

    Returns
    -------
    list[dict]
        Sorted by ascending p-value.  Keys: gene, pval, log2fc, mean_a,
        mean_b.
    """
    pseudocount = 1e-6
    results: list[dict] = []

    for j, gene in enumerate(gene_names):
        vals_a = X_expr[members_a, j].astype(np.float64)
        vals_b = X_expr[members_b, j].astype(np.float64)

        # Skip genes with near-zero variance in both groups
        if np.var(vals_a) < 1e-12 and np.var(vals_b) < 1e-12:
            continue

        stat, pval = ranksums(vals_a, vals_b)

        mean_a = float(np.mean(vals_a))
        mean_b = float(np.mean(vals_b))
        log2fc = float(np.log2((mean_b + pseudocount) / (mean_a + pseudocount)))

        if pval <= pval_thresh and abs(log2fc) >= lfc_thresh:
            results.append(
                {
                    "gene": gene,
                    "pval": float(pval),
                    "log2fc": log2fc,
                    "mean_a": mean_a,
                    "mean_b": mean_b,
                }
            )

    results.sort(key=lambda d: d["pval"])
    return results[:max_genes]
