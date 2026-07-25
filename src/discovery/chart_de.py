"""Chart-level differential expression and driver enrichment statistics."""
from __future__ import annotations

from typing import Sequence

import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact


def chart_differential_expression(
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    labels: np.ndarray,
    pval_thresh: float = 0.05,
) -> np.ndarray:
    """Mann-Whitney U of chart members vs non-members for each gene.

    For every chart (unique label) and every gene, a two-sided
    Mann-Whitney U test is performed.  The per-gene *minimum* p-value
    across all charts is returned.

    Parameters
    ----------
    X_expr : np.ndarray
        Expression matrix, shape (n_samples, n_genes).
    gene_names : sequence of str
        Gene identifiers matching columns of *X_expr*.
    labels : np.ndarray
        1-D array of integer cluster labels (length n_samples).
    pval_thresh : float
        Not used for filtering here; reserved for caller convenience.

    Returns
    -------
    np.ndarray
        1-D array of length n_genes with the minimum p-value per gene.
    """
    unique_labels = np.unique(labels)
    n_genes = X_expr.shape[1]
    min_pvals = np.ones(n_genes, dtype=np.float64)

    for lab in unique_labels:
        in_mask = labels == lab
        out_mask = ~in_mask

        if in_mask.sum() < 2 or out_mask.sum() < 2:
            continue

        for j in range(n_genes):
            vals_in = X_expr[in_mask, j]
            vals_out = X_expr[out_mask, j]

            try:
                _, pval = mannwhitneyu(vals_in, vals_out, alternative="two-sided")
            except ValueError:
                # All values identical -- skip
                continue

            if pval < min_pvals[j]:
                min_pvals[j] = pval

    return min_pvals


def driver_rank_percentiles(
    gene_names: Sequence[str],
    combined_pvals: np.ndarray,
    fdr_pvals: np.ndarray,
    fdr_reject: np.ndarray,
    driver_genes: Sequence[str],
) -> list[dict]:
    """Rank all genes by combined p-value; report rank/percentile for drivers.

    Parameters
    ----------
    gene_names : sequence of str
        Full gene list.
    combined_pvals : np.ndarray
        Combined p-value per gene (e.g. from Fisher's method).
    fdr_pvals : np.ndarray
        FDR-corrected p-values.
    fdr_reject : np.ndarray
        Boolean array indicating FDR significance.
    driver_genes : sequence of str
        Gene names of interest.

    Returns
    -------
    list[dict]
        One dict per driver gene with keys: gene, rank, n_genes, percentile,
        combined_p, fdr_q, fdr_significant, in_gene_list.
    """
    n_genes = len(gene_names)
    sorted_indices = np.argsort(combined_pvals)
    rank_of = np.empty(n_genes, dtype=int)
    rank_of[sorted_indices] = np.arange(1, n_genes + 1)

    gene_to_idx = {g: i for i, g in enumerate(gene_names)}

    results: list[dict] = []
    for gene in driver_genes:
        idx = gene_to_idx.get(gene)
        if idx is None:
            results.append(
                {
                    "gene": gene,
                    "rank": None,
                    "n_genes": n_genes,
                    "percentile": None,
                    "combined_p": None,
                    "fdr_q": None,
                    "fdr_significant": False,
                    "in_gene_list": False,
                }
            )
            continue

        percentile = 100.0 * (1.0 - rank_of[idx] / n_genes)
        results.append(
            {
                "gene": gene,
                "rank": int(rank_of[idx]),
                "n_genes": n_genes,
                "percentile": float(percentile),
                "combined_p": float(combined_pvals[idx]),
                "fdr_q": float(fdr_pvals[idx]),
                "fdr_significant": bool(fdr_reject[idx]),
                "in_gene_list": True,
            }
        )

    return results


def random_panel_comparison(
    gene_names: Sequence[str],
    fdr_reject: np.ndarray,
    driver_genes: Sequence[str],
    n_perm: int = 10_000,
) -> dict:
    """Permutation test for driver-gene enrichment among FDR-significant genes.

    Asks: how often does a random panel of ``len(driver_genes)`` genes recover
    as many (or more) FDR-significant hits as the actual driver set?

    Parameters
    ----------
    gene_names : sequence of str
        Full gene list.
    fdr_reject : np.ndarray
        Boolean array indicating FDR significance (length n_genes).
    driver_genes : sequence of str
        Gene names in the driver panel.
    n_perm : int
        Number of random permutations.

    Returns
    -------
    dict
        observed_recovery, expected, permutation_p_value, and Fisher exact
        test results (odds_ratio, fisher_p).
    """
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    n_genes = len(gene_names)
    panel_size = len(driver_genes)

    # Observed recovery
    driver_indices = [gene_to_idx[g] for g in driver_genes if g in gene_to_idx]
    observed = int(np.sum(fdr_reject[driver_indices]))

    # Permutation
    rng = np.random.default_rng(42)
    count_ge = 0
    perm_totals = np.zeros(n_perm, dtype=int)
    for i in range(n_perm):
        sample_idx = rng.choice(n_genes, size=panel_size, replace=False)
        hits = int(np.sum(fdr_reject[sample_idx]))
        perm_totals[i] = hits
        if hits >= observed:
            count_ge += 1

    expected = float(np.mean(perm_totals))
    perm_pval = (count_ge + 1) / (n_perm + 1)  # conservative estimator

    # Fisher exact test (2x2 contingency table)
    n_sig = int(np.sum(fdr_reject))
    n_nonsig = n_genes - n_sig
    n_driver_sig = observed
    n_driver_nonsig = len(driver_indices) - n_driver_sig
    n_other_sig = n_sig - n_driver_sig
    n_other_nonsig = n_nonsig - n_driver_nonsig

    table = np.array(
        [[n_driver_sig, n_driver_nonsig], [n_other_sig, n_other_nonsig]]
    )
    odds_ratio, fisher_p = fisher_exact(table, alternative="greater")

    return {
        "observed_recovery": observed,
        "expected": expected,
        "permutation_p_value": float(perm_pval),
        "odds_ratio": float(odds_ratio),
        "fisher_p": float(fisher_p),
    }
