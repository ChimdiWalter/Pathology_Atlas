"""Internal split validation with k-fold cross-validation."""
from __future__ import annotations

import logging
from typing import Any, Callable, Sequence

import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.model_selection import KFold

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def assign_test_to_charts(
    X_img_test: np.ndarray,
    X_img_train: np.ndarray,
    charts: Sequence[Any],
) -> np.ndarray:
    """Assign held-out patients to the nearest training chart centroid.

    Parameters
    ----------
    X_img_test : array, shape (n_test, d)
        Image embeddings for test patients.
    X_img_train : array, shape (n_train, d)
        Image embeddings for training patients.
    charts : sequence
        Training atlas charts, each with a ``member_indices`` attribute
        referencing rows of *X_img_train*.

    Returns
    -------
    assignments : array of int, shape (n_test,)
        Chart index for each test patient (index into *charts*).
    """
    centroids = np.array(
        [X_img_train[ch.member_indices].mean(axis=0) for ch in charts]
    )
    dists = cdist(X_img_test, centroids)
    return np.argmin(dists, axis=1).astype(int)


def count_drivers_on_heldout(
    charts: Sequence[Any],
    paths: Sequence[Any],
    X_img_train: np.ndarray,
    X_img_test: np.ndarray,
    X_expr_test: np.ndarray,
    gene_names: Sequence[str],
    known_drivers: set[str],
    rho_thresh: float = 0.3,
    pval_thresh: float = 0.01,
) -> dict[str, Any]:
    """Count drivers using training atlas structure on held-out patients.

    Two discovery modes are applied:

    1. **Path-based** -- for each monotonic path in the training atlas,
       test patients assigned to a path chart are projected onto the path
       direction (computed from training centroids).  Spearman correlation
       of projection vs held-out expression identifies path-associated genes.

    2. **Ordering-based** -- PCA of the held-out image embeddings; Spearman
       correlation of each of the first three PC axes vs held-out expression.

    Parameters
    ----------
    charts : sequence
        Training atlas charts.
    paths : sequence
        Training atlas paths (each with ``is_monotonic``, ``chart_sequence``).
    X_img_train : array, shape (n_train, d)
    X_img_test : array, shape (n_test, d)
    X_expr_test : array, shape (n_test, n_genes)
    gene_names : sequence of str
    known_drivers : set of str
    rho_thresh, pval_thresh : float
        Significance thresholds for the path-based discovery.

    Returns
    -------
    result : dict
        Keys: ``n_path_genes``, ``n_path_drivers``, ``path_drivers``,
        ``n_ordering_genes``, ``n_ordering_drivers``, ``ordering_drivers``,
        ``n_total_drivers``, ``all_drivers``.
    """
    # Assign test patients to training charts
    test_assignments = assign_test_to_charts(X_img_test, X_img_train, charts)

    # ---- Path-based gene discovery on held-out data ----
    path_genes: set[str] = set()
    for path in paths:
        if not path.is_monotonic:
            continue

        test_in_path = [
            i for i, ch_id in enumerate(test_assignments)
            if ch_id in path.chart_sequence
        ]
        if len(test_in_path) < 10:
            continue

        # Direction from training centroids
        first = charts[path.chart_sequence[0]]
        last = charts[path.chart_sequence[-1]]
        start = X_img_train[first.member_indices].mean(axis=0)
        end = X_img_train[last.member_indices].mean(axis=0)
        direction = end - start
        norm = np.linalg.norm(direction)
        if norm < 1e-10:
            continue
        direction /= norm

        proj = np.dot(X_img_test[test_in_path] - start, direction)
        proj = (proj - proj.min()) / (proj.max() - proj.min() + 1e-12)

        for g in range(X_expr_test.shape[1]):
            rho, pval = spearmanr(proj, X_expr_test[test_in_path, g])
            if abs(rho) >= rho_thresh and pval < pval_thresh:
                path_genes.add(gene_names[g])

    # ---- Ordering-based gene discovery on held-out data ----
    ordering_genes: set[str] = set()
    n_comp = min(10, X_img_test.shape[1], len(X_img_test) - 1)
    coords = PCA(n_components=n_comp).fit_transform(X_img_test)
    for axis_idx in range(min(3, coords.shape[1])):
        vals = coords[:, axis_idx]
        vals = (vals - vals.min()) / (vals.max() - vals.min() + 1e-12)
        for g in range(X_expr_test.shape[1]):
            rho, pval = spearmanr(vals, X_expr_test[:, g])
            if abs(rho) > 0.15 and pval < 0.01:
                ordering_genes.add(gene_names[g])

    path_drivers = path_genes & known_drivers
    ordering_drivers = ordering_genes & known_drivers
    all_drivers = (path_genes | ordering_genes) & known_drivers

    return {
        "n_path_genes": len(path_genes),
        "n_path_drivers": len(path_drivers),
        "path_drivers": sorted(path_drivers),
        "n_ordering_genes": len(ordering_genes),
        "n_ordering_drivers": len(ordering_drivers),
        "ordering_drivers": sorted(ordering_drivers),
        "n_total_drivers": len(all_drivers),
        "all_drivers": sorted(all_drivers),
    }


# ---------------------------------------------------------------------------
# K-fold cross-validation
# ---------------------------------------------------------------------------

def run_cross_validation(
    X_img: np.ndarray,
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    known_drivers: set[str],
    n_folds: int = 5,
    n_charts: int | None = None,
    build_atlas_fn: Callable[..., Any] | None = None,
    seed: int = 42,
) -> dict[str, Any]:
    """K-fold cross-validation: build atlas on train, validate on test.

    Parameters
    ----------
    X_img : array, shape (n, d_img)
    X_expr : array, shape (n, n_genes)
    gene_names : sequence of str
    known_drivers : set of str
    n_folds : int
        Number of folds.
    n_charts : int or None
        Number of atlas charts.  Defaults to ``max(16, min(30, n_train//10))``.
    build_atlas_fn : callable or None
        ``build_atlas_fn(X_img, ordering, n_charts)`` -> atlas with
        ``.charts``, ``.edges``, ``.paths``.  Required.
    seed : int
        Random seed for fold assignment.

    Returns
    -------
    results : dict
        ``"folds"`` contains per-fold results; ``"summary"`` aggregates
        driver counts, per-driver recovery, and majority drivers.
    """
    if build_atlas_fn is None:
        raise ValueError("build_atlas_fn is required")

    n = len(X_img)
    kf = KFold(n_splits=n_folds, shuffle=True, random_state=seed)

    fold_results: list[dict[str, Any]] = []

    for fold, (train_idx, test_idx) in enumerate(kf.split(X_img)):
        log.info(
            "Fold %d/%d: train=%d, test=%d",
            fold + 1, n_folds, len(train_idx), len(test_idx),
        )

        X_img_train = X_img[train_idx]
        X_img_test = X_img[test_idx]
        X_expr_test = X_expr[test_idx]

        nc = n_charts if n_charts is not None else max(16, min(30, len(train_idx) // 10))

        # Build atlas on training data
        from .null_models import compute_ordering

        ordering = compute_ordering(X_img_train)
        atlas = build_atlas_fn(X_img_train, ordering, nc)

        result = count_drivers_on_heldout(
            atlas.charts,
            atlas.paths,
            X_img_train,
            X_img_test,
            X_expr_test,
            gene_names,
            known_drivers,
        )

        result["fold"] = fold
        result["n_train"] = len(train_idx)
        result["n_test"] = len(test_idx)
        result["n_charts"] = nc
        result["n_paths"] = len(atlas.paths)
        result["n_monotonic"] = sum(1 for p in atlas.paths if p.is_monotonic)

        fold_results.append(result)

        log.info(
            "  Path: %d genes, %d drivers: %s",
            result["n_path_genes"],
            result["n_path_drivers"],
            result["path_drivers"],
        )
        log.info(
            "  Ordering: %d genes, %d drivers: %s",
            result["n_ordering_genes"],
            result["n_ordering_drivers"],
            result["ordering_drivers"],
        )
        log.info(
            "  Total: %d drivers: %s",
            result["n_total_drivers"],
            result["all_drivers"],
        )

    # ---- Aggregate summary ----
    mean_path = float(np.mean([r["n_path_drivers"] for r in fold_results]))
    mean_ordering = float(np.mean([r["n_ordering_drivers"] for r in fold_results]))
    mean_total = float(np.mean([r["n_total_drivers"] for r in fold_results]))

    driver_counts: dict[str, int] = {}
    for r in fold_results:
        for d in r["all_drivers"]:
            driver_counts[d] = driver_counts.get(d, 0) + 1

    majority_threshold = n_folds // 2 + 1
    majority_drivers = sorted(
        d for d, c in driver_counts.items() if c >= majority_threshold
    )

    summary = {
        "mean_path_drivers": mean_path,
        "mean_ordering_drivers": mean_ordering,
        "mean_total_drivers": mean_total,
        "driver_recovery_per_fold": driver_counts,
        "majority_drivers": majority_drivers,
    }

    return {
        "n_patients": n,
        "n_folds": n_folds,
        "folds": fold_results,
        "summary": summary,
    }
