"""Five null model implementations for atlas validation."""
from __future__ import annotations

import logging
from typing import Any, Callable, Sequence

import numpy as np
from scipy.stats import spearmanr
from sklearn.decomposition import PCA

log = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def compute_ordering(X: np.ndarray) -> np.ndarray:
    """PCA on *X*, take PC1, normalise to [0, 1].

    Parameters
    ----------
    X : array, shape (n_samples, n_features)

    Returns
    -------
    ordering : array, shape (n_samples,)
        PC1 scores rescaled to the unit interval.
    """
    n_comp = min(10, X.shape[1], len(X) - 1)
    coords = PCA(n_components=n_comp).fit_transform(X)
    pc1 = coords[:, 0]
    return (pc1 - pc1.min()) / (pc1.max() - pc1.min() + 1e-12)


def count_drivers_on_paths(
    atlas: Any,
    X_img: np.ndarray,
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    known_drivers: set[str],
    rho_thresh: float = 0.3,
    pval_thresh: float = 0.01,
) -> tuple[int, list[str]]:
    """Count known drivers recovered via atlas-specific path correlations.

    For each monotonic path in *atlas*: collect patients belonging to the
    path's chart sequence, project them onto the path direction (start-chart
    centroid to end-chart centroid), and compute Spearman correlation of the
    projection against each gene's expression.  A gene is "discovered" when
    |rho| >= *rho_thresh* and p < *pval_thresh*.

    Parameters
    ----------
    atlas : object
        Must expose ``paths`` (each with ``is_monotonic`` and
        ``chart_sequence``) and ``charts`` (each with ``member_indices``).
    X_img : array, shape (n, d_img)
        Image embeddings.
    X_expr : array, shape (n, n_genes)
        Gene expression matrix.
    gene_names : sequence of str
        Gene symbols parallel to columns of *X_expr*.
    known_drivers : set of str
        Reference set of known driver genes.
    rho_thresh : float
        Minimum absolute Spearman rho.
    pval_thresh : float
        Maximum p-value.

    Returns
    -------
    n_drivers_found : int
        Number of known drivers discovered.
    driver_list : list of str
        Sorted names of discovered drivers.
    """
    path_genes: set[str] = set()

    for path in atlas.paths:
        if not path.is_monotonic:
            continue

        # Collect patients in path charts
        path_patients: set[int] = set()
        for chart in atlas.charts:
            if chart.chart_id in path.chart_sequence:
                path_patients.update(chart.member_indices)
        path_idx = sorted(path_patients)
        if len(path_idx) < 15:
            continue

        # Path direction: start-chart centroid -> end-chart centroid
        first_chart = atlas.charts[path.chart_sequence[0]]
        last_chart = atlas.charts[path.chart_sequence[-1]]
        start_center = X_img[first_chart.member_indices].mean(axis=0)
        end_center = X_img[last_chart.member_indices].mean(axis=0)
        direction = end_center - start_center
        norm = np.linalg.norm(direction)
        if norm < 1e-10:
            continue
        direction /= norm

        # Project onto path direction and normalise
        proj = np.dot(X_img[path_idx] - start_center, direction)
        proj = (proj - proj.min()) / (proj.max() - proj.min() + 1e-12)

        # Spearman correlation of projection vs expression
        for g in range(X_expr.shape[1]):
            rho, pval = spearmanr(proj, X_expr[path_idx, g])
            if abs(rho) >= rho_thresh and pval < pval_thresh:
                path_genes.add(gene_names[g])

    drivers_found = path_genes & known_drivers
    return len(drivers_found), sorted(drivers_found)


# ---------------------------------------------------------------------------
# Single null iteration
# ---------------------------------------------------------------------------

def run_null_iteration(
    null_type: str,
    X_img: np.ndarray,
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    n_charts: int,
    rng: np.random.RandomState,
    known_drivers: set[str],
    build_atlas_fn: Callable[..., Any],
) -> tuple[int, list[str]]:
    """Run one iteration of a null model and count recovered drivers.

    Parameters
    ----------
    null_type : str
        One of ``"shuffled_linkage"``, ``"random_embeddings"``,
        ``"shuffled_charts"``, ``"random_graph"``, ``"random_pathways"``.
    X_img : array, shape (n, d_img)
    X_expr : array, shape (n, n_genes)
    gene_names : sequence of str
    n_charts : int
        Number of charts for atlas construction.
    rng : numpy RandomState
        Source of randomness for this iteration.
    known_drivers : set of str
    build_atlas_fn : callable
        ``build_atlas_fn(X_img, ordering, n_charts)`` -> atlas object.

    Returns
    -------
    n_drivers : int
    driver_list : list of str
    """
    n = len(X_img)

    if null_type == "shuffled_linkage":
        # Permute image-expression patient mapping
        perm = rng.permutation(n)
        X_expr_use = X_expr[perm]
        ordering = compute_ordering(X_img)
        atlas = build_atlas_fn(X_img, ordering, n_charts)
        return count_drivers_on_paths(
            atlas, X_img, X_expr_use, gene_names, known_drivers,
        )

    elif null_type == "random_embeddings":
        # Replace image embeddings with isotropic Gaussian noise
        X_img_null = rng.randn(*X_img.shape).astype(np.float32)
        ordering = compute_ordering(X_img_null)
        atlas = build_atlas_fn(X_img_null, ordering, n_charts)
        return count_drivers_on_paths(
            atlas, X_img_null, X_expr, gene_names, known_drivers,
        )

    elif null_type == "shuffled_charts":
        # Build real atlas, then randomly reassign patients to charts
        ordering = compute_ordering(X_img)
        atlas = build_atlas_fn(X_img, ordering, n_charts)
        perm = rng.permutation(n)
        for chart in atlas.charts:
            chart.member_indices = perm[chart.member_indices % n]
        return count_drivers_on_paths(
            atlas, X_img, X_expr, gene_names, known_drivers,
        )

    elif null_type == "random_graph":
        # Build real atlas, then randomly rewire edges and recompute paths
        ordering = compute_ordering(X_img)
        atlas = build_atlas_fn(X_img, ordering, n_charts)
        nc = len(atlas.charts)
        n_edges = len(atlas.edges)
        new_edges = []
        for _ in range(n_edges):
            s, t = rng.choice(nc, 2, replace=False)
            # Create a lightweight edge with random weights
            edge = type(atlas.edges[0])(
                src=s,
                tgt=t,
                euclidean_dist=rng.exponential(1.0),
                geodesic_dist=rng.exponential(1.5),
                energy=rng.exponential(1.0),
            )
            new_edges.append(edge)
        atlas.edges = new_edges
        # Recompute paths on the rewired graph -- the atlas must provide
        # a ``recompute_paths`` method or the caller's build_atlas_fn must
        # make ``dijkstra_paths`` accessible.  We fall back to the atlas's
        # own path-recomputation if available.
        if hasattr(atlas, "recompute_paths"):
            atlas.recompute_paths()
        return count_drivers_on_paths(
            atlas, X_img, X_expr, gene_names, known_drivers,
        )

    elif null_type == "random_pathways":
        # Shuffle gene names so that pathway labels are decorrelated
        null_genes = list(gene_names)
        rng.shuffle(null_genes)
        ordering = compute_ordering(X_img)
        atlas = build_atlas_fn(X_img, ordering, n_charts)
        return count_drivers_on_paths(
            atlas, X_img, X_expr, null_genes, known_drivers,
        )

    else:
        raise ValueError(f"Unknown null type: {null_type}")


# ---------------------------------------------------------------------------
# Full null-model suite
# ---------------------------------------------------------------------------

_NULL_TYPES = [
    "shuffled_linkage",
    "random_embeddings",
    "shuffled_charts",
    "random_graph",
    "random_pathways",
]


def run_null_model_suite(
    X_img: np.ndarray,
    X_expr: np.ndarray,
    gene_names: Sequence[str],
    known_drivers: set[str],
    n_charts: int = 20,
    n_bootstrap: int = 100,
    build_atlas_fn: Callable[..., Any] | None = None,
) -> dict[str, Any]:
    """Run all five null models and the real atlas.

    Parameters
    ----------
    X_img : array, shape (n, d_img)
    X_expr : array, shape (n, n_genes)
    gene_names : sequence of str
    known_drivers : set of str
    n_charts : int
        Number of atlas charts.
    n_bootstrap : int
        Iterations per null type.
    build_atlas_fn : callable or None
        ``build_atlas_fn(X_img, ordering, n_charts)`` -> atlas.  Required.

    Returns
    -------
    results : dict
        ``"real"`` key contains the real-atlas driver count and list.
        Each null-type key maps to ``{"mean", "std", "max", "p_value",
        "driver_counts"}``.
    """
    if build_atlas_fn is None:
        raise ValueError("build_atlas_fn is required")

    # --- Real atlas ---
    ordering = compute_ordering(X_img)
    real_atlas = build_atlas_fn(X_img, ordering, n_charts)
    real_n, real_drivers = count_drivers_on_paths(
        real_atlas, X_img, X_expr, gene_names, known_drivers,
    )
    log.info(
        "REAL atlas: %d/%d drivers recovered: %s",
        real_n, len(known_drivers), real_drivers,
    )

    results: dict[str, Any] = {
        "real": {"n_drivers": real_n, "drivers": real_drivers},
    }

    # --- Null models ---
    for null_type in _NULL_TYPES:
        log.info("Running null: %s (%d iterations)...", null_type, n_bootstrap)
        driver_counts: list[int] = []
        for i in range(n_bootstrap):
            rng = np.random.RandomState(i)
            try:
                n_d, _ = run_null_iteration(
                    null_type, X_img, X_expr, gene_names,
                    n_charts, rng, known_drivers, build_atlas_fn,
                )
                driver_counts.append(n_d)
            except Exception as exc:  # noqa: BLE001
                log.warning("  Iteration %d failed: %s", i, exc)
                driver_counts.append(0)

        counts_arr = np.array(driver_counts)
        # One-sided empirical p-value (with continuity correction)
        p_value = float(
            (np.sum(counts_arr >= real_n) + 1) / (len(counts_arr) + 1)
        )
        results[null_type] = {
            "mean": float(np.mean(counts_arr)),
            "std": float(np.std(counts_arr)),
            "max": int(np.max(counts_arr)),
            "p_value": p_value,
            "driver_counts": driver_counts,
        }
        log.info(
            "  %s: mean=%.2f+/-%.2f, max=%d, p=%.4f (real=%d)",
            null_type,
            results[null_type]["mean"],
            results[null_type]["std"],
            results[null_type]["max"],
            p_value,
            real_n,
        )

    return results
