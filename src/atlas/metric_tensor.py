"""Local Riemannian metric estimation and geodesic graph construction."""
from __future__ import annotations

import numpy as np
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


def estimate_intrinsic_dim(X: np.ndarray, k: int = 10) -> int:
    """Levina-Bickel MLE for intrinsic dimension.

    Uses k-NN distances and a log-ratio formula to compute local dimension
    estimates at each point, then returns ``max(ceil(median), 5)``.

    Parameters
    ----------
    X : np.ndarray, shape (N, D)
        Data matrix.
    k : int
        Number of nearest neighbours to use.

    Returns
    -------
    int
        Estimated intrinsic dimension (at least 5).
    """
    N = len(X)
    k = min(k, N - 1)
    nn = NearestNeighbors(n_neighbors=k + 1).fit(X)
    dists, _ = nn.kneighbors(X)
    dists = dists[:, 1:]  # drop self-distance

    local_dims: list[float] = []
    for i in range(N):
        r = dists[i]
        r = r[r > 1e-12]
        if len(r) < 3:
            continue
        r_k = r[-1]
        log_ratios = np.log(r_k / r[:-1])
        if log_ratios.sum() > 0:
            d_hat = len(log_ratios) / log_ratios.sum()
            local_dims.append(d_hat)

    if not local_dims:
        return 5
    return max(int(np.ceil(np.median(local_dims))), 5)


def compute_local_metric(X: np.ndarray, k: int = 20) -> list[np.ndarray]:
    """Compute inverse-eigenvalue metric tensor at each point.

    For every sample, PCA is fitted on its *k* nearest neighbours.  The
    metric tensor is the diagonal matrix of inverse explained variances,
    encoding how much the manifold stretches along each local principal
    direction.

    Parameters
    ----------
    X : np.ndarray, shape (N, D)
        Data matrix.
    k : int
        Neighbourhood size.

    Returns
    -------
    list[np.ndarray]
        One (d, d) diagonal metric tensor per sample, where *d* is the
        estimated intrinsic dimension capped at the ambient dimension.
    """
    N = len(X)
    k_eff = min(k, N - 1)
    nn = NearestNeighbors(n_neighbors=k_eff + 1).fit(X)
    _, indices = nn.kneighbors(X)

    d = min(estimate_intrinsic_dim(X), X.shape[1])

    metrics: list[np.ndarray] = []
    for i in range(N):
        nbrs = X[indices[i, 1:]]
        n_comp = min(d, len(nbrs) - 1, nbrs.shape[1])
        pca = PCA(n_components=n_comp)
        pca.fit(nbrs)
        evals = np.maximum(pca.explained_variance_, 1e-10)
        g = np.diag(1.0 / evals)
        metrics.append(g)

    return metrics


def compute_geodesic_graph(
    X: np.ndarray,
    metrics: list[np.ndarray],
    k: int = 20,
) -> dict[int, list[tuple[int, float]]]:
    """Build a metric-weighted k-NN graph.

    Each edge weight is the Riemannian distance computed as

        d_R(i,j) = sqrt( delta^T  G_avg  delta )

    where ``delta`` is the coordinate difference truncated to intrinsic
    dimension and ``G_avg`` is the average of the two endpoint metrics.

    Parameters
    ----------
    X : np.ndarray, shape (N, D)
        Data matrix.
    metrics : list[np.ndarray]
        Per-point metric tensors from :func:`compute_local_metric`.
    k : int
        Neighbourhood size.

    Returns
    -------
    dict[int, list[tuple[int, float]]]
        Adjacency mapping: node -> list of (neighbour, Riemannian distance).
    """
    N = len(X)
    k_eff = min(k, N - 1)
    nn = NearestNeighbors(n_neighbors=k_eff + 1).fit(X)
    _, indices = nn.kneighbors(X)

    d = metrics[0].shape[0]
    adj: dict[int, list[tuple[int, float]]] = {i: [] for i in range(N)}

    for i in range(N):
        for j_pos in range(1, k_eff + 1):
            j = indices[i, j_pos]
            diff = X[j, :d] - X[i, :d] if X.shape[1] >= d else X[j] - X[i]
            diff = diff[:d]
            g_avg = 0.5 * (metrics[i] + metrics[j])
            riem_dist = float(np.sqrt(max(diff @ g_avg @ diff, 0)))
            adj[i].append((j, riem_dist))
            adj[j].append((i, riem_dist))

    return adj
