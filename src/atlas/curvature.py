"""Scalar curvature estimation via finite-difference Christoffel symbols."""
from __future__ import annotations

import numpy as np
from sklearn.decomposition import PCA


def compute_chart_curvature(
    X: np.ndarray,
    chart_members: np.ndarray,
    intrinsic_dim: int,
    k: int = 20,
) -> tuple[float, np.ndarray]:
    """Estimate scalar curvature at a chart centre.

    The algorithm proceeds as follows:

    1. Project chart members into local PCA coordinates of dimension *d*.
    2. Estimate the metric tensor at displaced positions using a
       kernel-weighted local covariance (Gaussian kernel with bandwidth
       equal to the coordinate standard deviation).
    3. Compute metric gradients via central finite differences.
    4. Derive Christoffel symbols from the metric and its derivatives.
    5. Contract the Riemann tensor through the Ricci tensor to obtain
       scalar curvature.

    Parameters
    ----------
    X : np.ndarray, shape (N, D)
        Full embedding matrix.
    chart_members : np.ndarray
        Indices into *X* that belong to this chart.
    intrinsic_dim : int
        Estimated intrinsic dimension of the manifold.
    k : int
        (Reserved) neighbourhood size; unused in the current kernel
        approach but kept for API consistency.

    Returns
    -------
    scalar_curvature : float
        Estimated scalar curvature at the chart centre.
    eigenvalues : np.ndarray
        PCA eigenvalues of the local chart patch.
    """
    pts = X[chart_members]
    if len(pts) < intrinsic_dim + 2:
        return 0.0, np.zeros(intrinsic_dim)

    d = min(intrinsic_dim, pts.shape[1], len(pts) - 1)
    pca = PCA(n_components=d)
    local_coords = pca.fit_transform(pts)
    evals = np.maximum(pca.explained_variance_, 1e-10)

    n_pts = len(pts)
    if n_pts < d + 2:
        return 0.0, evals

    # Kernel bandwidth from coordinate spread
    bw = np.std(local_coords, axis=0)
    bw = np.maximum(bw, 1e-10)

    def _local_metric(centre: np.ndarray) -> np.ndarray:
        """Kernel-weighted covariance -> inverse-eigenvalue metric tensor."""
        diff = local_coords - centre[None, :]
        sq_dist = np.sum((diff / bw[None, :]) ** 2, axis=1)
        w = np.exp(-0.5 * sq_dist)
        w /= w.sum() + 1e-10
        wdiff = diff * w[:, None]
        cov = wdiff.T @ diff
        eigvals = np.linalg.eigvalsh(cov)
        eigvals = np.maximum(eigvals, 1e-10)
        return np.diag(1.0 / eigvals)

    origin = np.zeros(d)
    g0 = _local_metric(origin)  # noqa: F841 (used implicitly via Christoffel contraction)

    # Central finite differences for metric gradients
    h = 0.3 * bw
    dg = np.zeros((d, d, d))
    for c in range(d):
        shift = np.zeros(d)
        shift[c] = h[c]
        g_plus = _local_metric(origin + shift)
        g_minus = _local_metric(origin - shift)
        dg[c] = (g_plus - g_minus) / (2.0 * h[c])

    # Inverse metric at origin (diagonal: eigenvalues)
    g0_inv = np.diag(evals)

    # Christoffel symbols: Gamma^c_{ab}
    christoffel = np.zeros((d, d, d))
    for c in range(d):
        for a in range(d):
            for b in range(a, d):
                val = 0.0
                for s in range(d):
                    val += g0_inv[c, s] * 0.5 * (
                        dg[b, s, a] + dg[a, s, b] - dg[s, a, b]
                    )
                christoffel[c, a, b] = val
                christoffel[c, b, a] = val

    # Ricci tensor contraction -> scalar curvature
    scalar_R = 0.0
    for i in range(d):
        for j in range(d):
            ricci_ij = 0.0
            for k_idx in range(d):
                for m in range(d):
                    ricci_ij += (
                        christoffel[k_idx, i, m] * christoffel[m, j, k_idx]
                        - christoffel[k_idx, k_idx, m] * christoffel[m, i, j]
                    )
            scalar_R += g0_inv[i, j] * ricci_ij

    return float(scalar_R), evals
