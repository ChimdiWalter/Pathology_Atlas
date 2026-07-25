"""Graph-based attention pooling with spatial or feature-space k-NN."""
from __future__ import annotations

import numpy as np
from scipy.spatial.distance import cdist


def graph_attention_pool(
    tile_embeddings: np.ndarray, k: int = 8, n_hops: int = 2
) -> np.ndarray:
    """k-NN graph in feature space with Laplacian smoothing and attention pooling.

    1. Build a k-NN graph using cosine distance on the tile embeddings.
    2. Perform *n_hops* rounds of Laplacian smoothing:
       ``h_i = 0.5 * h_i + 0.5 * mean(neighbours of i)``.
    3. Aggregate with norm-based attention weights (softmax over L2 norms).

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)
    k : int
        Number of nearest neighbours.
    n_hops : int
        Number of message-passing rounds.

    Returns
    -------
    np.ndarray, shape (embed_dim,)
    """
    h = tile_embeddings.copy()
    n_tiles = h.shape[0]
    k_eff = min(k, n_tiles - 1)

    if k_eff < 1:
        return h.mean(axis=0)

    # k-NN in feature (cosine) space
    dists = cdist(h, h, metric="cosine")  # (n_tiles, n_tiles)
    # Exclude self (diagonal) by setting to large value
    np.fill_diagonal(dists, np.inf)
    neighbours = np.argsort(dists, axis=1)[:, :k_eff]  # (n_tiles, k_eff)

    # Laplacian smoothing
    for _ in range(n_hops):
        neighbour_means = h[neighbours].mean(axis=1)  # (n_tiles, embed_dim)
        h = 0.5 * h + 0.5 * neighbour_means

    # Norm-based attention pooling
    norms = np.linalg.norm(h, axis=1)
    mean_norm = norms.mean() + 1e-12
    logits = norms / mean_norm
    logits = logits - logits.max()
    weights = np.exp(logits)
    weights = weights / weights.sum()

    return weights @ h  # (embed_dim,)


def graph_spatial_pool(
    tile_embeddings: np.ndarray,
    tile_coords: np.ndarray,
    k: int = 8,
    n_rounds: int = 2,
) -> np.ndarray:
    """k-NN graph on physical coordinates with Laplacian smoothing, then mean pool.

    1. Build a k-NN graph using Euclidean distance on *tile_coords*.
    2. Perform *n_rounds* of Laplacian smoothing:
       ``h_i = 0.5 * h_i + 0.5 * mean(neighbours of i)``.
    3. L2-normalise each smoothed embedding.
    4. Return the mean-pooled result.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)
    tile_coords : np.ndarray, shape (n_tiles, 2)
    k : int
        Number of spatial nearest neighbours.
    n_rounds : int
        Number of message-passing rounds.

    Returns
    -------
    np.ndarray, shape (embed_dim,)
    """
    h = tile_embeddings.copy()
    n_tiles = h.shape[0]
    k_eff = min(k, n_tiles - 1)

    if k_eff < 1:
        return h.mean(axis=0)

    # k-NN on physical coordinates
    dists = cdist(tile_coords, tile_coords, metric="euclidean")
    np.fill_diagonal(dists, np.inf)
    neighbours = np.argsort(dists, axis=1)[:, :k_eff]

    # Laplacian smoothing
    for _ in range(n_rounds):
        neighbour_means = h[neighbours].mean(axis=1)
        h = 0.5 * h + 0.5 * neighbour_means

    # L2-normalise
    row_norms = np.linalg.norm(h, axis=1, keepdims=True) + 1e-12
    h = h / row_norms

    return h.mean(axis=0)  # (embed_dim,)
