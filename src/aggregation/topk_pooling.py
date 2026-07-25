"""Top-k variance or norm-based tile selection with mean pooling."""
from __future__ import annotations

import numpy as np


def topk_variance_pool(
    tile_embeddings: np.ndarray, k: int = 50
) -> np.ndarray:
    """Select top-k tiles by L2 norm, then mean pool.

    L2 norm serves as a proxy for tile informativeness. If the number of
    tiles is at most *k*, all tiles are mean-pooled directly.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)
    k : int
        Number of tiles to retain.

    Returns
    -------
    np.ndarray, shape (embed_dim,)
    """
    n_tiles = tile_embeddings.shape[0]
    if n_tiles <= k:
        return tile_embeddings.mean(axis=0)

    norms = np.linalg.norm(tile_embeddings, axis=1)  # (n_tiles,)
    topk_idx = np.argpartition(norms, -k)[-k:]
    return tile_embeddings[topk_idx].mean(axis=0)
