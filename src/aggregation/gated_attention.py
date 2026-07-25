"""Norm-based gated attention pooling (ABMIL-style)."""
from __future__ import annotations

import numpy as np


def attention_pool(
    tile_embeddings: np.ndarray, temperature: float = 1.0
) -> np.ndarray:
    """Attention-weighted pooling using L2 norms as gates.

    Attention weights are computed as
    ``softmax(||h_i|| / mean_norm / temperature)``, so higher-norm tiles
    receive proportionally more weight.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)
    temperature : float
        Scaling temperature; lower values sharpen the distribution.

    Returns
    -------
    np.ndarray, shape (embed_dim,)
    """
    norms = np.linalg.norm(tile_embeddings, axis=1)  # (n_tiles,)
    mean_norm = norms.mean() + 1e-12
    logits = norms / mean_norm / temperature

    # Numerically stable softmax
    logits = logits - logits.max()
    weights = np.exp(logits)
    weights = weights / weights.sum()  # (n_tiles,)

    return weights @ tile_embeddings  # (embed_dim,)
