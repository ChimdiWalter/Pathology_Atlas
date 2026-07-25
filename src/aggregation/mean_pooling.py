"""Mean pooling and coordinate-aware pooling for tile embeddings."""
from __future__ import annotations

import numpy as np


def mean_pool(tile_embeddings: np.ndarray) -> np.ndarray:
    """Simple mean over tile embeddings.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)

    Returns
    -------
    np.ndarray, shape (embed_dim,)
    """
    return tile_embeddings.mean(axis=0)


def sinusoidal_pos_encoding_2d(
    coords: np.ndarray, pos_dim: int = 32
) -> np.ndarray:
    """2D sinusoidal positional encoding.

    Parameters
    ----------
    coords : np.ndarray, shape (n_tiles, 2)
        Tile coordinates normalised to [0, 1].
    pos_dim : int
        Total positional-encoding dimensionality (must be divisible by 4).

    Returns
    -------
    np.ndarray, shape (n_tiles, pos_dim)
    """
    if pos_dim % 4 != 0:
        raise ValueError("pos_dim must be divisible by 4")

    n_freq = pos_dim // 4
    freqs = np.array([2.0 ** i * np.pi for i in range(n_freq)])  # (n_freq,)

    x = coords[:, 0:1]  # (n_tiles, 1)
    y = coords[:, 1:2]  # (n_tiles, 1)

    enc = np.concatenate(
        [
            np.sin(x * freqs),  # (n_tiles, n_freq)
            np.cos(x * freqs),
            np.sin(y * freqs),
            np.cos(y * freqs),
        ],
        axis=1,
    )
    return enc


def coordinate_aware_pool(
    tile_embeddings: np.ndarray,
    tile_coords: np.ndarray,
    pos_dim: int = 32,
) -> np.ndarray:
    """Concatenate embeddings with sinusoidal PE, then mean pool.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)
    tile_coords : np.ndarray, shape (n_tiles, 2)
        Normalised spatial coordinates in [0, 1].
    pos_dim : int
        Positional-encoding dimensionality.

    Returns
    -------
    np.ndarray, shape (embed_dim + pos_dim,)
    """
    pe = sinusoidal_pos_encoding_2d(tile_coords, pos_dim=pos_dim)
    combined = np.concatenate([tile_embeddings, pe], axis=1)
    return combined.mean(axis=0)


def synthetic_coordinates(n_tiles: int, seed: int = 0) -> np.ndarray:
    """Grid coordinates as fallback when real spatial coords are unavailable.

    Produces a roughly square grid normalised to [0, 1] with small jitter.

    Parameters
    ----------
    n_tiles : int
    seed : int

    Returns
    -------
    np.ndarray, shape (n_tiles, 2)
    """
    rng = np.random.default_rng(seed)
    side = int(np.ceil(np.sqrt(n_tiles)))
    xs, ys = np.meshgrid(np.arange(side), np.arange(side))
    grid = np.stack([xs.ravel(), ys.ravel()], axis=1)[:n_tiles].astype(float)
    # Normalise to [0, 1]
    if side > 1:
        grid /= side - 1
    else:
        grid[:] = 0.5
    # Small jitter
    grid += rng.uniform(-0.01, 0.01, size=grid.shape)
    grid = np.clip(grid, 0.0, 1.0)
    return grid


def aggregate_tiles(
    tile_embeddings: np.ndarray,
    method: str,
    tile_coords: np.ndarray | None = None,
    **kwargs,
) -> np.ndarray:
    """Dispatch to the requested aggregation method.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, embed_dim)
    method : str
        One of ``"mean_pool"``, ``"attention_pool"``, ``"graph_attention"``,
        ``"graph_spatial"``, ``"topk_variance"``.
    tile_coords : np.ndarray or None, shape (n_tiles, 2)
        Spatial coordinates. Synthetic coordinates are generated when a
        coordinate-dependent method is requested but *tile_coords* is None.
    **kwargs
        Forwarded to the underlying pooling function (e.g. *pos_dim*,
        *k_graph*, *n_rounds*, *topk*, *temperature*).

    Returns
    -------
    np.ndarray
    """
    # Lazy imports to avoid circular dependencies at package level
    from .gated_attention import attention_pool
    from .graph_attention import graph_attention_pool, graph_spatial_pool
    from .topk_pooling import topk_variance_pool

    coord_methods = {"graph_spatial"}

    if method in coord_methods and tile_coords is None:
        tile_coords = synthetic_coordinates(tile_embeddings.shape[0])

    if method == "mean_pool":
        return mean_pool(tile_embeddings)

    if method == "attention_pool":
        temperature = kwargs.get("temperature", 1.0)
        return attention_pool(tile_embeddings, temperature=temperature)

    if method == "graph_attention":
        k = kwargs.get("k_graph", kwargs.get("k", 8))
        n_hops = kwargs.get("n_hops", 2)
        return graph_attention_pool(tile_embeddings, k=k, n_hops=n_hops)

    if method == "graph_spatial":
        k = kwargs.get("k_graph", kwargs.get("k", 8))
        n_rounds = kwargs.get("n_rounds", 2)
        return graph_spatial_pool(
            tile_embeddings, tile_coords, k=k, n_rounds=n_rounds
        )

    if method == "topk_variance":
        topk = kwargs.get("topk", kwargs.get("k", 50))
        return topk_variance_pool(tile_embeddings, k=topk)

    raise ValueError(
        f"Unknown aggregation method {method!r}. Choose from: "
        "mean_pool, attention_pool, graph_attention, graph_spatial, "
        "topk_variance."
    )
