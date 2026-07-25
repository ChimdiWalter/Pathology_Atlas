"""Tile-to-patient aggregation strategies for whole-slide image embeddings."""

from .mean_pooling import mean_pool
from .gated_attention import attention_pool
from .graph_attention import graph_attention_pool, graph_spatial_pool
from .topk_pooling import topk_variance_pool
from .mean_pooling import aggregate_tiles

__all__ = [
    "mean_pool",
    "attention_pool",
    "graph_attention_pool",
    "graph_spatial_pool",
    "topk_variance_pool",
    "aggregate_tiles",
]
