"""Atlas construction, Riemannian geometry, and path extraction."""

from .chart_construction import (
    ImageChart,
    ChartEdge,
    AtlasPath,
    ImageGenomicAtlas,
    build_euclidean_atlas,
)
from .metric_tensor import (
    estimate_intrinsic_dim,
    compute_local_metric,
    compute_geodesic_graph,
)
from .curvature import compute_chart_curvature
from .geodesic_paths import dijkstra_paths

__all__ = [
    "ImageChart",
    "ChartEdge",
    "AtlasPath",
    "ImageGenomicAtlas",
    "build_euclidean_atlas",
    "estimate_intrinsic_dim",
    "compute_local_metric",
    "compute_geodesic_graph",
    "compute_chart_curvature",
    "dijkstra_paths",
]
