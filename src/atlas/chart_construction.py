"""Chart-based atlas construction on image embeddings with k-NN graph edges."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class ImageChart:
    """A single chart (cluster) in the image-genomic atlas."""

    chart_id: int
    member_indices: np.ndarray
    centroid: np.ndarray
    mean_ordering: float
    n_members: int
    label: str = ""


@dataclass
class ChartEdge:
    """Weighted edge between two charts."""

    src: int
    tgt: int
    euclidean_dist: float
    geodesic_dist: float
    energy: float


@dataclass
class AtlasPath:
    """A directed path through the atlas chart graph."""

    chart_sequence: list[int]
    total_energy: float
    ordering_values: list[float]
    is_monotonic: bool
    transition_genes: list[dict] = field(default_factory=list)
    monotonic_genes: list[dict] = field(default_factory=list)


@dataclass
class ImageGenomicAtlas:
    """Complete image-genomic atlas combining Euclidean charts, Riemannian
    geometry, persistent homology, and gene discovery results."""

    # Euclidean atlas
    charts: list[ImageChart]
    edges: list[ChartEdge]
    paths: list[AtlasPath]
    n_charts: int
    n_edges: int

    # Riemannian geometry
    intrinsic_dim: int = 0
    mean_geo_euc_ratio: float = 0.0
    mean_scalar_curvature: float = 0.0
    chart_curvatures: dict[int, float] = field(default_factory=dict)
    cocycle_error: float = 0.0

    # Persistent homology
    betti_0: int = 1
    betti_1: int = 0
    betti_2: int = 0
    h1_persistence: float = 0.0

    # Gene discovery
    all_transition_genes: list[dict] = field(default_factory=list)
    all_monotonic_genes: list[dict] = field(default_factory=list)
    geodesic_genes: list[dict] = field(default_factory=list)
    topology_genes: list[dict] = field(default_factory=list)

    # Pathway inference
    chart_pathways: dict[int, list[dict]] = field(default_factory=dict)
    pathway_trajectory: list[dict] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Atlas builder
# ---------------------------------------------------------------------------

def build_euclidean_atlas(
    X: np.ndarray,
    ordering: np.ndarray,
    n_charts: int = 16,
    k_neighbors: int = 6,
    labels: np.ndarray | None = None,
) -> tuple[list[ImageChart], list[ChartEdge]]:
    """Build a k-means atlas on image embeddings with k-NN graph edges.

    Parameters
    ----------
    X : np.ndarray, shape (N, D)
        Image embedding matrix.
    ordering : np.ndarray, shape (N,)
        Severity / progression ordering per sample (0-1 normalised).
    n_charts : int
        Number of k-means clusters (charts).
    k_neighbors : int
        Number of nearest-neighbour edges per chart centroid.
    labels : np.ndarray or None
        If provided with >= 2 unique values, use these as chart
        assignments instead of running KMeans.

    Returns
    -------
    charts : list[ImageChart]
    edges : list[ChartEdge]
    """
    N = len(X)
    n_charts = min(n_charts, N)

    # -- Assign samples to charts ------------------------------------------
    if labels is not None and len(np.unique(labels)) >= 2:
        unique_labels = np.unique(labels)
        charts: list[ImageChart] = []
        for i, lab in enumerate(unique_labels):
            mask = labels == lab
            members = np.where(mask)[0]
            charts.append(ImageChart(
                chart_id=i,
                member_indices=members,
                centroid=X[members].mean(axis=0),
                mean_ordering=float(ordering[members].mean()),
                n_members=len(members),
                label=str(lab),
            ))
    else:
        km = KMeans(n_clusters=n_charts, random_state=42, n_init=10)
        labels_km = km.fit_predict(X)
        charts = []
        for c in range(n_charts):
            mask = labels_km == c
            members = np.where(mask)[0]
            if len(members) == 0:
                continue
            charts.append(ImageChart(
                chart_id=c,
                member_indices=members,
                centroid=X[members].mean(axis=0),
                mean_ordering=float(ordering[members].mean()),
                n_members=len(members),
                label=f"chart_{c}",
            ))

    # -- Build k-NN graph on centroids -------------------------------------
    centroids = np.array([ch.centroid for ch in charts])
    nc = len(charts)
    dists = cdist(centroids, centroids)

    k_eff = min(k_neighbors, nc - 1)
    edge_set: set[tuple[int, int]] = set()
    for i in range(nc):
        neighbors = np.argsort(dists[i])[1: k_eff + 1]
        for j in neighbors:
            edge_set.add((min(i, j), max(i, j)))

    # -- Create edges with severity-weighted energy ------------------------
    edges: list[ChartEdge] = []
    for i, j in edge_set:
        d = float(dists[i, j])
        sev_diff = abs(charts[i].mean_ordering - charts[j].mean_ordering)
        energy = d + 0.5 * sev_diff * d
        edges.append(ChartEdge(
            src=i,
            tgt=j,
            euclidean_dist=d,
            geodesic_dist=d,
            energy=energy,
        ))

    return charts, edges
