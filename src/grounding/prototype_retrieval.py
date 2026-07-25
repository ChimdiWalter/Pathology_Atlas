"""Prototype tile retrieval per atlas chart."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.spatial.distance import cdist


def get_prototype_tiles(
    charts: dict[int, Any],
    X_img: np.ndarray,
    patient_ids: np.ndarray,
    n_per_chart: int = 5,
) -> dict[int, list[dict]]:
    """For each chart, find the patients closest to the chart centroid.

    Parameters
    ----------
    charts : dict[int, Any]
        Mapping from chart_id to chart objects. Each chart object must expose
        a ``members`` attribute (array of integer indices into *X_img*).
    X_img : np.ndarray, shape (n_patients, d)
        Patient-level image embeddings.
    patient_ids : np.ndarray, shape (n_patients,)
        Patient identifiers aligned with *X_img*.
    n_per_chart : int
        Number of prototype patients to return per chart.

    Returns
    -------
    dict[int, list[dict]]
        Keys are chart ids. Each value is a list of dicts with keys
        ``patient_id``, ``distance_to_centroid``, and ``member_index``,
        sorted by ascending distance.
    """
    prototypes: dict[int, list[dict]] = {}

    for chart_id, chart in charts.items():
        member_indices = np.asarray(chart.members)
        if len(member_indices) == 0:
            prototypes[chart_id] = []
            continue

        member_embeddings = X_img[member_indices]
        centroid = member_embeddings.mean(axis=0, keepdims=True)

        # Euclidean distance from each member to the centroid
        dists = cdist(member_embeddings, centroid, metric="euclidean").ravel()
        top_k = min(n_per_chart, len(dists))
        nearest = np.argsort(dists)[:top_k]

        prototypes[chart_id] = [
            {
                "patient_id": patient_ids[member_indices[i]],
                "distance_to_centroid": float(dists[i]),
                "member_index": int(member_indices[i]),
            }
            for i in nearest
        ]

    return prototypes


def get_high_norm_tiles(
    tile_embeddings: np.ndarray,
    k: int = 10,
) -> list[dict]:
    """Select tiles with the highest L2 embedding norm.

    Tiles with large norms contribute most to mean-pool aggregation.

    Parameters
    ----------
    tile_embeddings : np.ndarray, shape (n_tiles, d)
        Tile-level feature embeddings.
    k : int
        Number of top-norm tiles to return.

    Returns
    -------
    list[dict]
        Each dict contains ``l2_norm`` and ``tile_index``,
        sorted by norm descending.
    """
    norms = np.linalg.norm(tile_embeddings, axis=1)
    top_k = min(k, len(norms))
    top_indices = np.argsort(norms)[::-1][:top_k]

    return [
        {
            "l2_norm": float(norms[i]),
            "tile_index": int(i),
        }
        for i in top_indices
    ]


def select_key_charts(
    atlas: Any,
    X_expr: np.ndarray | None = None,
    gene_names: list[str] | None = None,
    max_charts: int = 5,
) -> list[dict]:
    """Select biologically interesting charts from an atlas.

    Selection criteria (in priority order):
    1. Highest absolute curvature (most geometrically distinctive).
    2. ER-enriched (ESR1 / FOXA1 / GATA3 marker set).
    3. HER2-enriched (ERBB2 / GRB7 marker set).
    4. Inflammatory (CD8A / GZMB marker set).
    5. Low-curvature control (least absolute curvature).

    Parameters
    ----------
    atlas : object
        Atlas object exposing ``charts`` (dict[int, chart]) where each chart
        has a ``curvature`` attribute and a ``members`` attribute.
    X_expr : np.ndarray or None, shape (n_patients, n_genes)
        Gene expression matrix; needed for marker-enrichment roles.
    gene_names : list[str] or None
        Gene names aligned with columns of *X_expr*.
    max_charts : int
        Maximum number of charts to return.

    Returns
    -------
    list[dict]
        Each dict has ``chart_id``, ``chart_obj``, ``role``, ``curvature``.
    """
    charts = atlas.charts
    if not charts:
        return []

    # Curvature for every chart
    curvatures = {
        cid: float(getattr(c, "curvature", 0.0)) for cid, c in charts.items()
    }

    selected: list[dict] = []
    used_ids: set[int] = set()

    def _add(chart_id: int, role: str) -> None:
        if chart_id in used_ids:
            return
        used_ids.add(chart_id)
        selected.append(
            {
                "chart_id": chart_id,
                "chart_obj": charts[chart_id],
                "role": role,
                "curvature": curvatures[chart_id],
            }
        )

    # 1. Highest |curvature|
    sorted_by_abs_curv = sorted(
        curvatures, key=lambda c: abs(curvatures[c]), reverse=True
    )
    if sorted_by_abs_curv:
        _add(sorted_by_abs_curv[0], "highest_curvature")

    # Marker enrichment helper
    def _best_chart_for_markers(markers: list[str]) -> int | None:
        if X_expr is None or gene_names is None:
            return None
        gene_name_list = list(gene_names)
        col_indices = [
            gene_name_list.index(m)
            for m in markers
            if m in gene_name_list
        ]
        if not col_indices:
            return None

        best_cid: int | None = None
        best_score = -np.inf
        for cid, chart in charts.items():
            members = np.asarray(chart.members)
            if len(members) == 0:
                continue
            score = float(X_expr[members][:, col_indices].mean())
            if score > best_score:
                best_score = score
                best_cid = cid
        return best_cid

    # 2. ER-enriched
    er_cid = _best_chart_for_markers(["ESR1", "FOXA1", "GATA3"])
    if er_cid is not None:
        _add(er_cid, "ER_enriched")

    # 3. HER2-enriched
    her2_cid = _best_chart_for_markers(["ERBB2", "GRB7"])
    if her2_cid is not None:
        _add(her2_cid, "HER2_enriched")

    # 4. Inflammatory
    inflam_cid = _best_chart_for_markers(["CD8A", "GZMB"])
    if inflam_cid is not None:
        _add(inflam_cid, "inflammatory")

    # 5. Low-curvature control
    sorted_by_abs_curv_asc = sorted(
        curvatures, key=lambda c: abs(curvatures[c])
    )
    for cid in sorted_by_abs_curv_asc:
        if cid not in used_ids:
            _add(cid, "low_curvature_control")
            break

    return selected[:max_charts]
