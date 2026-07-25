"""Dijkstra shortest-path extraction on the atlas chart graph."""
from __future__ import annotations

import heapq

import numpy as np

from .chart_construction import AtlasPath, ChartEdge, ImageChart


def dijkstra_paths(
    charts: list[ImageChart],
    edges: list[ChartEdge],
    n_paths: int = 9,
) -> list[AtlasPath]:
    """Find low-energy paths between high- and low-ordering charts.

    The algorithm identifies the three charts with the lowest mean
    ordering and the three with the highest, then runs Dijkstra between
    every (low, high) pair on the energy-weighted edge graph.  Paths are
    returned sorted by total energy, capped at *n_paths*.

    Parameters
    ----------
    charts : list[ImageChart]
        Atlas charts (must be indexable by position).
    edges : list[ChartEdge]
        Weighted edges between charts.
    n_paths : int
        Maximum number of paths to return.

    Returns
    -------
    list[AtlasPath]
        Up to *n_paths* paths sorted by ascending total energy.
    """
    nc = len(charts)

    # Build adjacency list (energy-weighted)
    adj: dict[int, list[tuple[int, float]]] = {i: [] for i in range(nc)}
    for e in edges:
        adj[e.src].append((e.tgt, e.energy))
        adj[e.tgt].append((e.src, e.energy))

    # Identify source / target charts by ordering
    orderings = np.array([ch.mean_ordering for ch in charts])
    sorted_idx = np.argsort(orderings)
    low_charts = sorted_idx[:3].tolist()
    high_charts = sorted_idx[-3:].tolist()

    # -- Dijkstra ----------------------------------------------------------

    def _dijkstra(
        source: int,
        target: int,
    ) -> tuple[list[int] | None, float]:
        dist = {i: float("inf") for i in range(nc)}
        prev: dict[int, int | None] = {i: None for i in range(nc)}
        dist[source] = 0.0
        pq: list[tuple[float, int]] = [(0.0, source)]
        visited: set[int] = set()

        while pq:
            d, u = heapq.heappop(pq)
            if u in visited:
                continue
            visited.add(u)
            if u == target:
                break
            for v, w in adj[u]:
                nd = d + w
                if nd < dist[v]:
                    dist[v] = nd
                    prev[v] = u
                    heapq.heappush(pq, (nd, v))

        if dist[target] == float("inf"):
            return None, float("inf")

        path: list[int] = []
        cur: int | None = target
        while cur is not None:
            path.append(cur)
            cur = prev[cur]
        path.reverse()
        return path, dist[target]

    # -- Enumerate paths ---------------------------------------------------

    paths: list[AtlasPath] = []
    for src in low_charts:
        for tgt in high_charts:
            if src == tgt:
                continue
            seq, energy = _dijkstra(src, tgt)
            if seq is None:
                continue
            ordvals = [float(charts[c].mean_ordering) for c in seq]
            is_mono = all(
                ordvals[i] <= ordvals[i + 1] + 1e-8
                for i in range(len(ordvals) - 1)
            )
            paths.append(AtlasPath(
                chart_sequence=seq,
                total_energy=float(energy),
                ordering_values=ordvals,
                is_monotonic=is_mono,
            ))

    paths.sort(key=lambda p: p.total_energy)
    return paths[:n_paths]
