# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Clustering: pixels sharing an edge (no diagonals) form a cluster. A port of the breadth-first search
(BFS_GetAllClusters) of tracker_lib/Clusters.py, the one the reconstruction uses; the same pixel order gives the
same clusters, in the same order, with the same cluster IDs."""
from __future__ import annotations

from collections import deque

from ..objects import Cls, Hit


def _bfs(cluster_pixels, pivot, pixels_dict):
    queue = deque([pivot])
    while queue:
        current = queue.popleft()
        if current in pixels_dict:
            cluster_pixels.append(current)
            del pixels_dict[current]
            for neighbor in ((current[0] + 1, current[1]), (current[0] - 1, current[1]),
                             (current[0], current[1] + 1), (current[0], current[1] - 1)):
                if neighbor in pixels_dict:
                    queue.append(neighbor)


def find_clusters(pixels, det, geo) -> list:
    """The clusters of one chip's pixels (a list of Hit), each a Cls with CID = its index."""
    cfg = geo.cfg
    clusters = []
    pixels_dict = {(p.x, p.y): p for p in pixels}
    pixels_keep = dict(pixels_dict)  # the search empties pixels_dict; map the cluster back to the original Hits
    cid = 0
    while pixels_dict:
        pivot = next(iter(pixels_dict))
        pivot_pix = pixels_dict[pivot]
        found = []
        _bfs(found, pivot, pixels_dict)
        cluster_pixels = [pixels_keep.get((x, y)) or Hit(det, x, y, geo=geo) for x, y in found]
        if len(cluster_pixels) == 1 and cfg["isFakeMC"]:
            cluster_pixels = [pivot_pix]
        clusters.append(Cls(det, cluster_pixels, cid, geo=geo))
        cid += 1
    return clusters
