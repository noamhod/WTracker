# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The geometric part C of the scattering covariance: V = diag(e^2) + theta2 * C (port of tracker_lib/mle_fit.py)."""
from __future__ import annotations

import numpy as np

from .material import MSLayers


def build_covariance_matrix_structure(z_pos, weights=None):
    """Scattering at plane k deflects every later plane: C_ij += (z_i - z_k)(z_j - z_k) w_k for i, j > k."""
    N = len(z_pos)
    C_geom = np.zeros((N, N))
    for k in range(N):
        for i in range(k + 1, N):
            for j in range(k + 1, N):
                value = (z_pos[i] - z_pos[k]) * (z_pos[j] - z_pos[k])
                C_geom[i, j] += value if weights is None else value * weights[k]
    return C_geom


def scattering_structure(z, xX0, material):
    """C for the points at z: one matrix for x and y, or (Cx, Cy) with the layer list (MSLayers)."""
    if not isinstance(xX0, MSLayers):
        return build_covariance_matrix_structure(z, material.scattering_weights(xX0))
    A = np.clip(z[:, None] - (z[xX0.i0] + xX0.z)[None, :], 0., None)  # lever arm from every layer to every later hit
    C = (A * xX0.w) @ A.T
    return xX0.fx * C, xX0.fy * C


def Cxy(C):
    return C if isinstance(C, tuple) else (C, C)
