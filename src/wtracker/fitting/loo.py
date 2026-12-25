# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Leave-one-out (unbiased) residuals of a straight-line track (port of tracker_lib/mle_fit.py)."""
from __future__ import annotations

import numpy as np

from .covariance import Cxy, build_covariance_matrix_structure, scattering_structure
from .material import MSLayers


def loo_residuals(x, y, z, ex, ey, material, xX0=None, theta2=0.):
    """Per plane and axis: the track position predicted from the OTHER planes (their GLS line, plus with theta2 > 0
    the scattering correlation with them), minus the hit. Returns rx, ry, vx, vy, where v_k = var(r_k) WITHOUT the
    hit's own e_k^2, so the pull with any cluster error s is r_k / sqrt(s^2 + v_k). NaN with fewer than 3 planes."""
    z = np.asarray(z, dtype=float)
    n = len(z)
    order = np.argsort(z, kind="stable")
    back = np.empty(n, dtype=int)
    back[order] = np.arange(n)
    zs = z[order] - z[order][0]
    if theta2 <= 0:
        Cs = Cxy(np.zeros((n, n)))
    elif isinstance(xX0, MSLayers):
        Cs = tuple(Ca[np.ix_(order, order)] for Ca in scattering_structure(z, xX0, material))
    else:
        Cs = Cxy(build_covariance_matrix_structure(zs, material.scattering_weights(None if xX0 is None else np.asarray(xX0)[order])))
    X = np.column_stack([np.ones(n), zs])
    out = []
    for v, e, C in ((np.asarray(x, dtype=float)[order], np.asarray(ex, dtype=float)[order], Cs[0]),
                    (np.asarray(y, dtype=float)[order], np.asarray(ey, dtype=float)[order], Cs[1])):
        V = np.diag(e ** 2) + theta2 * C
        r = np.full(n, np.nan)
        var = np.full(n, np.nan)
        if n >= 3:
            for k in range(n):
                o = np.arange(n) != k
                Vi = np.linalg.inv(V[np.ix_(o, o)])
                Xo = X[o]
                B = np.linalg.solve(Xo.T @ Vi @ Xo, Xo.T @ Vi)
                A = X[k] @ B + theta2 * (C[k, o] @ Vi) @ (np.eye(n - 1) - Xo @ B)
                w = np.zeros(n)
                w[o] = A
                w[k] = -1.
                r[k] = w @ v
                var[k] = max(w @ V @ w - e[k] ** 2, 0.)
        out.append((r[back], var[back]))
    return out[0][0], out[1][0], out[0][1], out[1][1]
