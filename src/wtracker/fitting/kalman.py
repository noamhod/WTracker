# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Kalman-filter track fit with multiple scattering (FIT.fit_kalman), run after the main fit.

The tracker has no magnetic field, so a track is a straight line between scatterers. The state at a plane is
(position, slope) for x and for y; the two are independent (the measurement errors and the scattering are). Between
two hits the state is propagated as a straight line; at every scatterer of the material model the slope gets the
variance theta0^2 * w * f, where theta0 is Highland's angle of one full chip at the momentum p, w the scatterer's
weight and f the inclination factor (the same scatterers as the MLE fit's covariance, see covariance.py:
fit_material_layers on: every layer between the first and the last hit; off: one scatterer at every hit, weighted
by the material on the chip). The filter runs in information form, forward and backward, both starting with no
information (an exactly flat prior; a large starting covariance instead makes the smoother lose the slope to
rounding). The smoothed state at a hit combines the forward filter with that hit and the backward one without it
(two-filter smoother); leaving the hit out of both gives the hit-excluded track at that plane directly.

The momentum is not estimated: with no field it enters only through theta0, and the fit takes it as given
(p_MeV; by default FIT.fit_theta2_pMeV, the momentum of the fixed scattering term of the MLE fit). With the same
scatterers and momentum this filter is the generalized least-squares fit with V = diag(e^2) + theta0^2 C, so the
smoothed state at the first hit equals the MLE fit with fit_fixtheta2 = 1 (to its convergence), and the sum of the
filter's chi2 increments equals r^T V^-1 r. What the filter adds: the smoothed track state at every plane (the
kinks), and at every plane the residual and pull of the hit with respect to the track fitted WITHOUT it (from the
two filters, no refit), as fitting/loo.py computes them (track minus hit).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .material import MSLayers, highland_theta_p


@dataclass
class KalmanResult:
    params: np.ndarray          # [x0, mx, y0, my] of the line x = x0 + mx z through the smoothed state at the first hit
    paramcov: np.ndarray        # 4 x 4
    chisq: float                # the sum of the filter's chi2 increments (x and y)
    ndof: int                   # 2 N - 4
    z: np.ndarray               # the hits' z, in the order given
    states: np.ndarray          # N x 4: the smoothed (x, mx, y, my) at each hit
    rx: np.ndarray              # N: the track fitted without the hit, minus the hit (x), as fitting/loo.py
    ry: np.ndarray
    vx: np.ndarray              # N: the variance of that track position (without the hit's own error)
    vy: np.ndarray
    p_MeV: float
    pulls: np.ndarray = None    # N x 2: rx / sqrt(ex^2 + vx), ry / sqrt(ey^2 + vy)


def scatterers(z, xX0, material):
    """(z_s, w_s, fx_s, fy_s): the scatterers of the material model, as in covariance.scattering_structure."""
    z = np.asarray(z, dtype=float)
    if isinstance(xX0, MSLayers):
        zs = z[xX0.i0] + np.asarray(xX0.z, dtype=float)
        n = len(zs)
        return zs, np.asarray(xX0.w, dtype=float), np.full(n, float(xX0.fx)), np.full(n, float(xX0.fy))
    w = material.scattering_weights(xX0)
    w = np.ones(len(z)) if w is None else np.asarray(w, dtype=float)
    return z.copy(), w, np.ones(len(z)), np.ones(len(z))


def _propagate(Y, y, za, zb, sz, sq):
    """Information (Y = P^-1, y = P^-1 s) of the state (position, slope) moved from za to zb along a straight line,
    with the scatterers sz (slope variances sq) met on the way: those in [za, zb) going forward, in [zb, za) going
    backward. The state at a hit is the one before the hit's own scatterer, which acts on the outgoing slope."""
    fwd = zb > za
    sel = (sz >= za) & (sz < zb) if fwd else (sz >= zb) & (sz < za)
    order = np.argsort(sz[sel], kind="stable")
    if not fwd:
        order = order[::-1]
    zc = za
    for zs, q in zip(sz[sel][order], sq[sel][order]):
        Y, y = _move(Y, y, zs - zc)
        if q > 0:                       # the slope gets the variance q: Y - Y G (1/q + G'YG)^-1 G'Y, G = (0, 1)
            d = 1. / q + Y[1, 1]
            y = y - Y[:, 1] * (y[1] / d)
            Y = Y - np.outer(Y[:, 1], Y[1, :]) / d
        zc = zs
    return _move(Y, y, zb - zc)


def _move(Y, y, d):
    """A straight move by d in z: s' = F s with F = [[1, d], [0, 1]], so Y' = F^-T Y F^-1, y' = F^-T y."""
    Fi = np.array([[1., -d], [0., 1.]])
    return Fi.T @ Y @ Fi, Fi.T @ y


def _axis(z, m, e, sz, sq):
    """One axis, hits sorted in z. A forward and a backward information filter, both starting with no information
    (the exact flat prior). Returns the smoothed states (n x 2), their covariances (n x 2 x 2), the forward chi2
    increments, and the hit-excluded residuals s - m and variances of s (NaN when fewer than 3 hits)."""
    n = len(z)
    H = np.array([[1., 0.], [0., 0.]])
    Yfp, yfp, Yf, yf = np.zeros((n, 2, 2)), np.zeros((n, 2)), np.zeros((n, 2, 2)), np.zeros((n, 2))
    chi2 = np.zeros(n)
    Y, y = np.zeros((2, 2)), np.zeros(2)
    for k in range(n):
        if k:
            Y, y = _propagate(Y, y, z[k - 1], z[k], sz, sq)
        Yfp[k], yfp[k] = Y, y
        if k >= 2:                      # the prediction is defined from the third hit on
            P = np.linalg.inv(Y)
            S = e[k] ** 2 + P[0, 0]
            chi2[k] = (m[k] - (P @ y)[0]) ** 2 / S
        Y, y = Y + H / e[k] ** 2, y + np.array([m[k] / e[k] ** 2, 0.])
        Yf[k], yf[k] = Y, y
    Ybp, ybp = np.zeros((n, 2, 2)), np.zeros((n, 2))  # backward: the information of the hits after k, at z_k
    Y, y = np.zeros((2, 2)), np.zeros(2)
    for k in range(n - 1, -1, -1):
        if k < n - 1:
            Y, y = _propagate(Y, y, z[k + 1], z[k], sz, sq)
        Ybp[k], ybp[k] = Y, y
        Y, y = Y + H / e[k] ** 2, y + np.array([m[k] / e[k] ** 2, 0.])
    ss, Ps = np.zeros((n, 2)), np.zeros((n, 2, 2))
    rex, vex = np.full(n, np.nan), np.full(n, np.nan)
    for k in range(n):
        Ps[k] = np.linalg.inv(Yf[k] + Ybp[k])
        ss[k] = Ps[k] @ (yf[k] + ybp[k])
        if n >= 3:
            Pe = np.linalg.inv(Yfp[k] + Ybp[k])
            rex[k] = (Pe @ (yfp[k] + ybp[k]))[0] - m[k]
            vex[k] = Pe[0, 0]
    return ss, Ps, chi2, rex, vex


def kalman_fit(x, y, z, ex, ey, material, p_MeV, xX0=None) -> KalmanResult:
    """The Kalman fit of hits (x, y, z) with errors (ex, ey), at least 2 hits. xX0: the material of the hits (an
    array, or MSLayers from Material.clusters_xX0)."""
    x, y, z = (np.asarray(a, dtype=float) for a in (x, y, z))
    ex, ey = np.asarray(ex, dtype=float), np.asarray(ey, dtype=float)
    n = len(z)
    o = np.argsort(z, kind="stable")
    back = np.empty(n, dtype=int)
    back[o] = np.arange(n)
    theta2 = (highland_theta_p(material.full) / p_MeV) ** 2
    sz, w, fx, fy = scatterers(z, xX0, material)
    outs = []
    for v, e, f in ((x, ex, fx), (y, ey, fy)):
        outs.append(_axis(z[o], v[o], e[o], sz, theta2 * w * f))
    (ssx, Psx, c2x, rx, vx), (ssy, Psy, c2y, ry, vy) = outs
    z0 = z[o][0]
    J = np.array([[1., -z0], [0., 1.]])
    params = np.array([ssx[0, 0] - ssx[0, 1] * z0, ssx[0, 1], ssy[0, 0] - ssy[0, 1] * z0, ssy[0, 1]])
    cov = np.zeros((4, 4))
    cov[:2, :2] = J @ Psx[0] @ J.T
    cov[2:, 2:] = J @ Psy[0] @ J.T
    states = np.column_stack([ssx[:, 0], ssx[:, 1], ssy[:, 0], ssy[:, 1]])[back]
    rx, ry, vx, vy = rx[back], ry[back], vx[back], vy[back]
    pulls = np.column_stack([rx / np.sqrt(ex ** 2 + vx), ry / np.sqrt(ey ** 2 + vy)])
    return KalmanResult(params, cov, float(c2x.sum() + c2y.sum()), 2 * n - 4, z, states, rx, ry, vx, vy,
                        float(p_MeV), pulls)
