# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The three straight-line fits (ports of tracker_lib/svd_fit.py, chi2_fit.py and the fit part of mle_fit.py).

Points: x, y, z arrays (the vertex first, when there is one); errors ex, ey (ez is carried but unused).
Line parameters: [x0, mx, y0, my] of x = x0 + mx*z, y = y0 + my*z.

Two quirks of the old code are kept on purpose, so the results stay identical (see docs/dev/porting_status.md):
- svd_chi2 divides the y residual by ex;
- chi2_cross (the CHI2 fit) takes the perpendicular distance via the cross product, which pairs the y residual with
  ex and the x residual with ey. The MLE fit's chi2 (chi2_at_planes) is the corrected one.
"""
from __future__ import annotations

import numpy as np
from iminuit import Minuit

from .. import geometry as G
from .covariance import Cxy, scattering_structure

mintheta2 = 1e-22
maxtheta2 = 1e-1
MinLogTheta2 = np.log(mintheta2)
MaxLogTheta2 = np.log(maxtheta2)


# ----------------------------------------------------------------------------- SVD
def svd_chi2(points, errors, direction, centroid):
    """chi2 of the SVD line. points, errors: N x 3."""
    r1, r2 = G.r1r2(direction, centroid)
    x, y, z = points[:, 0], points[:, 1], points[:, 2]
    ex, ey = errors[:, 0], errors[:, 1]
    ndof = 2 * len(points) - 4
    chisq = 0
    for i in range(len(z)):
        xonline, yonline = G.xyofz(r1, r2, z[i])
        dx = xonline - x[i]
        dy = yonline - y[i]
        chisq += (dx / ex[i]) ** 2 + (dy / ex[i]) ** 2 if (ex[i] > 0 and ey[i] > 0) else 1e10  # quirk: ey unused
    return chisq, ndof


def fit_line_3d_SVD(points):
    """The principal axis of the N x 3 points: (direction, centroid, singular values)."""
    centroid = np.mean(points, axis=0)
    U, s, Vt = np.linalg.svd(points - centroid)
    return Vt[0], centroid, s


def fit_svd(points, errors):
    """(chisq, ndof, direction, centroid)."""
    direction, centroid, s = fit_line_3d_SVD(points)
    chisq, ndof = svd_chi2(points, errors, direction, centroid)
    return chisq, ndof, direction, centroid


# ----------------------------------------------------------------------------- CHI2
def chi2_cross(params, x, y, z, ex, ey, ez):
    """chi2 of the CHI2 fit: the components of (point - line origin) x unit direction, over ex and ey."""
    ux, uy, uz = params[1], params[3], 1.0
    mag_u = np.sqrt(ux ** 2 + uy ** 2 + uz ** 2)
    ux /= mag_u
    uy /= mag_u
    uz /= mag_u
    dx = x - params[0]
    dy = y - params[2]
    dz = z - 0.0
    vx = dy * uz - dz * uy
    vy = dz * ux - dx * uz
    return np.sum((vx / ex) ** 2 + (vy / ey) ** 2)


def fit_chi2(x, y, z, ex, ey, ez, guess=None):
    """Minuit fit of chi2_cross: (params, parerr, parcov, chisq, ndof, success)."""
    initial_params = [1.0, 0.0, 0.0, 0.0] if guess is None else guess

    def cost_func(x0, mx, y0, my):
        return chi2_cross([x0, mx, y0, my], x, y, z, ex, ey, ez)

    m = Minuit(cost_func, x0=initial_params[0], mx=initial_params[1], y0=initial_params[2], my=initial_params[3])
    m.errors = [abs(p) * 0.1 if p != 0 else 0.01 for p in initial_params]
    m.migrad()
    m.hesse()
    params = np.array(m.values)
    return params, np.array(m.errors), m.covariance.tolist(), m.fval, 2 * len(x) - len(params), m.valid


# ----------------------------------------------------------------------------- MLE
def chi2_at_planes(params, x, y, z, ex, ey, ez, theta2=0., C_geom=None):
    """chi2 of the residuals taken at each plane's z, each with its own error; with theta2 > 0 and C_geom,
    r^T V^-1 r with V = diag(e^2) + theta2*C."""
    rx = x - (params[0] + params[1] * z)
    ry = y - (params[2] + params[3] * z)
    if theta2 <= 0 or C_geom is None:
        return np.sum((rx / ex) ** 2 + (ry / ey) ** 2)
    Cx, Cy = Cxy(C_geom)
    Vx = np.diag(ex ** 2) + theta2 * Cx
    Vy = np.diag(ey ** 2) + theta2 * Cy
    return rx @ np.linalg.solve(Vx, rx) + ry @ np.linalg.solve(Vy, ry)


def negative_log_likelihood(params, x, y, z, ex, ey, C_geom):
    """-2 ln L of [x0, mx, y0, my, ln theta2] with V = diag(e^2) + theta2*C (+1e-9 on the diagonal); 1e15 when V is
    not positive definite."""
    x0, mx, y0, my, log_theta_sq = params
    log_theta_sq = np.clip(log_theta_sq, MinLogTheta2, MaxLogTheta2)
    theta_sq = np.exp(log_theta_sq)
    epsilon = 1e-9
    Cx, Cy = Cxy(C_geom)
    Vx = np.diag(ex ** 2) + theta_sq * Cx + np.eye(len(x)) * epsilon
    Vy = np.diag(ey ** 2) + theta_sq * Cy + np.eye(len(x)) * epsilon
    if not np.all(np.isfinite(Vx)) or not np.all(np.isfinite(Vy)):
        return 1e15
    rx = x - (x0 + mx * z)
    try:
        sign_x, logdet_x = np.linalg.slogdet(Vx)
        if sign_x <= 0 or np.isnan(logdet_x):
            return 1e15
        chi2_x = rx.T @ np.linalg.solve(Vx, rx)
    except (np.linalg.LinAlgError, ValueError, RuntimeWarning):
        return 1e15
    ry = y - (y0 + my * z)
    try:
        sign_y, logdet_y = np.linalg.slogdet(Vy)
        if sign_y <= 0 or np.isnan(logdet_y):
            return 1e15
        chi2_y = ry.T @ np.linalg.solve(Vy, ry)
    except (np.linalg.LinAlgError, ValueError, RuntimeWarning):
        return 1e15
    return (chi2_x + logdet_x) + (chi2_y + logdet_y)


def fit_mle(x, y, z, ex, ey, ez, material, p_MeV, fixtheta2=False, chi2_with_theta2=False, runsimplex=False, xX0=None):
    """Maximum-likelihood line fit with the scattering term. The local frame starts at the first point (decorrelates
    slope and intercept); the start is a least-squares line and Highland's theta2 at p_MeV.
    Returns (params [x0, mx, y0, my, ln theta2] in the global frame, parerr, parcov, nll, chisq, ndof, success);
    chisq includes the scattering term only with chi2_with_theta2."""
    z_shift = z[0]
    z_loc = z - z_shift
    C_geom = scattering_structure(z_loc, xX0, material)
    p_x = np.polyfit(z_loc, x, 1)
    p_y = np.polyfit(z_loc, y, 1)
    mx_guess, x0_guess = p_x[0], p_x[1]
    my_guess, y0_guess = p_y[0], p_y[1]
    initial_params = [x0_guess, mx_guess, y0_guess, my_guess, material.highland_log_theta_sq(p_MeV=p_MeV)]
    m = Minuit(lambda p: negative_log_likelihood(p, x, y, z_loc, ex, ey, C_geom), initial_params)
    m.limits["x4"] = (MinLogTheta2, MaxLogTheta2)
    z_span = abs(z_loc[-1] - z_loc[0]) if (z_loc[-1] - z_loc[0]) != 0 else 100.0
    step_x = np.mean(ex) * 0.1
    step_y = np.mean(ey) * 0.1
    m.errors = [step_x, step_x / z_span, step_y, step_y / z_span, 0.5]
    m.errordef = Minuit.LIKELIHOOD
    if fixtheta2:
        m.fixed["x4"] = True
    if runsimplex:
        m.simplex()
    m.migrad()
    if m.valid:
        m.hesse()
    params_global = np.array([m.values[0] - m.values[1] * z_shift, m.values[1],
                              m.values[2] - m.values[3] * z_shift, m.values[3], m.values[4]])
    C_geom_glob = scattering_structure(z, xX0, material)
    nll_final = negative_log_likelihood(params_global, x, y, z, ex, ey, C_geom_glob)
    theta2_chi2 = np.exp(params_global[4]) if chi2_with_theta2 else 0.
    chisq_final = chi2_at_planes(params_global[:4], x, y, z, ex, ey, ez, theta2=theta2_chi2, C_geom=C_geom_glob)
    ndof_final = 2 * len(x) - (4 if m.fixed["x4"] else 5)
    parerr_global = np.array([m.errors[0], m.errors[1], m.errors[2], m.errors[3], m.errors[4]])
    # (the old code referenced an undefined name here and would have crashed when Minuit has no covariance)
    parcov = m.covariance.tolist() if m.covariance is not None else np.zeros((5, 5)).tolist()
    return params_global, parerr_global, parcov, nll_final, chisq_final, ndof_final, m.valid
