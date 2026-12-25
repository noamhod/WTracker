"""The Kalman fit against the generalized least-squares fit it must equal, the MLE fit with a fixed scattering term,
and the leave-one-out residuals."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from wtracker.fitting.covariance import Cxy, build_covariance_matrix_structure, scattering_structure
from wtracker.fitting.kalman import kalman_fit
from wtracker.fitting.loo import loo_residuals
from wtracker.fitting.material import Material, highland_theta_p

REPO = Path(__file__).resolve().parents[2]


def gls(z, v, e, C, theta2):
    """The closed-form GLS line v = a + b z with V = diag(e^2) + theta2 C: (a, b), cov, chi2."""
    V = np.diag(e ** 2) + theta2 * C
    X = np.column_stack([np.ones(len(z)), z])
    Vi = np.linalg.inv(V)
    cov = np.linalg.inv(X.T @ Vi @ X)
    beta = cov @ X.T @ Vi @ v
    r = v - X @ beta
    return beta, cov, float(r @ Vi @ r)


def track(rng, z, theta, e):
    """Hits of a straight track with scattering at every plane."""
    x = np.zeros(len(z))
    pos, slope = 0.3, 0.002
    for k in range(len(z)):
        if k:
            pos += slope * (z[k] - z[k - 1])
        x[k] = pos + rng.normal(0, e)
        slope += rng.normal(0, theta)
    return x


@pytest.fixture
def plain_material():
    return Material({"fit_material": {"full": 5.3e-4, "rows": None, "extra": 0.}}, None)


@pytest.mark.parametrize("p_MeV", [100., 1000., 1e5])
def test_kalman_equals_gls_per_plane_scatterers(plain_material, p_MeV):
    rng = np.random.default_rng(7)
    z = np.array([0., 12., 25., 41., 60., 66.])
    xX0 = np.array([5.3e-4, 5.3e-4, 8e-4, 5.3e-4, 1.2e-3, 5.3e-4])
    ex, ey = np.full(6, 0.005), np.array([0.004, 0.006, 0.005, 0.005, 0.007, 0.005])
    th = highland_theta_p(5.3e-4) / p_MeV
    x, y = track(rng, z, th, 0.005), track(rng, z, th, 0.005) - 0.1
    k = kalman_fit(x, y, z, ex, ey, plain_material, p_MeV, xX0=xX0)
    C = build_covariance_matrix_structure(z, plain_material.scattering_weights(xX0))
    bx, cx, c2x = gls(z, x, ex, C, th ** 2)
    by, cy, c2y = gls(z, y, ey, C, th ** 2)
    np.testing.assert_allclose(k.params, [bx[0], bx[1], by[0], by[1]], rtol=1e-7, atol=1e-10)
    np.testing.assert_allclose(k.paramcov[:2, :2], cx, rtol=1e-5, atol=1e-14)
    assert k.chisq == pytest.approx(c2x + c2y, rel=1e-6)
    assert k.ndof == 8
    # the hit-excluded residuals are those of fitting/loo.py
    rx, ry, vx, vy = loo_residuals(x, y, z, ex, ey, plain_material, xX0, th ** 2)
    np.testing.assert_allclose(k.rx, rx, rtol=1e-6, atol=1e-10)
    np.testing.assert_allclose(k.ry, ry, rtol=1e-6, atol=1e-10)
    np.testing.assert_allclose(k.vx, vx, rtol=1e-5, atol=1e-12)
    np.testing.assert_allclose(k.vy, vy, rtol=1e-5, atol=1e-12)


def test_kalman_does_not_care_about_the_hit_order(plain_material):
    rng = np.random.default_rng(3)
    z = np.array([0., 20., 40., 60., 80.])
    x, y = track(rng, z, 1e-4, 0.005), track(rng, z, 1e-4, 0.005)
    e = np.full(5, 0.005)
    a = kalman_fit(x, y, z, e, e, plain_material, 500.)
    o = np.array([3, 0, 4, 1, 2])
    b = kalman_fit(x[o], y[o], z[o], e, e, plain_material, 500.)
    np.testing.assert_allclose(a.params, b.params, rtol=1e-12)
    np.testing.assert_allclose(a.rx[o], b.rx, rtol=1e-9)
    np.testing.assert_allclose(a.states[o], b.states, rtol=1e-9)


def test_kalman_equals_the_mle_fit_with_a_fixed_scattering_term(plain_material):
    from wtracker.fitting.lines import fit_mle
    rng = np.random.default_rng(11)
    z = np.array([0., 15., 30., 45., 60.])
    th = highland_theta_p(5.3e-4) / 300.
    x, y = track(rng, z, th, 0.005), track(rng, z, th, 0.005)
    e = np.full(5, 0.005)
    xX0 = np.full(5, 5.3e-4)
    k = kalman_fit(x, y, z, e, e, plain_material, 300., xX0=xX0)
    params, _, _, _, chisq, ndof, ok = fit_mle(x, y, z, e, e, e, plain_material, 300., fixtheta2=True,
                                               chi2_with_theta2=True, xX0=xX0)
    assert ok and ndof == k.ndof
    np.testing.assert_allclose(k.params, params[:4], rtol=1e-4, atol=1e-7)   # Migrad's tolerance
    assert k.chisq == pytest.approx(chisq, rel=1e-3)


def test_kalman_with_the_layer_by_layer_material():
    """ELI: every layer between the first and the last hit (chips, boards, air), inclined track."""
    from wtracker.config import load
    from wtracker.geometry import Geometry
    cfg = load(REPO / "config/jobs/eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", run=53)
    assert cfg["fit_material_layers"]
    geo = Geometry(cfg)
    mat = Material(cfg, geo)
    rng = np.random.default_rng(5)
    dets = ["ALPIDE_0", "ALPIDE_1", "ALPIDE_2", "ALPIDE_3", "ALPIDE_4"]
    zc = np.array([geo.undo_global_offsets(geo.to_lab([0., 0., 0.], d))[2] for d in dets])
    xs = 0.5 + 0.01 * (zc - zc[0]) + rng.normal(0, 0.005, 5)
    ys = -1. + 0.02 * (zc - zc[0]) + rng.normal(0, 0.005, 5)
    cls = [SimpleNamespace(xTnoGmm=a, yTnoGmm=b, zTnoGmm=c, det=d, y=100) for a, b, c, d in zip(xs, ys, zc, dets)]
    layers = mat.clusters_xX0(cls)
    e = np.full(5, 0.005)
    k = kalman_fit(xs, ys, zc, e, e, mat, 2200., xX0=layers)
    Cx, Cy = Cxy(scattering_structure(zc, layers, mat))
    th2 = (highland_theta_p(mat.full) / 2200.) ** 2
    bx, _, c2x = gls(zc, xs, e, Cx, th2)
    by, _, c2y = gls(zc, ys, e, Cy, th2)
    np.testing.assert_allclose(k.params, [bx[0], bx[1], by[0], by[1]], rtol=1e-6, atol=1e-9)
    assert k.chisq == pytest.approx(c2x + c2y, rel=1e-6)
    rx, ry, vx, vy = loo_residuals(xs, ys, zc, e, e, mat, layers, th2)
    np.testing.assert_allclose(k.rx, rx, rtol=1e-5, atol=1e-9)
    np.testing.assert_allclose(k.vy, vy, rtol=1e-5, atol=1e-12)


def test_kalman_config_keys():
    from wtracker.config import load
    job = REPO / "config/jobs/e320_jun2026.toml"
    cfg = load(job, run=943)
    assert cfg["fit_kalman"] is False and cfg["fit_kalman_pMeV"] == cfg["fit_theta2_pMeV"]
    cfg = load(job, run=943, set_items=["FIT.fit_kalman=1", "FIT.fit_kalman_pMeV=500"])
    assert cfg["fit_kalman"] is True and cfg["fit_kalman_pMeV"] == 500.
