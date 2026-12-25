# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Fitting one seed into a Track, and the cluster errors (port of the fit part of scripts/multiproc_analyzer.py,
tracker_lib/candidate.py, and utils.clserr_x/y, check_track_errors).

Cluster errors (the same everywhere: the fit, the pulls, the alignment fits):
  CLUSTER.use_const_clserr_for_algnmnt > 0: that value (mm) for every cluster (the default, 0.005);
  else CLUSTER.use_large_clserr_for_algnmnt: the cluster half-size;
  else the cluster resolution (pixel pitch / sqrt(12 * extent)).
"""
from __future__ import annotations

import numpy as np

from .. import geometry as G
from ..errors import WTrackerError
from ..objects import Track
from . import lines
from .loo import loo_residuals
from .kalman import kalman_fit
from .material import Material


class ClusterErrors:
    def __init__(self, cfg):
        self.const = cfg["use_const_clserr_for_algnmnt"]
        self.large = cfg["use_large_clserr_for_algnmnt"]

    def x(self, c):
        if self.const > 0:
            return self.const
        return c.xTnoGsizemm if self.large else c.dxTnoGmm

    def y(self, c):
        if self.const > 0:
            return self.const
        return c.yTnoGsizemm if self.large else c.dyTnoGmm

    def of_seed(self, seed):
        """{det: ex}, {det: ey} from a TrackSeed (lab-frame sizes and resolutions)."""
        if self.const > 0:
            return {d: self.const for d in seed.dx}, {d: self.const for d in seed.dy}
        return (seed.xsize if self.large else seed.dx), (seed.ysize if self.large else seed.dy)

    def check_track(self, track):
        """A stored track must have been fitted with the errors of this configuration: its stored chi2/dof comes from
        that fit, while the pulls and the alignment fits use these errors."""
        errs = getattr(track, "errors", None)
        if errs is None or len(errs) == 0:
            return
        nvtx = len(errs) - len(track.detectors)
        for i, det in enumerate(track.detectors):
            ex, ey = float(errs[nvtx + i][0]), float(errs[nvtx + i][1])
            cx, cy = self.x(track.trkcls[det]), self.y(track.trkcls[det])
            if abs(ex - cx) > 1e-9 or abs(ey - cy) > 1e-9:
                raise WTrackerError(
                    f"a stored track was fitted with hit errors ex,ey = {ex*1e3:.2f},{ey*1e3:.2f} um on {det}, but this "
                    f"configuration gives {cx*1e3:.2f},{cy*1e3:.2f} um (use_const_clserr_for_algnmnt={self.const}, "
                    f"use_large_clserr_for_algnmnt={self.large}). Its stored chi2/dof would not match the pulls and the "
                    f"alignment fits: reconstruct again with this configuration, or set the error the reconstruction used.")


def candidate(detectors, x, y, z, ex, ey, cfg, vertex=False, skip=()):
    """The fit points as 3 x N arrays (points, errors): the vertex first (with vertex), then the chips in order."""
    px, py, pz, qx, qy, qz = [], [], [], [], [], []
    if vertex:
        px, py, pz = [cfg["xVtx"]], [cfg["yVtx"]], [cfg["zVtx"]]
        qx, qy, qz = [cfg["exVtx"]], [cfg["eyVtx"]], [cfg["ezVtx"]]
    for det in detectors:
        if det in skip:
            continue
        px.append(x[det]); py.append(y[det]); pz.append(z[det])
        qx.append(ex[det]); qy.append(ey[det]); qz.append(cfg["ezCls"])
    return np.array([px, py, pz]), np.array([qx, qy, qz])


def as_rows(points, errors):
    """3 x N -> N x 3 (the layout of Track.points and Track.errors)."""
    return np.array([[points[0][i], points[1][i], points[2][i]] for i in range(len(points[0]))]), \
        np.array([[errors[0][i], errors[1][i], errors[2][i]] for i in range(len(points[0]))])


class TrackFitter:
    """fit_method (FIT): SVD, CHI2 or MLE."""

    def __init__(self, cfg, geo):
        self.cfg = cfg
        self.geo = geo
        self.material = Material(cfg, geo)
        self.errors = ClusterErrors(cfg)

    # -------------------------------------------------------------- the fits on a point list
    def fit_points(self, points, errors, clusters=None, method=None):
        """points, errors: 3 x N (vertex first). clusters: the clusters behind the non-vertex points (for the MLE
        material). Returns a dict with chisq, ndof, nll, theta2, direction, centroid, params, paramerr, paramcov,
        success, and the points/errors as N x 3 rows."""
        cfg = self.cfg
        method = method or cfg["fit_method"]
        r = dict(chisq=None, ndof=None, nll=None, theta2=None, direction=None, centroid=None, params=None,
                 paramerr=None, paramcov=None, success=None)
        if method == "SVD":
            rows, erows = as_rows(points, errors)
            r["chisq"], r["ndof"], r["direction"], r["centroid"] = lines.fit_svd(rows, erows)
            r["params"] = G.pars_from_centroid_and_direction(r["centroid"], r["direction"])
            r["success"] = True
            r["points"], r["errors"] = rows, erows
            return r
        x, y, z = points[0], points[1], points[2]
        ex, ey, ez = errors[0], errors[1], errors[2]
        if method == "CHI2":
            params, parerr, parcov, chisq, ndof, success = lines.fit_chi2(x, y, z, ex, ey, ez, None)
        elif method == "MLE":
            xX0 = self.material.clusters_xX0(clusters, nvtx=len(points[0]) - len(clusters))
            params, parerr, parcov, nll, chisq, ndof, success = lines.fit_mle(
                x, y, z, ex, ey, ez, self.material, cfg["fit_theta2_pMeV"], fixtheta2=cfg["fit_fixtheta2"],
                chi2_with_theta2=cfg["fit_chi2_with_theta2"], xX0=xX0)
            r["theta2"], r["nll"] = np.exp(params[4]), nll
        else:
            raise WTrackerError(f"unknown fit_method {method!r}")
        r.update(chisq=chisq, ndof=ndof, params=params, paramerr=parerr, paramcov=parcov, success=success)
        r["direction"], r["centroid"] = self._direction_centroid(params)
        r["points"], r["errors"] = as_rows(points, errors)
        return r

    def _direction_centroid(self, params):
        z0, z1 = self.cfg["world"]["z"][0], self.cfg["world"]["z"][1]
        x0, y0, zz0 = G.line(z0, params)
        x1, y1, zz1 = G.line(z1, params)
        xm, ym, zm = G.line((z1 - z0) / 2., params)
        return [x1 - x0, y1 - y0, zz1 - zz0], [xm, ym, zm]

    # -------------------------------------------------------------- a seed
    def fit_seed(self, seed, clusters) -> Track:
        """Fit a TrackSeed (its clusters in `clusters` = {det: [Cls]}) into a Track."""
        ex, ey = self.errors.of_seed(seed)
        points, errors = candidate(seed.detectors, seed.x, seed.y, seed.z, ex, ey, self.cfg, vertex=self.cfg["doVtx"])
        cls = [clusters[det][seed.clsids[det]] for det in seed.detectors]
        r = self.fit_points(points, errors, cls)
        trkcls = {det: clusters[det][icls] for det, icls in seed.clsids.items()}
        track = Track(seed.tunnelid, seed.detectors, trkcls, r["points"], r["errors"], r["chisq"], r["ndof"], r["nll"],
                      r["theta2"], r["direction"], r["centroid"], r["params"], r["paramerr"], r["paramcov"], r["success"],
                      seed.hough_coords, seed.nintersections)
        if self.cfg["fit_kalman"]:
            track.kalman = self.kalman_track(track)
        return track

    def kalman_track(self, track):
        """The Kalman fit (fitting/kalman.py) of a track's clusters, with the errors and material of the main fit
        and the momentum fit_kalman_pMeV. A vertex point is not used. Its arrays follow track.detectors."""
        cls = [track.trkcls[d] for d in track.detectors]
        return kalman_fit([c.xTnoGmm for c in cls], [c.yTnoGmm for c in cls], [c.zTnoGmm for c in cls],
                          [self.errors.x(c) for c in cls], [self.errors.y(c) for c in cls], self.material,
                          self.cfg["fit_kalman_pMeV"], self.material.clusters_xX0(cls))

    # -------------------------------------------------------------- unbiased residuals
    def loo_track(self, track) -> dict:
        """{det: (rx, ry, vx, vy)}: the leave-one-out residuals of every hit of a track in the TnoG frame, with the
        errors and the material of the fit, and the scattering term only if the stored chi2 has it."""
        dets = list(track.detectors)
        cls = [track.trkcls[d] for d in dets]
        th2 = float(getattr(track, "theta2", 0.)) if self.cfg["fit_chi2_with_theta2"] else 0.
        rx, ry, vx, vy = loo_residuals([c.xTnoGmm for c in cls], [c.yTnoGmm for c in cls], [c.zTnoGmm for c in cls],
                                       [self.errors.x(c) for c in cls], [self.errors.y(c) for c in cls],
                                       self.material, self.material.clusters_xX0(cls), th2)
        return {d: (rx[i], ry[i], vx[i], vy[i]) for i, d in enumerate(dets)}
