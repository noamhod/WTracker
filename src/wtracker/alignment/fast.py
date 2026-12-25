# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The alignment cost for all tracks at once, without a minimizer per track (port of tracker_lib/fast_alignment.py).

The sum over the tracks of min over the line of -2lnL, with the same likelihood as the MLE track fit with theta2
fixed: V = diag(e^2) + theta2*C + 1e-9, per axis,
    -2lnL = r^T V^-1 r + ln|V| ,   r = hits - (a + b*z).
With V fixed this is linear in (a, b), so the best line is the exact weighted least-squares solution:
    min = h^T V^-1 h - u^T (X^T V^-1 X)^-1 u ,   u = X^T V^-1 h ,   X = (1, z)
(the MLE track fit finds the same minimum numerically, ~5 ms per track).
"""
from __future__ import annotations

import numpy as np

from .. import geometry as G
from ..fitting.lines import MaxLogTheta2, MinLogTheta2

EPS = 1e-9  # the regularization term of the MLE track fit


def tilt_about(x, y, z, xc, yc, zc, ax, ay):
    """The hits rotated about their chip centre (xc, yc, zc) by the tilts ax (about x), ay (about y), as the
    geometry's alignment does."""
    u, v, w = G.tilt(ax, ay, x - xc, y - yc, z - zc)
    return xc + u, yc + v, zc + w


class TrackBatch:
    """tracks: list of (dets, coords, layers): coords columns x, y, z, ex, ey, x/X0, and the hit's chip centre xc, yc,
    zc (columns 6-8, for the tilts); layers: the MSLayers of the track with fit_material_layers, else None.
    det_map: aligned detector -> parameter index; the other detectors do not move. material: fitting.Material."""

    def __init__(self, tracks, det_map, cfg, material):
        self.cfg = cfg
        self.npar = len(det_map)
        self.ntrk = len(tracks)
        self.theta2 = float(np.exp(np.clip(material.highland_log_theta_sq(p_MeV=cfg["fit_theta2_pMeV"]),
                                           MinLogTheta2, MaxLogTheta2)))
        self.groups = []  # one group per number of planes
        sizes = np.array([len(trk[0]) for trk in tracks])
        for n in np.unique(sizes):
            rows = np.where(sizes == n)[0]
            c = np.array([tracks[i][1] for i in rows], dtype=float)
            idx = np.array([[det_map.get(d, self.npar) for d in tracks[i][0]] for i in rows])  # npar = not moved
            w = material.scattering_weights(c[:, :, 5])
            cen = (c[:, :, 6], c[:, :, 7], c[:, :, 8]) if c.shape[2] > 8 else None
            self.groups.append({"rows": rows, "n": int(n), "idx": idx, "x": c[:, :, 0], "y": c[:, :, 1], "z": c[:, :, 2],
                                "ex2": c[:, :, 3] ** 2, "ey2": c[:, :, 4] ** 2, "cen": cen, "sw": np.sqrt(w),
                                "low": np.tril(np.ones((n, n)), -1), "fixedV": None, "fixedM": None,
                                "layers": self._layers([tracks[i] for i in rows], det_map)})

    def _layers(self, tracks, det_map):
        """The layers of all tracks, padded with weight 0 to the same number. A layer moves in z with its chip."""
        if tracks[0][2] is None:
            return None
        L = [trk[2] for trk in tracks]
        m = max(len(lay.z) for lay in L)

        def pad(v, fill):
            return np.array([list(a) + [fill] * (m - len(a)) for a in v])
        return {"z": pad([lay.z + trk[1][0, 2] for lay, trk in zip(L, tracks)], 0.), "sw": np.sqrt(pad([lay.w for lay in L], 0.)),
                "idx": pad([[det_map.get(d, self.npar) for d in lay.det] for lay in L], self.npar),
                "fx": np.array([lay.fx for lay in L])[:, None, None], "fy": np.array([lay.fy for lay in L])[:, None, None]}

    def _covariances(self, g, z, dz):
        """(Cx, Cy) * theta2 of every track."""
        if g["layers"] is not None:  # as fitting.covariance.scattering_structure
            lay = g["layers"]
            A = np.clip(z[:, :, None] - (lay["z"] + dz[lay["idx"]])[:, None, :], 0., None) * lay["sw"][:, None, :]
            C = self.theta2 * (A @ A.transpose(0, 2, 1))
            return lay["fx"] * C, lay["fy"] * C
        # C_ij = sum_{k<i,j} w_k (z_i-z_k)(z_j-z_k) = A A^T, as fitting.covariance.build_covariance_matrix_structure
        A = (z[:, :, None] - z[:, None, :]) * g["low"] * g["sw"][:, None, :]
        C = self.theta2 * (A @ A.transpose(0, 2, 1))
        return C, C

    @staticmethod
    def _inverse(V):
        return np.linalg.inv(V), np.linalg.slogdet(V)[1]

    @staticmethod
    def _project(Vi, z):
        """M = V^-1 - V^-1 X (X^T V^-1 X)^-1 X^T V^-1, so that min over the line of r^T V^-1 r = h^T M h."""
        X = np.stack([np.ones_like(z), z - z[:, :1]], axis=2)  # pivot at the first plane
        ViX = Vi @ X
        XVX = X.transpose(0, 2, 1) @ ViX
        a, b, d = XVX[:, 0, 0], XVX[:, 0, 1], XVX[:, 1, 1]
        inv = np.stack([np.stack([d, -b], 1), np.stack([-b, a], 1)], 1) / (a * d - b * b)[:, None, None]
        return Vi - ViX @ inv @ ViX.transpose(0, 2, 1)

    @staticmethod
    def _params(dx, dy, dt, dz, ax, ay):
        """One entry per aligned detector, plus a 0 for the detectors that do not move. No tilts: None."""
        dx, dy, dt, dz = [np.append(np.asarray(p, dtype=float), 0.) for p in (dx, dy, dt, dz)]
        if ax is None and ay is None:
            return dx, dy, dt, dz, None, None
        ax, ay = [np.append(np.asarray(p if p is not None else np.zeros(len(dx) - 1), dtype=float), 0.) for p in (ax, ay)]
        if not (np.any(ax != 0) or np.any(ay != 0)):
            return dx, dy, dt, dz, None, None
        return dx, dy, dt, dz, ax, ay

    @staticmethod
    def _hits(g, dx, dy, dt, dz, ax, ay):
        """The hits with the constants: the tilts about the chip centre, then the rotation about z, the shifts and dz.
        Returns x, y, the z of the line fit, and the z of the scattering covariance: the tilts move the hits along z
        for the line only, the lever arms stay at the incoming z (a tilt of a few mrad changes them by <0.1%), so
        ln|V| does not depend on the tilts and cannot pull them."""
        i = g["idx"]
        x, y, zt = g["x"], g["y"], g["z"]
        if ax is not None:
            if g["cen"] is None:
                raise ValueError("tilts need the chip centres in coords columns 6-8")
            x, y, zt = tilt_about(x, y, zt, *g["cen"], ax[i], ay[i])
        c, s = np.cos(dt)[i], np.sin(dt)[i]
        return x * c - y * s + dx[i], x * s + y * c + dy[i], zt + dz[i], g["z"] + dz[i]

    def nll(self, dx, dy, dt, dz, ax=None, ay=None):
        """-2lnL of every track at its best line, for the given constants (one entry per aligned detector)."""
        dx, dy, dt, dz, ax, ay = self._params(dx, dy, dt, dz, ax, ay)
        out = np.zeros(self.ntrk)
        moved = np.any(dz != 0)  # V depends on the constants only through dz
        tilted = ax is not None  # the line's z depends on the tilts
        for g in self.groups:
            x, y, zl, zv = self._hits(g, dx, dy, dt, dz, ax, ay)
            if moved or g["fixedV"] is None:
                Cx, Cy = self._covariances(g, zv, dz)
                Id = np.eye(g["n"])
                Vix, lx = self._inverse(Cx + (g["ex2"] + EPS)[:, :, None] * Id)
                Viy, ly = self._inverse(Cy + (g["ey2"] + EPS)[:, :, None] * Id)
                if not moved:
                    g["fixedV"] = (Vix, lx, Viy, ly)
            else:
                Vix, lx, Viy, ly = g["fixedV"]
            if moved or tilted or g["fixedM"] is None:
                Mx, My = self._project(Vix, zl), self._project(Viy, zl)
                if not moved and not tilted:
                    g["fixedM"] = (Mx, My)
            else:
                Mx, My = g["fixedM"]
            out[g["rows"]] = np.einsum("ti,tij,tj->t", x, Mx, x) + lx + np.einsum("ti,tij,tj->t", y, My, y) + ly
        return out

    def refit(self, dx, dy, dt, dz, ax=None, ay=None):
        """chi2, ndof, -2lnL of every track at its best line, as the MLE track fit with theta2 fixed gives them: the
        chi2 has the scattering term only with fit_chi2_with_theta2, otherwise the cluster errors only."""
        nll = self.nll(dx, dy, dt, dz, ax, ay)
        chi2 = np.zeros(self.ntrk)
        ndof = np.zeros(self.ntrk, dtype=int)
        with_theta2 = self.cfg["fit_chi2_with_theta2"]
        dx, dy, dt, dz, ax, ay = self._params(dx, dy, dt, dz, ax, ay)
        for g in self.groups:
            Id = np.eye(g["n"])
            hx, hy, zl, zv = self._hits(g, dx, dy, dt, dz, ax, ay)
            Cx, Cy = self._covariances(g, zv, dz)
            X = np.stack([np.ones_like(zl), zl - zl[:, :1]], axis=2)
            for h, e2, C in ((hx, g["ex2"], Cx), (hy, g["ey2"], Cy)):
                Vi = np.linalg.inv(C + (e2 + EPS)[:, :, None] * Id)
                XtV = X.transpose(0, 2, 1) @ Vi
                r = h[:, :, None] - X @ np.linalg.solve(XtV @ X, XtV @ h[:, :, None])
                V0 = (C if with_theta2 else 0.) + e2[:, :, None] * Id
                chi2[g["rows"]] += (r * np.linalg.solve(V0, r)).sum(axis=(1, 2))
            ndof[g["rows"]] = 2 * g["n"] - 4
        return chi2, ndof, nll
