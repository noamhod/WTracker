# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The material model of the MLE fit (port of the material part of tracker_lib/mle_fit.py).

theta2 of the fit is that of one full chip (FIT.fit_material_full x/X0) at the fit momentum; a plane with more
material scatters more, by the ratio of the Highland angles (scattering_weights). With fit_material_layers every
layer the track crosses between its first and last hit gets its own scatterer (MSLayers): the chips it hit, the
chips it crossed without a hit, the boards where the track is outside their opening, and the air.
"""
from __future__ import annotations

import numpy as np

X0_Si = 93.7       # mm
Thickness = 0.05   # mm (sensor thickness)


def highland_theta_p(x_x0):
    """theta*p [MeV] = 13.6 sqrt(x/X0) [1 + 0.038 ln(x/X0)] for one plane of total x/X0."""
    return 13.6 * np.sqrt(x_x0) * (1 + 0.038 * np.log(x_x0))


class Material:
    def __init__(self, cfg, geo):
        self.cfg = cfg
        self.geo = geo
        self._frames = None

    @property
    def full(self):
        return self.cfg["fit_material"]["full"]

    def highland_log_theta_sq(self, p_MeV):
        """ln(theta^2) of one full chip at momentum p_MeV: the starting value of the fit's theta2 parameter."""
        theta_rms = highland_theta_p(self.full) / p_MeV
        return np.log(theta_rms ** 2)

    def plane_xX0(self, row):
        """x/X0 of a plane crossed at chip-frame row `row`: the full chip, plus fit_material_extra on fit_material_rows."""
        m = self.cfg["fit_material"]
        if m["rows"] is not None and m["rows"][0] <= row <= m["rows"][1]:
            return m["full"] + m["extra"]
        return m["full"]

    def clusters_xX0(self, clusters, nvtx=0):
        """Per-point x/X0 in the fit's point order (a vertex first, with the full-chip value); with
        fit_material_layers the MSLayers of the track instead."""
        if self.cfg["fit_material_layers"]:
            return MSLayers(self, clusters, nvtx)
        m = self.cfg["fit_material"]
        return np.array([m["full"]] * nvtx + [self.plane_xX0(c.y) for c in clusters])

    def scattering_weights(self, xX0):
        """theta_k^2 / theta^2 per plane (Highland's p cancels); None: all planes alike."""
        if xX0 is None:
            return None
        ref = highland_theta_p(self.full)
        return (highland_theta_p(np.asarray(xX0, dtype=float)) / ref) ** 2

    def chip_frames(self):
        """Per chip: lab z of the chip and of its board, and the lab (x, y) -> chip frame (long, short side, mm from
        the chip centre) map."""
        if self._frames is None:
            cfg, geo = self.cfg, self.geo
            frames = {}
            for det in cfg["detectors"]:
                r0, ru, rv = [np.array(geo.undo_global_offsets(geo.to_lab(p, det))) for p in ([0., 0., 0.], [1., 0., 0.], [0., 1., 0.])]
                J = np.linalg.inv(np.column_stack([(ru - r0)[:2], (rv - r0)[:2]]))
                frames[det] = {"z": r0[2], "zboard": r0[2] + cfg["fit_board"]["dz"][cfg["det2stvchp"][det][0]], "r0": r0[:2], "J": J}
            self._frames = frames
        return self._frames


class MSLayers:
    """Every layer a track crosses between its first and last hit (fit_material_layers = 1).
    z: the layer's z relative to the first cluster; w: theta^2 of the layer / theta^2 of one full chip (Highland with
    the log of the WHOLE path, and the longer path of inclined tracks); fx, fy: from the scattering angle to the
    slopes x/z, y/z of an inclined track; det: the chip the layer moves with in the alignment (None for air);
    i0: the index of the first cluster among the fit's points."""
    __slots__ = ("z", "w", "fx", "fy", "det", "xX0", "i0")

    def __init__(self, material: Material, clusters, nvtx=0):
        cfg = material.cfg
        full, board, chip = cfg["fit_material"]["full"], cfg["fit_board"], (cfg["chipX"] / 2., cfg["chipY"] / 2.)
        x, y, z = np.array([[c.xTnoGmm, c.yTnoGmm, c.zTnoGmm] for c in clusters]).T
        o = np.argsort(z, kind="stable")
        xs, ys, zs = x[o], y[o], z[o]
        hit = {c.det for c in clusters}
        lay = [(c.zTnoGmm, full, c.det) for c in clusters]
        for det, f in material.chip_frames().items():
            for zl in ((f["zboard"],) if det in hit else (f["z"], f["zboard"])):
                if not zs[0] < zl < zs[-1]:
                    continue
                u, v = f["J"] @ (np.interp(zl, zs, xs) - f["r0"][0], np.interp(zl, zs, ys) - f["r0"][1])
                if zl == f["z"]:  # a chip without a hit
                    if abs(u) < chip[0] and abs(v) < chip[1]:
                        lay.append((zl, full, det))
                    continue
                h = board["hole"]
                if abs(u) < board["half"][0] and abs(v) < board["half"][1] and not (h[0] < u < h[1] and h[2] < v < h[3]):
                    lay.append((zl, board["xX0"], det))
        if cfg["fit_air_X0"] > 0:  # a gap of length L as two thin layers at +-L/sqrt(12) from its middle
            for a, b in zip(zs[:-1], zs[1:]):
                lay += [((a + b) / 2. + s * (b - a) / np.sqrt(12.), (b - a) / 2. / cfg["fit_air_X0"], None) for s in (-1, 1)]
        dz = z - z.mean()
        szz = (dz ** 2).sum()
        mx, my = ((dz * x).sum() / szz, (dz * y).sum() / szz) if szz > 0 else (0., 0.)
        s2 = 1. + mx ** 2 + my ** 2
        self.z = np.array([l[0] for l in lay]) - z[0]
        self.xX0 = np.array([l[1] for l in lay]) * np.sqrt(s2)
        self.det = [l[2] for l in lay]
        self.w = self.xX0 * (13.6 * (1 + 0.038 * np.log(self.xX0.sum())) / highland_theta_p(full)) ** 2
        self.fx = s2 * (1. + mx ** 2)
        self.fy = s2 * (1. + my ** 2)
        self.i0 = nvtx
