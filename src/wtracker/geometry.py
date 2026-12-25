# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Detector geometry: where the chips are in the lab frame, the alignment transforms, and straight-line helpers.

Frames (all lengths in mm, angles in rad):
- chip frame: the chip centre is the origin, x/y along the chip, z = 0 on the chip plane;
- "noG" frame: the lab frame without the global offsets (x/y/zGlobalOffset). Clusters and track fits live here;
- lab frame: noG plus the global offsets.

A port of the old tracker_lib/utils.py. The arithmetic is kept operation by operation, so the results are
bit-identical to the old code (tests/legacy/test_geometry.py). Unlike the old functions, nothing here modifies its
input lists.
"""
from __future__ import annotations

import math

import numpy as np

from .errors import WTrackerError


class GeometryError(WTrackerError):
    pass


# ----------------------------------------------------------------------------- straight lines
# A track is the line x = p0x + p1x*z, y = p0y + p1y*z: params = [p0x, p1x, p0y, p1y].

def line(t, params):
    """The point of the line at z = t."""
    x = params[0] + params[1] * t
    y = params[2] + params[3] * t
    z = t
    return x, y, z


def yofx(r1, r2, x):
    """y at x on the line through r1 and r2."""
    dx = r2[0] - r1[0]
    dy = r2[1] - r1[1]
    if dx == 0:
        raise GeometryError(f"yofx: the line through {r1} and {r2} has dx = 0")
    a = dy / dx
    b = r1[1] - a * r1[0]
    return a * x + b


def xofz(r1, r2, z):
    dz = r2[2] - r1[2]
    dx = r2[0] - r1[0]
    if dz == 0:
        raise GeometryError(f"xofz: the line through {r1} and {r2} has dz = 0")
    a = dx / dz
    b = r1[0] - a * r1[2]
    return a * z + b


def yofz(r1, r2, z):
    dz = r2[2] - r1[2]
    dy = r2[1] - r1[1]
    if dz == 0:
        raise GeometryError(f"yofz: the line through {r1} and {r2} has dz = 0")
    a = dy / dz
    b = r1[1] - a * r1[2]
    return a * z + b


def xyofz(r1, r2, z):
    return xofz(r1, r2, z), yofz(r1, r2, z)


def pars_from_points(kA, kB, zA, zB):
    """(intercept, slope) of k(z) through (zA, kA) and (zB, kB)."""
    p1 = (kB - kA) / (zB - zA)
    p0 = kA - p1 * zA
    return p0, p1


def pars_from_centroid_and_direction(centroid, direction):
    """The line params [p0x, p1x, p0y, p1y] through the centroid along the direction."""
    rA = [centroid[0], centroid[1], centroid[2]]
    rB = [centroid[0] + direction[0], centroid[1] + direction[1], centroid[2] + direction[2]]
    p0x, p1x = pars_from_points(rA[0], rB[0], rA[2], rB[2])
    p0y, p1y = pars_from_points(rA[1], rB[1], rA[2], rB[2])
    return [p0x, p1x, p0y, p1y]


def r1r2(direction, centroid):
    """Two points of the line: the centroid and centroid + direction."""
    r1 = [centroid[0], centroid[1], centroid[2]]
    r2 = [centroid[0] + direction[0], centroid[1] + direction[1], centroid[2] + direction[2]]
    return r1, r2


def rotate(theta, x, y):
    """Rotation by theta in the x-y plane."""
    xr = x * math.cos(theta) - y * math.sin(theta)
    yr = x * math.sin(theta) + y * math.cos(theta)
    return xr, yr


def tilt(ax, ay, x, y, z):
    """Rotate (x, y, z) about the origin: first about x by ax, then about y by ay (right-handed, as the stave's
    thetax/thetay): ax > 0 lifts +y towards +z, ay > 0 lowers +x towards -z. Floats or numpy arrays."""
    ca, sa = np.cos(ax), np.sin(ax)
    y, z = y * ca - z * sa, y * sa + z * ca
    cb, sb = np.cos(ay), np.sin(ay)
    x, z = x * cb + z * sb, -x * sb + z * cb
    return x, y, z


def apply_stave_move(r, move):
    """r -> R*(r-P) + P + D, written as r + (R-1)*(r-P) + D so a small move only adds a small correction.
    move = {"M": R-1, "P": pivot, "D": shift} (see config.resolve.build_map)."""
    M, P, D = move["M"], move["P"], move["D"]
    d = [r[0] - P[0], r[1] - P[1], r[2] - P[2]]
    return [r[i] + M[i][0] * d[0] + M[i][1] * d[1] + M[i][2] * d[2] + D[i] for i in range(3)]


def _rotate_xzy(v, tx, ty, tz):
    """Rotate about x, then z, then y (the order of the old code), written out as the old code did."""
    Rx = [[1, 0, 0], [0, math.cos(tx), -math.sin(tx)], [0, math.sin(tx), math.cos(tx)]]
    Ry = [[math.cos(ty), 0, math.sin(ty)], [0, 1, 0], [-math.sin(ty), 0, math.cos(ty)]]
    Rz = [[math.cos(tz), -math.sin(tz), 0], [math.sin(tz), math.cos(tz), 0], [0, 0, 1]]
    vx = [0, 0, 0]
    vx[0] = Rx[0][0] * v[0] + Rx[0][1] * v[1] + Rx[0][2] * v[2]
    vx[1] = Rx[1][0] * v[0] + Rx[1][1] * v[1] + Rx[1][2] * v[2]
    vx[2] = Rx[2][0] * v[0] + Rx[2][1] * v[1] + Rx[2][2] * v[2]
    vz = [0, 0, 0]
    vz[0] = Rz[0][0] * vx[0] + Rz[0][1] * vx[1] + Rz[0][2] * vx[2]
    vz[1] = Rz[1][0] * vx[0] + Rz[1][1] * vx[1] + Rz[1][2] * vx[2]
    vz[2] = Rz[2][0] * vx[0] + Rz[2][1] * vx[1] + Rz[2][2] * vx[2]
    vy = [0, 0, 0]
    vy[0] = Ry[0][0] * vz[0] + Ry[0][1] * vz[1] + Ry[0][2] * vz[2]
    vy[1] = Ry[1][0] * vz[0] + Ry[1][1] * vz[1] + Ry[1][2] * vz[2]
    vy[2] = Ry[2][0] * vz[0] + Ry[2][1] * vz[1] + Ry[2][2] * vz[2]
    return vy


# ----------------------------------------------------------------------------- the detector
class Geometry:
    """Chip placement and alignment of one configuration (a wtracker.config.Config or its map)."""

    def __init__(self, cfg):
        self.cfg = cfg

    # --- chips
    @property
    def detectors(self) -> list:
        return self.cfg["detectors"]

    def align(self, det, x, y, z=0.):
        """The chip's alignment correction, in its frame: rotation about z, the optional tilts (rotations about the
        lab x and y axes through the chip centre), then the shifts."""
        m = self.cfg["misalignment"][det]
        x, y = rotate(m["theta"], x, y)
        ax, ay = m.get("tiltx", 0.), m.get("tilty", 0.)
        if ax != 0 or ay != 0:
            x, y, z = tilt(ax, ay, x, y, z)
        x = x + m["dx"]
        y = y + m["dy"]
        z = z + m.get("dz", 0.)
        return x, y, z

    def to_lab(self, v, det, aligned=True):
        """A point of the chip plane (v[2] is ignored: the chip frame has no z) in the lab frame: the stave's lab
        rotation, the chip alignment, the chip offsets, the stave move (stave-to-stave alignment) and the global
        offsets. (old: utils.transform_to_real_space)"""
        cfg = self.cfg
        v = [v[0], v[1], 0]
        stave = cfg["det2stvchp"][det][0]
        r = _rotate_xzy(v, cfg["thetax"][stave], cfg["thetay"][stave], cfg["thetaz"][stave])
        if aligned:
            r[0], r[1], r[2] = self.align(det, r[0], r[1], r[2])
        move = cfg["stave_move"][stave]
        if not aligned or not move["on"]:
            r[0] += (cfg["offsets_x"][det] + cfg["xGlobalOffset"])
            r[1] += (cfg["offsets_y"][det] + cfg["yGlobalOffset"])
            r[2] += (cfg["offsets_z"][det] + cfg["zGlobalOffset"])
            return r
        # the rigid stave move is about its pivot in the noG frame: after the chip offsets, before the global ones
        r[0] += cfg["offsets_x"][det]
        r[1] += cfg["offsets_y"][det]
        r[2] += cfg["offsets_z"][det]
        r = apply_stave_move(r, move)
        r[0] += cfg["xGlobalOffset"]
        r[1] += cfg["yGlobalOffset"]
        r[2] += cfg["zGlobalOffset"]
        return r

    def to_noG(self, v, det, aligned=True):
        """As to_lab, without the global offsets."""
        return self.undo_global_offsets(self.to_lab(v, det, aligned))

    def undo_global_offsets(self, r):
        cfg = self.cfg
        return [r[0] - cfg["xGlobalOffset"], r[1] - cfg["yGlobalOffset"], r[2] - cfg["zGlobalOffset"]]

    def chip_bounds_noG(self, det):
        """The chip's active area in the noG frame: (xmin, xmax, ymin, ymax, z of the chip centre)."""
        cfg = self.cfg
        rT00 = self.to_noG([-cfg["chipX"] / 2., -cfg["chipY"] / 2., 0], det)
        rT11 = self.to_noG([+cfg["chipX"] / 2., +cfg["chipY"] / 2., 0], det)
        rz = self.to_noG([0, 0, cfg["rdetectors"][det][2]], det)
        return (min(rT00[0], rT11[0]), max(rT00[0], rT11[0]), min(rT00[1], rT11[1]), max(rT00[1], rT11[1]), rz[2])

    def layer_overlaps_noG(self) -> dict:
        """{layer: (xmin, xmax, ymin, ymax)}: the area covered by more than one chip of the same tandem layer (the
        stave overlap). Layers with one chip, or whose chips do not overlap, are left out."""
        cfg = self.cfg
        lyrdets: dict = {}
        for det in cfg["detectors"]:
            lyrdets.setdefault(cfg["det2tdm"][det], []).append(det)
        ovl = {}
        for lyr, dets in lyrdets.items():
            if len(dets) < 2:
                continue
            b = [self.chip_bounds_noG(d) for d in dets]
            xmin = max(x[0] for x in b)
            xmax = min(x[1] for x in b)
            ymin = max(x[2] for x in b)
            ymax = min(x[3] for x in b)
            if xmax > xmin and ymax > ymin:
                ovl[lyr] = (xmin, xmax, ymin, ymax)
        return ovl

    def chips_2d(self) -> dict:
        """{det: 4x2 array}: the chip outlines (x, y) in the lab frame."""
        cfg = self.cfg
        chips = {}
        for det in cfg["detectors"]:
            rT00 = self.to_lab([-cfg["chipX"] / 2., -cfg["chipY"] / 2., 0], det)
            rT11 = self.to_lab([+cfg["chipX"] / 2., +cfg["chipY"] / 2., 0], det)
            xmin, xmax = min(rT00[0], rT11[0]), max(rT00[0], rT11[0])
            ymin, ymax = min(rT00[1], rT11[1]), max(rT00[1], rT11[1])
            chips[det] = np.array([[xmin, ymin], [xmin, ymax], [xmax, ymax], [xmax, ymin]])
        return chips

    def chips_3d(self) -> list:
        """The chip outlines as 4x3 arrays (x, y, z) in the lab frame, in detector order (for 3D drawings)."""
        cfg = self.cfg
        verts = []
        for det in cfg["detectors"]:
            rT00 = self.to_lab([-cfg["chipX"] / 2., -cfg["chipY"] / 2., cfg["rdetectors"][det][2]], det)
            rT11 = self.to_lab([+cfg["chipX"] / 2., +cfg["chipY"] / 2., cfg["rdetectors"][det][2]], det)
            xmin, xmax = min(rT00[0], rT11[0]), max(rT00[0], rT11[0])
            ymin, ymax = min(rT00[1], rT11[1]), max(rT00[1], rT11[1])
            z = rT00[2]
            verts.append(np.array([[xmin, ymin, z], [xmin, ymax, z], [xmax, ymax, z], [xmax, ymin, z]]))
        return verts

    # --- beam-line elements (E320). The window and the pipe are optional (WORLD.world_*): absent, they are not drawn
    @property
    def has_window(self) -> bool:
        return "zWindow" in self.cfg

    @property
    def has_pipe(self) -> bool:
        return "Rpipe" in self.cfg and "yWindowMin" in self.cfg

    def window_bounds(self):
        """(xmin, xmax, ymin, ymax) of the vacuum window; None without a window."""
        cfg = self.cfg
        if not self.has_window:
            return None
        return (cfg["xWindow"] - cfg["xWindowWidth"] / 2., cfg["xWindow"] + cfg["xWindowWidth"] / 2.,
                cfg["yWindowMin"], cfg["yWindowMin"] + cfg["yWindowHeight"])

    @property
    def has_dipole(self) -> bool:
        return "zDipoleExit" in self.cfg

    def dipole_exit_bounds(self):
        """(xmin, xmax, ymin, ymax) of the dipole exit aperture; None without a dipole."""
        cfg = self.cfg
        if not self.has_dipole:
            return None
        return cfg["xDipoleExitMin"], cfg["xDipoleExitMax"], cfg["yDipoleExitMin"], cfg["yDipoleExitMax"]

    def dipole_flange_bounds(self):
        """(xmin, xmax, ymin, ymax) of the flange aperture; None without a dipole."""
        cfg = self.cfg
        if not self.has_dipole:
            return None
        return cfg["xFlangeMin"], cfg["xFlangeMax"], cfg["yFlangeMin"], cfg["yFlangeMax"]

    def window_outline(self) -> list:
        cfg = self.cfg
        if not self.has_window:
            return []
        z, w, h, x, y = cfg["zWindow"], cfg["xWindowWidth"], cfg["yWindowHeight"], cfg["xWindow"], cfg["yWindowMin"]
        return [np.array([[x - w / 2., y, z], [x - w / 2., y + h, z], [x + w / 2., y + h, z], [x + w / 2., y, z]])]

    def dipole_outline(self) -> list:
        cfg = self.cfg
        if not self.has_dipole:
            return []
        z = cfg["zDipoleExit"]
        x0, x1, y0, y1 = cfg["xDipoleExitMin"], cfg["xDipoleExitMax"], cfg["yDipoleExitMin"], cfg["yDipoleExitMax"]
        return [np.array([[x0, y0, z], [x0, y1, z], [x1, y1, z], [x1, y0, z]])]

    # --- global alignment (a rotation + shift of everything, from [GLOBALIGNMENT])
    def _global(self):
        c = self.cfg
        return (c["global_corr_thetax"], c["global_corr_thetay"], c["global_corr_thetaz"],
                c["global_corr_dx"], c["global_corr_dy"], c["global_corr_dz"])

    def global_alignment_to_point(self, v, skip=False):
        """A point with the global alignment applied (unchanged when it is zero, or with skip=True: the old
        ismultiproc flag)."""
        tx, ty, tz, dx, dy, dz = self._global()
        if tx + ty + tz + dx + dy + dz == 0 or skip:
            return v
        r = _rotate_xzy(v, tx, ty, tz)
        r[0] += dx
        r[1] += dy
        r[2] += dz
        return r

    def global_alignment_to_line(self, direction, centroid, skip=False):
        """A track's (direction, centroid) with the global alignment applied: R = Rz Ry Rx, then the shift."""
        tx, ty, tz, dx, dy, dz = self._global()
        if tx + ty + tz + dx + dy + dz == 0 or skip:
            return direction, centroid
        cx, sx = np.cos(tx), np.sin(tx)
        cy, sy = np.cos(ty), np.sin(ty)
        cz, sz = np.cos(tz), np.sin(tz)
        Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
        Ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
        Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
        R = Rz @ Ry @ Rx
        T = np.array([dx, dy, dz])
        return R @ direction, (R @ centroid) + T

    # --- tracks and chips
    def track_at_det(self, det, params):
        """Where the line `params` crosses the z of the chip centre (lab frame)."""
        rT = self.to_lab([0, 0, self.cfg["rdetectors"][det][2]], det)
        return line(rT[2], params)

    def track_at_det_noG(self, det, params):
        return tuple(self.undo_global_offsets(list(self.track_at_det(det, params))))

    def track_at_extremes(self, params, skip_global=False):
        """The track at the first and last chip, the window, the flange exit and the dipole exit (in that order),
        with the global alignment applied unless skip_global. The window point is None without a window, the flange
        and dipole-exit points without a dipole."""
        cfg = self.cfg
        x0, y0, z0 = self.track_at_det(cfg["det_frst"], params)
        xN, yN, zN = self.track_at_det(cfg["det_last"], params)
        zW = cfg["zWindow"] if self.has_window else None
        zF, zD = (cfg["zFlangeExit"], cfg["zDipoleExit"]) if self.has_dipole else (None, None)
        pts = [None if z is None else list(line(z, params)) for z in (z0, zN, zW, zF, zD)]
        if not skip_global:
            pts = [None if p is None else self.global_alignment_to_point(p) for p in pts]
        return tuple(pts)

    def count_active_layers(self, objects_per_det) -> float:
        """The number of tandem layers with at least one object (cluster, hit, ...) on one of their chips."""
        cfg = self.cfg
        counter = np.zeros(cfg["layers"])
        for det in cfg["detectors"]:
            tdm = cfg["det2tdm"][det]
            if counter[tdm] > 0:
                continue
            if len(objects_per_det[det]) > 0:
                counter[tdm] = 1
        n = 0
        for c in counter:
            n += c
        return n


# ----------------------------------------------------------------------------- residuals
def residual_track_to_cluster(det, detectors, points, direction, centroid, vertex_first=False, errors=None):
    """(dx, dy) = track - cluster at the cluster's z, divided by the errors when given (pulls). points/errors: one
    row per fitted point, the vertex first when vertex_first. Returns (-999, -999) when det is not on the track."""
    r1, r2 = r1r2(direction, centroid)
    if det not in detectors:
        return -999, -999
    i = detectors.index(det)
    if vertex_first:
        if len(points) != len(detectors) + 1:
            raise GeometryError("the points do not hold the vertex first")
        i = i + 1
    x, y, z = points[:, 0], points[:, 1], points[:, 2]
    xonline, yonline = xyofz(r1, r2, z[i])
    if errors is None:
        return xonline - x[i], yonline - y[i]
    return (xonline - x[i]) / errors[:, 0][i], (yonline - y[i]) / errors[:, 1][i]


def residual_track_to_vertex(vertex, direction, centroid):
    r1, r2 = r1r2(direction, centroid)
    z = vertex[2]
    return xofz(r1, r2, z) - vertex[0], yofz(r1, r2, z) - vertex[1]
