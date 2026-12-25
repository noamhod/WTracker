# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The event data objects: pixels (Hit), clusters (Cls), seeds, tracks, and the Event that holds them.

A port of the old tracker_lib/objects.py with the same class names, slots and attribute names, so the
analysis code reads the same and the old pickles can be loaded into these classes (wtracker.io.eventstore).
What changed: the configuration is passed in (`geo`, a wtracker.geometry.Geometry, or `cfg`) instead of being read
from a global singleton; it is used in __init__ only and never stored, so the pickles stay small.

Units: pixel indices (x, y) are integers; everything named *mm is in mm. Suffixes: T = transformed to the lab frame
(stave rotation, alignment, offsets); TnoG = the same without the global offsets, the frame of the clusters and fits.
Note the lab frame swaps the chip axes (thetaz = 90 deg): dxTmm = dymm, xTsizemm = ysizemm, and so on.
"""
from __future__ import annotations

import math

import numpy as np

_s12_ = math.sqrt(12.)
_1s12_ = 1. / _s12_


class Hit:
    """One fired pixel."""
    __slots__ = ('x', 'y', 'q', 'xmm', 'ymm', 'zmm', 'xTmm', 'yTmm', 'zTmm', 'truth')

    def __init__(self, det, x, y, q=-1, truth=None, *, geo):
        cfg = geo.cfg
        self.x = x
        self.y = y
        self.q = q
        self.truth = truth  # only for the fake MC: {"pid", "xtrue", "ytrue", ...}
        self.xmm = self.x * cfg["pix_x"] - cfg["chipX"] / 2.
        self.ymm = self.y * cfg["pix_y"] - cfg["chipY"] / 2.
        self.zmm = cfg["rdetectors"][det][2]
        rT0 = geo.to_lab([self.xmm, self.ymm, self.zmm], det)
        self.xTmm = rT0[0]
        self.yTmm = rT0[1]
        self.zTmm = rT0[2]

    def __str__(self):
        return f"Pixel: x={self.x}, y={self.y}, q={self.q}, r=({self.xmm, self.ymm, self.zmm}) [mm]"


class Cls:
    """A cluster of adjacent pixels on one chip. Position = the mean pixel; error = 1/sqrt(12) of a pixel divided by
    sqrt(extent) along each axis (dx, dy in pixels, dxmm, dymm in mm); half-extent in mm = xsizemm, ysizemm."""
    __slots__ = ('det', 'SID', 'CID', 'DID', 'TID', 'pixels',
                 'n', 'x', 'y', 'dx', 'dy', 'nx', 'ny', 'dxmm', 'dymm', 'xsizemm', 'ysizemm', 'xmm', 'ymm', 'zmm',
                 'xTmm', 'yTmm', 'zTmm', 'dxTmm', 'dyTmm', 'xTsizemm', 'yTsizemm',
                 'xTnoGmm', 'yTnoGmm', 'zTnoGmm', 'dxTnoGmm', 'dyTnoGmm', 'xTnoGsizemm', 'yTnoGsizemm',
                 'truth', 'purity')

    def __init__(self, det, pixels, CID, *, geo):
        cfg = geo.cfg
        self.det = det
        self.SID = cfg["det2stvchp"][det][0]   # stave
        self.DID = cfg["detectors"].index(det)  # chip index
        self.TID = cfg["det2tdm"][det]          # tandem layer
        self.CID = CID                          # cluster index on the chip
        self.pixels = pixels
        self.n = len(pixels)
        self.x, self.y, self.dx, self.dy, self.nx, self.ny = self.build(pixels)
        self.dxmm = self.dx * cfg["pix_x"]
        self.dymm = self.dy * cfg["pix_y"]
        self.xsizemm = self.nx * cfg["pix_x"] / 2.
        self.ysizemm = self.ny * cfg["pix_y"] / 2.
        self.xmm = self.x * cfg["pix_x"] - cfg["chipX"] / 2.
        self.ymm = self.y * cfg["pix_y"] - cfg["chipY"] / 2.
        self.zmm = cfg["rdetectors"][det][2]
        rT0 = geo.to_lab([self.xmm, self.ymm, self.zmm], det)
        self.xTmm = rT0[0]
        self.yTmm = rT0[1]
        self.zTmm = rT0[2]
        self.dxTmm = self.dymm
        self.dyTmm = self.dxmm
        self.xTsizemm = self.ysizemm
        self.yTsizemm = self.xsizemm
        rTnoG = geo.undo_global_offsets(rT0)
        self.xTnoGmm = rTnoG[0]
        self.yTnoGmm = rTnoG[1]
        self.zTnoGmm = rTnoG[2]
        self.dxTnoGmm = self.dymm
        self.dyTnoGmm = self.dxmm
        self.xTnoGsizemm = self.ysizemm
        self.yTnoGsizemm = self.xsizemm
        self.truth, self.purity = self.majority_truth(pixels)

    def majority_truth(self, pixels):
        """(the truth of the particle owning most pixels, the fraction it owns); (None, -1) without truth."""
        cnt: dict = {}
        for p in pixels:
            t = getattr(p, "truth", None)
            if t is None:
                continue
            cnt[t["pid"]] = cnt.get(t["pid"], 0) + 1
        if len(cnt) == 0:
            return None, -1.
        best = max(cnt, key=cnt.get)
        for p in pixels:
            t = getattr(p, "truth", None)
            if t is not None and t["pid"] == best:
                return t, cnt[best] / len(pixels)
        return None, -1.

    def build(self, pixels):
        if self.n < 1:
            raise ValueError("cannot build a cluster from no pixels")
        mu_x = 0
        mu_y = 0
        xmin, xmax, ymin, ymax = +1e10, -1e10, +1e10, -1e10
        for pixel in pixels:
            mu_x += pixel.x
            mu_y += pixel.y
            xmin = pixel.x if pixel.x < xmin else xmin
            ymin = pixel.y if pixel.y < ymin else ymin
            xmax = pixel.x if pixel.x > xmax else xmax
            ymax = pixel.y if pixel.y > ymax else ymax
        nx = xmax - xmin + 1
        ny = ymax - ymin + 1
        mu_x = mu_x / self.n
        mu_y = mu_y / self.n
        se_x = _1s12_ / math.sqrt(nx)
        se_y = _1s12_ / math.sqrt(ny)
        return mu_x, mu_y, se_x, se_y, nx, ny

    def __str__(self):
        return f"Cluster: xy={self.x, self.y} [pixels], r={self.xmm, self.ymm, self.zmm} [mm], size={self.n}"


class FakeMCparticle:
    __slots__ = ('slp', 'itp', 'vtx')

    def __init__(self, slp, itp, vtx):
        self.slp = slp
        self.itp = itp
        self.vtx = vtx

    def __str__(self):
        return f"FakeMCparticle: slp={self.slp}, itp={self.itp}, vtx={self.vtx}"


class TrackSeed:
    """A seed: one cluster per chip (clsids = {det: cluster index}), from one Hough tunnel."""
    __slots__ = ('detectors', 'clsids', 'tunnelid', 'hough_coords', 'nintersections', 'x', 'y', 'z', 'dx', 'dy', 'xsize', 'ysize')

    def __init__(self, seed, tunnelid, hough_coords, clusters, nintersections=-1):
        # sorted along z: the MLE fit's scattering covariance assumes a plane scatters only the planes after it,
        # and a stave whose chips are named backwards would otherwise come out in the wrong order
        self.detectors = sorted(seed.keys(), key=lambda det: clusters[det][seed[det]].zTmm)
        self.clsids = seed
        self.tunnelid = tunnelid
        self.hough_coords = hough_coords
        self.nintersections = nintersections  # layer-pair intersections in the 4D cell of the tunnel
        self.x, self.y, self.z, self.dx, self.dy, self.xsize, self.ysize = {}, {}, {}, {}, {}, {}, {}
        for det, icls in seed.items():
            c = clusters[det][icls]
            self.x[det] = c.xTmm
            self.y[det] = c.yTmm
            self.z[det] = c.zTmm
            self.dx[det] = c.dxTmm
            self.dy[det] = c.dyTmm
            self.xsize[det] = c.xTsizemm
            self.ysize[det] = c.yTsizemm

    def __str__(self):
        return f"TrackSeed: {self.clsids}"


class Track:
    """A fitted track. points/errors: one row [x, y, z] per fitted point (the vertex first when there is one);
    params = [p0x, p1x, p0y, p1y] of x = p0x + p1x*z, y = p0y + p1y*z (noG frame). kalman: the KalmanResult of
    fitting/kalman.py, set only with fit_kalman (unset otherwise: read it with getattr(track, "kalman", None))."""
    __slots__ = ('tunnelid', 'detectors', 'trkcls', 'points', 'errors', 'chisq', 'ndof', 'chi2ndof', 'nll', 'theta2',
                 'direction', 'centroid', 'params', 'paramerr', 'paramcov', 'success', 'hough_coords', 'nintersections',
                 'theta', 'phi', 'maxcls', 'kalman')

    def __init__(self, tunnelid, detectors, trkcls, points, errors, chisq, ndof, nll, theta2,
                 direction, centroid, params, paramerr, paramcov, success, hough_coords=None, nintersections=-1):
        self.tunnelid = tunnelid
        self.detectors = detectors
        self.trkcls = trkcls
        self.points = points
        self.errors = errors
        self.chisq = chisq
        self.ndof = ndof
        self.nll = nll
        self.theta2 = theta2
        self.chi2ndof = chisq / ndof if ndof > 0 else 99999
        self.direction = direction
        self.centroid = centroid
        self.params = params
        self.paramerr = paramerr
        self.paramcov = paramcov
        self.success = success
        self.hough_coords = {} if hough_coords is None else hough_coords
        self.nintersections = nintersections
        self.theta, self.phi = self.angles(direction)
        self.maxcls = self.max_cls_size()

    def angles(self, direction):
        dx, dy, dz = direction[0], direction[1], direction[2]
        theta = np.arctan(np.sqrt(dx * dx + dy * dy) / dz)
        phi = np.arctan(dy / dx) if dx != 0 else -999
        return theta, phi

    def max_cls_size(self):
        maxcls = 0
        for det, cl in self.trkcls.items():
            if cl.n > maxcls:
                maxcls = cl.n
        return maxcls

    def __str__(self):
        return f"Track: chisq={self.chisq}, ndof={self.ndof}, chi2ndof={self.chi2ndof}"


class Meta:
    __slots__ = ('run', 'start', 'end', 'dur')

    def __init__(self, run, start, end, dur):
        self.run = run
        self.start = start
        self.end = end
        self.dur = dur

    def __str__(self):
        return f"Meta: run={self.run}"


class Magnets:
    """E320 spectrometer magnets (from the older EPICS frame). dipole in T."""
    __slots__ = ('ThetaB', 'dipole', 'quad0', 'quad1', 'quad2', 'm12', 'm34', 'zobj', 'zimg', 'xcor')

    def __init__(self, dipole_in_GeV, quad0, quad1, quad2, m12, m34, zobj, zimg, xcor, *, cfg):
        self.ThetaB = 0.006  # rad
        self.dipole = dipole_in_GeV * math.sin(self.ThetaB) / (0.3 * cfg["zDipoleLenghMeters"])
        self.quad0 = quad0
        self.quad1 = quad1
        self.quad2 = quad2
        self.m12 = m12
        self.m34 = m34
        self.zobj = zobj
        self.zimg = zimg
        self.xcor = xcor

    def __str__(self):
        return (f"Magnets: Dipole={self.dipole} [T], Q0={self.quad0} [kG/m], Q1={self.quad1} [kG/m], "
                f"Q2={self.quad2} [kG/m], M12={self.m12}, M34={self.m34}, XCOR={self.xcor}")


# EPICS PV -> AcceleratorData attribute (E320)
ACCELERATOR_PVS = {
    'rad': 'RADM:LI20:1:CH01:MEAS',
    'toro2040': 'TORO:LI20:2040:TMIT_PC', 'toro2452': 'TORO:LI20:2452:TMIT_PC',
    'toro3163': 'TORO:LI20:3163:TMIT_PC', 'toro3255': 'TORO:LI20:3255:TMIT_PC',
    'pmt3060': 'PMT:LI20:3060:QDCRAW', 'pmt3070': 'PMT:LI20:3070:QDCRAW', 'pmt3179': 'PMT:LI20:3179:QDCRAW',
    'pmt3350': 'PMT:LI20:3350:QDCRAW', 'pmt3360': 'PMT:LI20:3360:QDCRAW',
    'bpm_pb_3156_x': 'BPMS:LI20:3156:X', 'bpm_pb_3156_y': 'BPMS:LI20:3156:Y', 'bpm_pb_3156': 'BPMS:LI20:3156:TMIT',
    'bpm_q0_3218_x': 'BPMS:LI20:3218:X', 'bpm_q0_3218_y': 'BPMS:LI20:3218:Y', 'bpm_q0_3218': 'BPMS:LI20:3218:TMIT',
    'bpm_q1_3265_x': 'BPMS:LI20:3265:X', 'bpm_q1_3265_y': 'BPMS:LI20:3265:Y', 'bpm_q1_3265': 'BPMS:LI20:3265:TMIT',
    'bpm_q2_3315_x': 'BPMS:LI20:3315:X', 'bpm_q2_3315_y': 'BPMS:LI20:3315:Y', 'bpm_q2_3315': 'BPMS:LI20:3315:TMIT',
    'betax': 'SIOC:SYS1:ML00:AO395', 'betay': 'SIOC:SYS1:ML00:AO396',
}


def pv_float(pv_map, name) -> float:
    """The value of an EPICS PV as a float; an empty value (no reading, e.g. in a cosmics run without the beam) is
    NaN."""
    v = str(pv_map[name].value).strip()
    return float(v) if v else float("nan")


def pvs_empty(pv_map) -> bool:
    """True when the event carries no EPICS readings at all (every value empty, as in the E320 cosmics runs)."""
    return all(not str(pv_map[name].value).strip() for name in list(ACCELERATOR_PVS.values()) + ["PATT:SYS1:1:PULSEID"])


class AcceleratorData:
    """E320 beam-line readings of one event, from the EPICS PV map."""
    __slots__ = ('pv_map',) + tuple(ACCELERATOR_PVS)

    def __init__(self, pv_map):
        for attr, pv in ACCELERATOR_PVS.items():
            setattr(self, attr, pv_float(pv_map, pv))

    def __str__(self):
        return "AcceleratorData"


class Event:
    """One trigger: metadata, beam-line data, and the reconstruction products. pixels/clusters are kept only with
    saveprimitive/saveclusters (the counts npixels/nclusters always)."""
    __slots__ = ('saveprimitive', 'saveclusters', 'meta', 'trigger',
                 'epics_pulseid', 'epics_realpid', 'epics_parity', 'epics_shutter', 'epics_time_s', 'epics_time_ns', 'epics_run_num',
                 'timestamp_bgn', 'timestamp_end', 'magnets', 'acceleratordata', 'errors',
                 'pixels', 'npixels', 'clusters', 'nclusters', 'ntunnels', 'hough_space',
                 'seeds', 'tracks', 'misalignment')

    def __init__(self, meta, trigger, epics_pulseid, epics_realpid, epics_parity, epics_shutter, epics_time_s, epics_time_ns,
                 epics_run_num, timestamp_bgn, timestamp_end, magnets, acceleratordata, saveprimitive=True, saveclusters=True, *, cfg):
        self.saveprimitive = saveprimitive
        self.saveclusters = saveclusters
        self.meta = meta
        self.trigger = trigger
        self.epics_pulseid = epics_pulseid
        self.epics_realpid = epics_realpid
        self.epics_parity = epics_parity
        self.epics_shutter = epics_shutter
        self.epics_time_s = epics_time_s
        self.epics_time_ns = epics_time_ns
        self.epics_run_num = epics_run_num
        self.timestamp_bgn = timestamp_bgn
        self.timestamp_end = timestamp_end
        self.magnets = magnets
        self.acceleratordata = acceleratordata
        self.errors = {}
        self.pixels = {}
        self.npixels = {}
        self.clusters = {}
        self.nclusters = {}
        self.ntunnels = -1
        self.hough_space = {}
        self.seeds = []
        self.tracks = []
        self.misalignment = cfg["misalignment"]

    def __str__(self):
        return f"Event: npixels={self.npixels}, tracks={self.tracks}"

    def set_event_errors(self, errors):
        self.errors = errors

    def set_event_pixels(self, pixels):
        self.npixels = {det: len(p) for det, p in pixels.items()}
        self.pixels = pixels.copy() if self.saveprimitive else {}

    def set_event_clusters(self, clusters):
        self.nclusters = {det: len(c) for det, c in clusters.items()}
        self.clusters = clusters if self.saveclusters else {}

    def set_ntunnels(self, ntunnels):
        self.ntunnels = ntunnels

    def set_event_seeds(self, seeds, hough_space=None):
        self.seeds = seeds
        self.hough_space = {} if hough_space is None else hough_space

    def set_event_tracks(self, tracks):
        self.tracks = tracks

    def drop_cluster_pixels(self):
        """Empty the pixel list of every cluster kept in the event (event.clusters and the tracks' clusters). A cluster
        keeps its size (n, nx, ny), position and errors. The reconstruction does this when the pixels are not saved
        (RUN.saveprimitive_pixels = 0): the pixel lists were most of the size of the event files."""
        for cls in self.clusters.values():
            for c in cls:
                c.pixels = []
        for t in self.tracks:
            for c in t.trkcls.values():
                c.pixels = []


class MinimalEvent:
    def __init__(self, trigger, tracks):
        self.trigger = trigger
        self.tracks = tracks


def truth_match_degree(track, nplanes=None):
    """(how many of the track's clusters the most common true particle made, that particle's pid); background
    clusters (pid < 0) count for nothing. (0, -1) without truth."""
    cnt: dict = {}
    for det in track.detectors:
        tr = getattr(track.trkcls[det], "truth", None)
        if tr is None:
            continue
        pid = tr["pid"]
        if pid < 0:
            continue
        cnt[pid] = cnt.get(pid, 0) + 1
    if len(cnt) == 0:
        return 0, -1
    best = max(cnt, key=cnt.get)
    return cnt[best], best
