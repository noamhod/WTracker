# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Track seeding with a 4D Hough transform (port of tracker_lib/hough_seeder.py and lookup_table.py).

Every pair of clusters on two different tandem layers defines a line; in the x-z and y-z projections the line is a
point (theta, rho) of the Hough space (rho = k sin(theta) + z cos(theta), k = x or y). The 4D space (rho_x,
theta_x, rho_y, theta_y) is binned; a cell crossed by at least seed_min_layerpairs layer pairs (0 = all) is a
candidate. Its four bin edges define a tunnel through the detector; the clusters inside the tunnel on every chip are
found with a per-chip lookup table (a 2D grid of cluster indices), and the seeds are all the combinations of one
cluster per chip of the tunnel (optionally only the seed_maxcls_per_layer clusters nearest the cell's line), minus the
combinations that cross a chip without a cluster ("holes", forgiven only in the stave overlap, up to seed_maxholes).

The binning (seed_nbins_*, seed_*_range_*, lut_nbins*) depends on the cluster multiplicity: low/mid/hgh/inf.

    seeder = HoughSeeder(cfg, geo)          # once per run
    s = seeder.run(clusters, eventid)       # per event: s.seeds, s.tnlid, s.coord, s.npair, s.ntunnels, ...
"""
from __future__ import annotations

import itertools
import math

import numpy as np

from ..errors import WTrackerError

# the layer pairs per number of tandem layers; the third entry is the bit of the pair in the accumulator mask
PAIRS_BY_NLAYERS = {
    2: [(0, 1, 0)],
    3: [(0, 1, 0), (0, 2, 1), (1, 2, 2)],
    4: [(0, 1, 0), (0, 2, 1), (0, 3, 2), (1, 2, 3), (1, 3, 4), (2, 3, 5)],
    5: [(0, 1, 0), (0, 2, 1), (0, 3, 2), (0, 4, 3), (1, 2, 4), (1, 3, 5), (1, 4, 6), (2, 3, 7), (2, 4, 8), (3, 4, 9)],
}


def fwave(theta, k, z):
    return k * math.sin(theta) + z * math.cos(theta)


def fdiff(theta, k1, z1, k2, z2):
    return fwave(theta, k1, z1) - fwave(theta, k2, z2)


def bin_center(b, nbins, vmin, vmax):
    """Uniform axis, ROOT convention: bins 1..nbins."""
    return vmin + (b - 0.5) * (vmax - vmin) / nbins


def bin_edges(b, nbins, vmin, vmax):
    w = (vmax - vmin) / nbins
    return (vmin + (b - 1) * w, vmin + b * w)


def multiplicity_class(n, cfg, inclusive_upper=True):
    """low/mid/hgh/inf by the mean number of clusters n. The seeder uses n <= limit (n = clusters per layer), the lookup
    table n < limit (n = clusters per chip), as in the old code."""
    lims = [("low", cfg["cls_mult_low"]), ("mid", cfg["cls_mult_mid"]), ("hgh", cfg["cls_mult_hgh"]), ("inf", cfg["cls_mult_inf"])]
    for name, lim in lims:
        if (n <= lim) if inclusive_upper else (n < lim):
            return name
    raise WTrackerError(f"the cluster multiplicity {n} is above cls_mult_inf={cfg['cls_mult_inf']}: not implemented")


class LookupTable:
    """Per chip: a 2D grid over the chip (enlarged by lut_scaleX/Y, TnoG frame) -> the indices of the clusters in each
    cell; and the tunnel query."""

    def __init__(self, cfg, axes, clusters):
        self.cfg = cfg
        ncls = int(sum(len(clusters[det]) for det in cfg["detectors"]) / len(cfg["detectors"]))
        m = multiplicity_class(ncls, cfg, inclusive_upper=False)
        self.nbinsx, self.nbinsy = cfg[f"lut_nbinsx_{m}"], cfg[f"lut_nbinsy_{m}"]
        self.axs_meta = axes.meta(self.nbinsx, self.nbinsy)
        self.LUT = {det: {} for det in cfg["detectors"]}
        for det in cfg["detectors"]:
            meta = self.axs_meta[det]
            for clsidx, cluster in enumerate(clusters[det]):
                bx = int((cluster.xTnoGmm - meta['xmin']) / meta['xstep']) + 1
                by = int((cluster.yTnoGmm - meta['ymin']) / meta['ystep']) + 1
                if 1 <= bx <= self.nbinsx and 1 <= by <= self.nbinsy:
                    axsbin = bx + meta['stride'] * by
                    if axsbin in self.LUT[det]:
                        self.LUT[det][axsbin].append(clsidx)
                    else:
                        self.LUT[det][axsbin] = [clsidx]

    def clusters_in_tunnel(self, theta_x, rho_x, theta_y, rho_y):
        """(at least one cluster on as many chips as there are layers?, {det: [cluster indices]}) for the tunnel of the
        cell with these [min, max] edges. The tunnel at each chip is bounded by the lines of the two corners
        (theta_min, rho_min) and (theta_max, rho_max)."""
        cfg = self.cfg
        tunnel = {}
        planes = 0
        ax = -1.0 / np.tan(theta_x)
        bx_p = np.array(rho_x) / np.sin(theta_x)
        ay = -1.0 / np.tan(theta_y)
        by_p = np.array(rho_y) / np.sin(theta_y)
        for det in cfg["detectors"]:
            meta = self.axs_meta[det]
            z = meta['z']
            xx = ax * z + bx_p
            yy = ay * z + by_p
            x_bins = np.floor((xx - meta['xmin']) / meta['xstep']).astype(int) + 1
            y_bins = np.floor((yy - meta['ymin']) / meta['ystep']).astype(int) + 1
            xbinmin, xbinmax = max(1, x_bins.min()), min(self.nbinsx, x_bins.max())
            ybinmin, ybinmax = max(1, y_bins.min()), min(self.nbinsy, y_bins.max())
            clsidx_in_tnl = []
            det_lut = self.LUT[det]
            stride = meta['stride']
            for bx in range(xbinmin, xbinmax + 1):
                for by in range(ybinmin, ybinmax + 1):
                    axsbin = bx + stride * by
                    if axsbin in det_lut:
                        clsidx_in_tnl.extend(det_lut[axsbin])
            tunnel[det] = clsidx_in_tnl
            planes += (len(clsidx_in_tnl) > 0)
        return planes >= cfg["layers"], tunnel


class _LutAxes:
    """The lookup-table axes per chip; they depend on the binning only, so they are computed once per binning."""

    def __init__(self, cfg, geo):
        self.cfg, self.geo = cfg, geo
        self._cache = {}

    def meta(self, nbinsx, nbinsy):
        key = (nbinsx, nbinsy)
        if key not in self._cache:
            cfg, geo = self.cfg, self.geo
            xlo, xhi = -(cfg["chipX"] * (1. + cfg["lut_scaleX"])) / 2., +(cfg["chipX"] * (1. + cfg["lut_scaleX"])) / 2.
            ylo, yhi = -(cfg["chipY"] * (1. + cfg["lut_scaleY"])) / 2., +(cfg["chipY"] * (1. + cfg["lut_scaleY"])) / 2.
            meta = {}
            for det in cfg["detectors"]:
                a = geo.undo_global_offsets(geo.to_lab([xlo, ylo, 0], det))
                b = geo.undo_global_offsets(geo.to_lab([xhi, yhi, 0], det))
                xmin, xmax = min(a[0], b[0]), max(a[0], b[0])
                ymin, ymax = min(a[1], b[1]), max(a[1], b[1])
                z = geo.undo_global_offsets(geo.to_lab([0, 0, cfg["rdetectors"][det][2]], det))[2]
                meta[det] = {'xmin': xmin, 'xstep': (xmax - xmin) / nbinsx, 'ymin': ymin, 'ystep': (ymax - ymin) / nbinsy,
                             'z': z, 'stride': nbinsx + 2}
            self._cache[key] = meta
        return self._cache[key]


class Seeding:
    """The result for one event (the attribute names of the old HoughSeeder)."""

    def __init__(self):
        self.seeds, self.tnlid, self.coord, self.npair, self.tunnel_nsseds = [], [], [], [], []
        self.cells, self.cellpairs = [], []
        self.tunnels, self.hough_coords, self.hough_bounds, self.tnlpairs = [], [], [], []
        self.hough_space = {}
        self.npairs_all, self.npairs_pivot = [], []
        self.nseeds = 0
        self.ntunnels = 0
        self.nclspertunnel = 0


class HoughSeeder:
    def __init__(self, cfg, geo, log=print):
        self.cfg = cfg
        self.geo = geo
        self.log = log
        if cfg["layers"] not in PAIRS_BY_NLAYERS:
            raise WTrackerError(f"seeding: layers={cfg['layers']} is not supported")
        self.pairs = PAIRS_BY_NLAYERS[cfg["layers"]]
        self.minintersections = math.comb(cfg["layers"], 2)
        self.required = cfg["seed_min_layerpairs"] if cfg["seed_min_layerpairs"] > 0 else self.minintersections
        if self.required > self.minintersections:
            self.required = self.minintersections
        self._axes = _LutAxes(cfg, geo)
        self._holes = None

    # -------------------------------------------------------------------------------------------- binning
    def _binning(self, clusters):
        cfg = self.cfg
        n = int(sum(len(clusters[det]) for det in cfg["detectors"]) / cfg["layers"])
        m = multiplicity_class(n, cfg, inclusive_upper=True)
        self.thetamin_x, self.thetamax_x = cfg[f"seed_thetax_range_{m}"][0], cfg[f"seed_thetax_range_{m}"][1]
        self.rhomin_x, self.rhomax_x = cfg[f"seed_rhox_range_{m}"][0], cfg[f"seed_rhox_range_{m}"][1]
        self.thetamin_y, self.thetamax_y = cfg[f"seed_thetay_range_{m}"][0], cfg[f"seed_thetay_range_{m}"][1]
        self.rhomin_y, self.rhomax_y = cfg[f"seed_rhoy_range_{m}"][0], cfg[f"seed_rhoy_range_{m}"][1]
        self.nbins_thetax, self.nbins_thetay = cfg[f"seed_nbins_thetax_{m}"], cfg[f"seed_nbins_thetay_{m}"]
        self.nbins_rhox, self.nbins_rhoy = cfg[f"seed_nbins_rhox_{m}"], cfg[f"seed_nbins_rhoy_{m}"]

    def encode_key(self, brhox, bthetax, brhoy, bthetay):
        """One integer per 4D cell (bins 1..n shifted to mixed-radix digits 0..n-1)."""
        b0, b1, b2, b3 = brhox - 1, bthetax - 1, brhoy - 1, bthetay - 1
        return (((b0 * self.nbins_thetax + b1) * self.nbins_rhoy + b2) * self.nbins_thetay + b3)

    def decode_key(self, k):
        bthetay = k % self.nbins_thetay
        k //= self.nbins_thetay
        brhoy = k % self.nbins_rhoy
        k //= self.nbins_rhoy
        bthetax = k % self.nbins_thetax
        k //= self.nbins_thetax
        return (k + 1, bthetax + 1, brhoy + 1, bthetay + 1)

    # -------------------------------------------------------------------------------------------- accumulator
    def _fill_pair(self, acc, clustersA, clustersB, bit_index):
        if not clustersA or not clustersB:
            return
        zA = np.array([c.zTnoGmm for c in clustersA])
        xA = np.array([c.xTnoGmm for c in clustersA])
        yA = np.array([c.yTnoGmm for c in clustersA])
        zB = np.array([c.zTnoGmm for c in clustersB])
        xB = np.array([c.xTnoGmm for c in clustersB])
        yB = np.array([c.yTnoGmm for c in clustersB])
        dKx = xA[:, np.newaxis] - xB
        dKy = yA[:, np.newaxis] - yB
        dZ = zB - zA[:, np.newaxis]
        thetax = np.arctan2(dZ, dKx)
        rhox = xA[:, np.newaxis] * np.sin(thetax) + zA[:, np.newaxis] * np.cos(thetax)
        thetay = np.arctan2(dZ, dKy)
        rhoy = yA[:, np.newaxis] * np.sin(thetay) + zA[:, np.newaxis] * np.cos(thetay)
        btx = np.floor((thetax - self.thetamin_x) / (self.thetamax_x - self.thetamin_x) * self.nbins_thetax).astype(int) + 1
        brx = np.floor((rhox - self.rhomin_x) / (self.rhomax_x - self.rhomin_x) * self.nbins_rhox).astype(int) + 1
        bty = np.floor((thetay - self.thetamin_y) / (self.thetamax_y - self.thetamin_y) * self.nbins_thetay).astype(int) + 1
        bry = np.floor((rhoy - self.rhomin_y) / (self.rhomax_y - self.rhomin_y) * self.nbins_rhoy).astype(int) + 1
        valid = (btx >= 1) & (btx <= self.nbins_thetax) & (brx >= 1) & (brx <= self.nbins_rhox) & \
                (bty >= 1) & (bty <= self.nbins_thetay) & (bry >= 1) & (bry <= self.nbins_rhoy)
        if not self.cfg["seed_allow_negative_vertical_inclination"]:
            valid &= (-np.tan(thetay) >= 0)  # only tracks going up in y-z
        bit = 1 << bit_index
        for iA, iB in np.argwhere(valid):
            key = self.encode_key(int(brx[iA, iB]), int(btx[iA, iB]), int(bry[iA, iB]), int(bty[iA, iB]))
            acc[key] = acc.get(key, 0) | bit

    # -------------------------------------------------------------------------------------------- per event
    def run(self, clusters, eventid=0) -> Seeding:
        cfg = self.cfg
        s = Seeding()
        self._binning(clusters)
        layers = [[] for _ in range(cfg["layers"])]
        for det in cfg["detectors"]:
            layers[cfg["det2tdm"][det]].extend(clusters[det])
        acc: dict = {}
        for lA, lB, idx in self.pairs:
            self._fill_pair(acc, layers[lA], layers[lB], idx)
        s.npairs_all = [0] * (self.minintersections + 1)
        s.npairs_pivot = [0] * (self.minintersections + 1)
        for key, mask in acc.items():
            n = mask.bit_count()
            if n <= self.minintersections:
                s.npairs_all[n] += 1
            if n >= self.required:
                s.cells.append(key)
                s.cellpairs.append(n)
                if n <= self.minintersections:
                    s.npairs_pivot[n] += 1
        del acc
        if len(s.cells) < 1:
            if cfg["runtype"] == "beam":
                self.log(f"EventID: {eventid}: got zero valid cells in Hough space")
            return s
        self._tunnels(s, LookupTable(cfg, self._axes, clusters))
        s.ntunnels = len(s.tunnels)
        nclsindet = sum(len(tnl[det]) for tnl in s.tunnels for det in cfg["detectors"])
        s.nclspertunnel = nclsindet / s.ntunnels if s.ntunnels > 0 else -1
        self._seeds(s, clusters)
        s.nseeds = len(s.seeds)
        return s

    def _tunnels(self, s, lut):
        s.hough_space = {
            "zx_xbins": self.nbins_thetax, "zx_xmin": self.thetamin_x, "zx_xmax": self.thetamax_x,
            "zx_ybins": self.nbins_rhox, "zx_ymin": self.rhomin_x, "zx_ymax": self.rhomax_x,
            "zy_xbins": self.nbins_thetay, "zy_xmin": self.thetamin_y, "zy_xmax": self.thetamax_y,
            "zy_ybins": self.nbins_rhoy, "zy_ymin": self.rhomin_y, "zy_ymax": self.rhomax_y}
        for icell, cell in enumerate(s.cells):
            brhox, bthetax, brhoy, bthetay = self.decode_key(cell)
            center = (bin_center(bthetax, self.nbins_thetax, self.thetamin_x, self.thetamax_x),
                      bin_center(brhox, self.nbins_rhox, self.rhomin_x, self.rhomax_x),
                      bin_center(bthetay, self.nbins_thetay, self.thetamin_y, self.thetamax_y),
                      bin_center(brhoy, self.nbins_rhoy, self.rhomin_y, self.rhomax_y))
            thetax = list(bin_edges(bthetax, self.nbins_thetax, self.thetamin_x, self.thetamax_x))
            rhox = list(bin_edges(brhox, self.nbins_rhox, self.rhomin_x, self.rhomax_x))
            thetay = list(bin_edges(bthetay, self.nbins_thetay, self.thetamin_y, self.thetamax_y))
            rhoy = list(bin_edges(brhoy, self.nbins_rhoy, self.rhomin_y, self.rhomax_y))
            valid, tunnel = lut.clusters_in_tunnel(thetax, rhox, thetay, rhoy)
            if valid:
                s.tunnels.append(tunnel)
                s.hough_coords.append(center)
                s.hough_bounds.append((thetax, rhox, thetay, rhoy))
                s.tnlpairs.append(s.cellpairs[icell])

    def _rank(self, coords, detcls, clusters):
        """Per chip, the seed_maxcls_per_layer clusters nearest the line of the cell centre."""
        thx, rhx, thy, rhy = coords
        ax = -1.0 / math.tan(thx); bx = rhx / math.sin(thx)
        ay = -1.0 / math.tan(thy); by = rhy / math.sin(thy)
        ranked = {}
        for det, cands in detcls.items():
            scored = []
            for icls in cands:
                c = clusters[det][icls]
                dx = c.xTnoGmm - (ax * c.zTnoGmm + bx)
                dy = c.yTnoGmm - (ay * c.zTnoGmm + by)
                scored.append((dx * dx + dy * dy, icls))
            scored.sort(key=lambda t: t[0])
            ranked[det] = [icls for _, icls in scored[:self.cfg["seed_maxcls_per_layer"]]]
        return ranked

    def _holes_geometry(self):
        if self._holes is None:
            cfg = self.cfg
            dohole = cfg["seed_maxholes"] >= 0 and len(cfg["detectors"]) > cfg["layers"]
            bounds = {det: self.geo.chip_bounds_noG(det) for det in cfg["detectors"]} if dohole else {}
            overlap = self.geo.layer_overlaps_noG() if dohole else {}
            self._holes = (dohole, bounds, overlap)
        return self._holes

    def holes_ok(self, combo, clusters, bounds, overlap, maxholes):
        """False if the line through the first and last cluster crosses a chip without a cluster, except inside the
        stave overlap (up to maxholes such chips)."""
        pts = sorted((clusters[d][i].zTnoGmm, clusters[d][i].xTnoGmm, clusters[d][i].yTnoGmm) for d, i in combo)
        z0, x0, y0 = pts[0]
        z1, x1, y1 = pts[-1]
        dz = z1 - z0
        if dz == 0:
            return True
        used = set(d for d, i in combo)
        nforgiven = 0
        for det, (xmin, xmax, ymin, ymax, zdet) in bounds.items():
            if det in used:
                continue
            f = (zdet - z0) / dz
            x = x0 + f * (x1 - x0)
            y = y0 + f * (y1 - y0)
            if x < xmin or x > xmax or y < ymin or y > ymax:
                continue
            o = overlap.get(self.cfg["det2tdm"][det])
            inovl = (o is not None and x >= o[0] and x <= o[1] and y >= o[2] and y <= o[3])
            if inovl and nforgiven < maxholes:
                nforgiven += 1
            else:
                return False
        return True

    def _seeds(self, s, clusters):
        cfg = self.cfg
        maxholes = cfg["seed_maxholes"]
        dohole, bounds, overlap = self._holes_geometry()
        s.tunnel_nsseds = [1] * len(s.tunnels)
        for itnl, tunnel in enumerate(s.tunnels):
            # one cluster from every CHIP the tunnel holds clusters on (a track through the stave overlap crosses
            # both chips of a tandem layer); every tandem layer must be represented
            detcls = {det: list(c) for det, c in tunnel.items() if len(c) > 0}
            if len(set(cfg["det2tdm"][d] for d in detcls)) != cfg["layers"]:
                continue
            if cfg["seed_maxcls_per_layer"] > 0:
                detcls = self._rank(s.hough_coords[itnl], detcls, clusters)
            dets = sorted(detcls.keys())
            nseeds = 0
            for combo in itertools.product(*[[(d, i) for i in detcls[d]] for d in dets]):
                if dohole and not self.holes_ok(combo, clusters, bounds, overlap, maxholes):
                    continue
                s.seeds.append({det: icls for det, icls in combo})
                s.tnlid.append(itnl)
                s.coord.append(s.hough_coords[itnl])
                s.npair.append(s.tnlpairs[itnl])
                nseeds += 1
            s.tunnel_nsseds[itnl] = nseeds
