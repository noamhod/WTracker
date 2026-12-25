# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Track and hit selections (port of tracker_lib/selections.py).

    sel = Selections(cfg, geo)
    sel.geoacc(track, skip_global)        # the geometric-acceptance selection (pass_geoacc_selection)
    sel.butterfly(track), sel.butterfly_xy(x, y, det)
    resolve_shared_clusters(tracks, cfg), keep_best_chi2_track_per_tunnel(tracks)

The RoI shapes act on the cluster position in pixels (chip frame): the tilted "butterfly" (a hyperbola, per-chip
centres) and the tilted ellipse ("spot"). The dipole-exit spot/strip cuts act on the track at the dipole exit (mm).
"""
from __future__ import annotations

import math

import numpy as np

from .. import geometry as G
from ..errors import WTrackerError

d2r = np.pi / 180.


def _butterfly(dx, dy, b, t, c):
    """Inside the tilted hyperbola |y'| <= b sqrt(1 + (x'/c)^2), with (x', y') the offsets rotated by t."""
    x_prime = dx * math.cos(t) + dy * math.sin(t)
    y_prime = -dx * math.sin(t) + dy * math.cos(t)
    return not abs(y_prime) > b * math.sqrt(1 + (x_prime / c) ** 2)


def spot_cut(x, y, cfg, pars=None):
    """Inside the ellipse of the config (or of the per-run pars {xcenter, ycenter, radius_x, radius_y}; a non-positive
    radius there switches the cut off)."""
    CX = cfg["cut_spot_xcenter"] if pars is None else pars["xcenter"]
    CY = cfg["cut_spot_ycenter"] if pars is None else pars["ycenter"]
    RX = cfg["cut_spot_radius_x"] if pars is None else pars["radius_x"]
    RY = cfg["cut_spot_radius_y"] if pars is None else pars["radius_y"]
    if pars is not None and (RX <= 0 or RY <= 0):
        return True
    X = (x - CX) / RX
    Y = (y - CY) / RY
    return not (X * X + Y * Y) > 1.


def strip_cut(x, y, cfg, pars=None):
    """Inside the rectangle centre +- width of the config (or of the per-run pars {xcenter, ycenter, xwidth, ywidth})."""
    CX = cfg["cut_strip_xcenter"] if pars is None else pars["xcenter"]
    CY = cfg["cut_strip_ycenter"] if pars is None else pars["ycenter"]
    SX = cfg["cut_strip_xwidth"] if pars is None else pars["xwidth"]
    SY = cfg["cut_strip_ywidth"] if pars is None else pars["ywidth"]
    if pars is not None and (SX <= 0 or SY <= 0):
        return True
    if x < CX - SX or x > CX + SX:
        return False
    if y < CY - SY or y > CY + SY:
        return False
    return True


class Selections:
    def __init__(self, cfg, geo):
        self.cfg = cfg
        self.geo = geo

    # ---------------------------------------------------------------- RoI shapes (chip frame, pixels)
    def butterfly(self, track) -> bool:
        """Every cluster of the track inside its chip's butterfly."""
        cfg = self.cfg
        b, t, c = cfg["cut_RoI_btrfly_shrt_radius"], cfg["cut_RoI_btrfly_theta_deg"] * d2r, cfg["cut_RoI_btrfly_theta_curv"]
        X0, Y0 = cfg["cut_RoI_btrfly_xcenter"], cfg["cut_RoI_btrfly_ycenter"]
        return all(_butterfly(cl.x - X0[det], cl.y - Y0[det], b, t, c) for det, cl in track.trkcls.items())

    def butterfly_xy(self, x, y, det) -> bool:
        cfg = self.cfg
        return _butterfly(x - cfg["cut_RoI_btrfly_xcenter"][det], y - cfg["cut_RoI_btrfly_ycenter"][det],
                          cfg["cut_RoI_btrfly_shrt_radius"], cfg["cut_RoI_btrfly_theta_deg"] * d2r, cfg["cut_RoI_btrfly_theta_curv"])

    def ellipse(self, track) -> bool:
        """Every cluster inside the tilted ellipse of cut_RoI_spot_* (pixels)."""
        cfg = self.cfg
        X0, Y0 = cfg["cut_RoI_spot_xcenter"], cfg["cut_RoI_spot_ycenter"]
        a, b = cfg["cut_RoI_spot_radius_x"], cfg["cut_RoI_spot_radius_y"]
        t = cfg["cut_RoI_spot_theta_deg"] * np.pi / 180.
        A = (a * math.sin(t)) ** 2 + (b * math.cos(t)) ** 2
        B = 2 * (b ** 2 - a ** 2) * math.sin(t) * math.cos(t)
        C = (a * math.cos(t)) ** 2 + (b * math.sin(t)) ** 2
        D = -2 * A * X0 - B * Y0
        E = -B * X0 - 2 * C * Y0
        F = A * (X0 ** 2) + B * X0 * Y0 + C * (Y0 ** 2) - (a * b) ** 2
        for det in cfg["detectors"]:
            x, y = track.trkcls[det].x, track.trkcls[det].y
            if A * (x ** 2) + B * x * y + C * (y ** 2) + D * x + E * y + F > 0.:
                return False
        return True

    # ---------------------------------------------------------------- track-level cuts
    def holes(self, track) -> bool:
        """The FITTED track must not cross a chip without a cluster on it, except in the stave overlap (up to
        seed_maxholes chips). The seeder tests the seed's own line; the fit can point elsewhere."""
        cfg = self.cfg
        maxholes = cfg["seed_maxholes"]
        if maxholes < 0:
            return True
        overlap = self.geo.layer_overlaps_noG()
        nforgiven = 0
        for det in cfg["detectors"]:
            if det in track.trkcls:
                continue
            x, y, z = self.geo.track_at_det_noG(det, track.params)
            xmin, xmax, ymin, ymax, _ = self.geo.chip_bounds_noG(det)
            if x < xmin or x > xmax or y < ymin or y > ymax:
                continue
            o = overlap.get(cfg["det2tdm"][det])
            inovl = (o is not None and x >= o[0] and x <= o[1] and y >= o[2] and y <= o[3])
            if inovl and nforgiven < maxholes:
                nforgiven += 1
            else:
                return False
        return True

    def _dk_residual(self, track):
        cfg = self.cfg
        return G.residual_track_to_cluster(cfg["cut_dk_algn_det"], track.detectors, track.points, track.direction,
                                           track.centroid, vertex_first=cfg["doVtx"])

    def dk_window(self, track) -> bool:
        """cut_dk_algn: the residual at cut_dk_algn_det inside [dxmin, dxmax] x [dymin, dymax]."""
        cfg = self.cfg
        if not cfg["cut_dk_algn"]:
            return True
        dx, dy = self._dk_residual(track)
        if dx < cfg["cut_dk_algn_dxmin"] or dx > cfg["cut_dk_algn_dxmax"]:
            return False
        if dy < cfg["cut_dk_algn_dymin"] or dy > cfg["cut_dk_algn_dymax"]:
            return False
        return True

    def antidk_window(self, track) -> bool:
        """cut_antidk_algn: the same window, inverted."""
        cfg = self.cfg
        if not cfg["cut_antidk_algn"]:
            return True
        dx, dy = self._dk_residual(track)
        return not ((cfg["cut_dk_algn_dxmin"] <= dx <= cfg["cut_dk_algn_dxmax"]) and
                    (cfg["cut_dk_algn_dymin"] <= dy <= cfg["cut_dk_algn_dymax"]))

    def geoacc_details(self, track, skip_global=False) -> dict:
        """Each cut of the geometric-acceptance selection (True = passed or switched off)."""
        cfg, geo = self.cfg, self.geo
        r0, rN, rW, rF, rD = geo.track_at_extremes(track.params, skip_global=skip_global)
        if cfg["cut_windowaprtr"]:   # the config check makes sure the window is there
            xWinL, xWinR, yWinB, yWinT = geo.window_bounds()
        if cfg["cut_flangeaprtr"]:   # and the dipole for these two
            xFlgL, xFlgR, yFlgB, yFlgT = geo.dipole_flange_bounds()
        if cfg["cut_dipoleaprtr"]:
            xDipL, xDipR, yDipB, yDipT = geo.dipole_exit_bounds()
        return {
            "RoI_spot": self.ellipse(track) if cfg["cut_RoI_spot"] else True,
            "inclination_yz": True if cfg["cut_allow_negative_yz_slope"] else (rN[1] >= r0[1]),
            "theta2": (track.theta2 < cfg["cut_theta2_max"]) if cfg["cut_theta2"] else True,
            "window_aperture": ((xWinL <= rW[0] <= xWinR) and (yWinB <= rW[1] <= yWinT)) if cfg["cut_windowaprtr"] else True,
            "flange_aperture": ((xFlgL <= rF[0] <= xFlgR) and (rF[1] > yFlgB and rF[1] <= yFlgT)) if cfg["cut_flangeaprtr"] else True,
            "dipole_aperture": ((xDipL <= rD[0] <= xDipR) and (rD[1] > yDipB and rD[1] <= yDipT)) if cfg["cut_dipoleaprtr"] else True,
            "dipole_spot": spot_cut(rD[0], rD[1], cfg) if cfg["cut_spot"] else True,
            "dipole_strip": strip_cut(rD[0], rD[1], cfg) if cfg["cut_strip"] else True,
            "dk_at_det": self.dk_window(track) if cfg["cut_dk_algn"] else True,
            "antidk_at_det": self.antidk_window(track) if cfg["cut_antidk_algn"] else True,
            "holes": self.holes(track) if cfg["seed_maxholes"] >= 0 else True,
        }

    def geoacc(self, track, skip_global=False) -> bool:
        """The geometric-acceptance selection. skip_global: do not apply the global alignment to the track points
        (the reconstruction step; the analysis applies it)."""
        return all(self.geoacc_details(track, skip_global).values())

    def stave_tracks(self, track) -> bool:
        """alignment_stave_tracks: all / cross (clusters on more than one stave) / single (one stave; alignment_stave
        picks which, -1 = either)."""
        cfg = self.cfg
        mode = cfg.get("alignment_stave_tracks", "all")
        if mode == "all":
            return True
        staves = {cfg["det2stvchp"][det][0] for det in track.detectors}
        if mode == "cross":
            return len(staves) > 1
        if len(staves) != 1:
            return False
        stave = cfg.get("alignment_stave", -1)
        return stave == -1 or stave in staves


# -------------------------------------------------------------------- track lists
def keep_best_chi2_track_per_tunnel(tracks):
    """One track per Hough tunnel: the best chi2/dof (ties: the first); the order of the survivors is kept."""
    best = {}
    for itrk, track in enumerate(tracks):
        if not hasattr(track, "tunnelid"):
            raise WTrackerError("these tracks have no tunnelid (pickles older than the option): reconstruct again, or "
                                "set cut_allow_multiple_trks_per_tunnel = true")
        tnl = track.tunnelid
        if tnl not in best or track.chi2ndof < tracks[best[tnl]].chi2ndof:
            best[tnl] = itrk
    keep = set(best.values())
    return [t for i, t in enumerate(tracks) if i in keep]


def remove_tracks_with_shared_clusters(tracks):
    """One pass: a cluster belongs to the best chi2/dof track claiming it; a track survives only if it won every one
    of its clusters."""
    best = {}
    for itrk, track in enumerate(tracks):
        for det in track.detectors:
            key = (det, track.trkcls[det].CID)
            if key not in best or tracks[best[key]].chi2ndof > track.chi2ndof:
                best[key] = itrk
    return [t for i, t in enumerate(tracks) if all(best[(det, t.trkcls[det].CID)] == i for det in t.detectors)]


def remove_tracks_with_shared_clusters_iterative(tracks):
    """Greedy: accept the best chi2/dof track, drop every track sharing a cluster with it, repeat (only accepted
    tracks block clusters). Keeps every track the one-pass rule keeps, maybe more."""
    order = sorted(range(len(tracks)), key=lambda i: tracks[i].chi2ndof)
    used, keep = set(), set()
    for i in order:
        keys = [(det, tracks[i].trkcls[det].CID) for det in tracks[i].detectors]
        if any(k in used for k in keys):
            continue
        keep.add(i)
        used.update(keys)
    return [t for i, t in enumerate(tracks) if i in keep]


def resolve_shared_clusters(tracks, cfg):
    """The cluster-sharing policy: cut_allow_shared_clusters keeps all; cut_allow_shared_clusters_iterative the greedy
    removal; otherwise the one-pass removal."""
    if cfg["cut_allow_shared_clusters"]:
        return tracks
    if cfg.get("cut_allow_shared_clusters_iterative", False):
        return remove_tracks_with_shared_clusters_iterative(tracks)
    return remove_tracks_with_shared_clusters(tracks)
