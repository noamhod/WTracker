# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The chip alignment fit (port of the fit part of scripts/alignment_fitter_multirun.py).

The parameter blocks, always in this order, each one entry per fitted chip: x, y, theta, z (the plane's dz), tiltx,
tilty (rotations of the chip about the lab x and y axes through its centre, rad). ALIGNMENT.axes2align is any
combination of them, e.g. xytheta, xyztheta (adds dz; for cosmics, where the slopes vary) or tiltxtilty. The tilts are
seen through dz = tilt * (position on the chip), i.e. only with varying slopes (cosmics); a tilt common to all chips
is a rotation of the whole tracker, so the tilts need a reference chip whose tilts stay fixed.

The cost is -2lnL summed over the tracks (fit_method MLE, all tracks at once by alignment.fast.TrackBatch) or the
chi2 (fit_method CHI2, a numerical fit per track), plus Gaussian priors on the weak modes a straight-line fit is blind
to: the shear (dx, dy growing linearly with z), the torsion (theta growing with z) and the z-scale (dz growing with z),
with z measured from the reference chip(s). Minimized by Migrad from zero and from two random starts inside the bounds
(a fixed seed), which must all end in the same minimum.
"""
from __future__ import annotations

import re

import numpy as np
from iminuit import Minuit

from ..errors import WTrackerError
from ..fitting import lines
from ..fitting.material import MSLayers
from ..io.rootenv import import_root
from .fast import TrackBatch, tilt_about

ROOT = import_root()

AXBLOCKS = ("x", "y", "theta", "z", "tiltx", "tilty")
STEPS = {"x": 1e-3, "y": 1e-3, "theta": 1e-4, "z": 1e-3, "tiltx": 1e-4, "tilty": 1e-4}


def axes_blocks(axes):
    """The parameter blocks of axes2align, in the fixed order."""
    blocks = re.findall(r"theta|tiltx|tilty|x|y|z", axes)
    if len(blocks) == 0 or "".join(blocks) != axes or len(set(blocks)) != len(blocks):
        raise WTrackerError(f"unknown axes2align combination {axes!r} (blocks: x, y, theta, z, tiltx, tilty)")
    return [b for b in AXBLOCKS if b in blocks]


def init_params(axes, ndet2align, params):
    """dx, dy, dtheta, dz, tiltx, tilty (zeros for the blocks not fitted) and the number of blocks."""
    blocks = axes_blocks(axes)
    out = {b: [0] * ndet2align for b in AXBLOCKS}
    for ib, b in enumerate(blocks):
        out[b] = params[ib * ndet2align:(ib + 1) * ndet2align]
    return out["x"], out["y"], out["theta"], out["z"], out["tiltx"], out["tilty"], len(blocks)


def fit1(h, col, xmin, xmax):
    """A Gaussian fit over [xmin, xmax], its 95.45% band and whether the fit is valid. A failed fit (e.g. every entry
    outside the axis: the pulls before any alignment) leaves the band empty, since ROOT crashes computing it then
    (the user's combine of the E320 cosmics, 23 Dec 2026; the old script had the same call)."""
    g1 = ROOT.TF1("g1", "gaus", xmin, xmax)
    g1.SetLineColor(col)
    r = h.Fit(g1, "EMRSQ")
    ok = bool(r.Get()) and r.IsValid()
    h_band = h.Clone("band")
    h_band.Reset()
    h_band.SetFillColorAlpha(ROOT.kBlue, 0.3)
    h_band.SetLineColorAlpha(ROOT.kBlue, 0.3)
    h_band.SetMarkerSize(0)
    if ok:
        ROOT.TVirtualFitter.GetFitter().GetConfidenceIntervals(h_band, 0.9545)
    return g1, h_band, ok


def minimize_migrad(cost, ranges, steps, nrestarts=2, ntries=5, log=print):
    """Migrad+Hesse from zero, then again from random points inside the bounds (seed 1234): all must end in the same
    minimum. (Powell stopped early: its tolerance is relative to the cost, ~20 units of -2lnL, several sigma.)"""
    lo, hi = np.array(ranges, dtype=float).T
    rnd = np.random.default_rng(1234)
    starts = [np.zeros(len(lo))] + [0.5 * (lo + hi) + 0.6 * (hi - lo) * (rnd.random(len(lo)) - 0.5) for i in range(nrestarts)]
    fits = []
    for i, p0 in enumerate(starts):
        m = Minuit(cost, p0)
        m.errordef = 1  # the cost is -2lnL
        m.limits = ranges
        m.errors = steps
        for itry in range(ntries):
            m.migrad()
            if m.valid:
                break
        m.hesse()
        log(f"Migrad from {'zero' if i == 0 else f'random start {i}'}: -2lnL={m.fval:.3f}, valid={m.valid}, {m.nfcn} cost evaluations")
        fits.append(m)
    ok = [m for m in fits if m.valid]
    best = min(ok if len(ok) > 0 else fits, key=lambda m: m.fval)
    par, err = np.array(best.values), np.array(best.errors)
    for i, m in enumerate(fits):
        d = np.max(np.abs(np.array(m.values) - par) / err)
        if d > 0.1:
            log(f"WARNING: start {i} ended {m.fval - best.fval:+.3f} in -2lnL and up to {d:.1f} sigma away from the best minimum")
    log(f"Best minimum -2lnL={best.fval:.3f}, reached by {sum(np.max(np.abs(np.array(m.values) - par) / err) <= 0.1 for m in fits)} of {len(fits)} starts")
    f = best.fmin
    log(f"Minuit status of the best minimum: valid={f.is_valid}, EDM={f.edm:.3g}, {best.nfcn} cost evaluations (Migrad and "
        f"Hesse), covariance accurate={f.has_accurate_covar}, positive definite={f.has_posdef_covar}, made positive "
        f"definite={f.has_made_posdef_covar}, Hesse failed={f.hesse_failed}, EDM above maximum={f.is_above_max_edm}, call "
        f"limit reached={f.has_reached_call_limit}, parameters at a limit={f.has_parameters_at_limit}")
    for i in np.where((par - lo < 0.01 * (hi - lo)) | (hi - par < 0.01 * (hi - lo)))[0]:
        log(f"WARNING: parameter {i} = {par[i]:.4g} is at its bound {ranges[i]}, widen alignmentbounds")
    return best


class ChipFit:
    """refdet: the chips not fitted (the references and, with alignment_stave = 0/1, the other stave's chips);
    fixdet: the latter only (no tracks, not references: kept out of the weak-mode prior)."""

    def __init__(self, cfg, geo, fitter, refdet, fixdet, log=print):
        self.cfg, self.geo, self.fitter, self.log = cfg, geo, fitter, log
        self.material, self.cerr = fitter.material, fitter.errors
        self.refdet, self.fixdet = list(refdet), list(fixdet)
        self.aligned = [d for d in cfg["detectors"] if d not in self.refdet]
        self.det_map = {det: i for i, det in enumerate(self.aligned)}
        self._centres = {}

    # ------------------------------------------------------------------------------------------------ track data
    def chip_centre(self, det):
        """The chip centre (local 0,0) in the TnoG frame with this config's alignment: the tilts rotate about it."""
        if det not in self._centres:
            self._centres[det] = list(self.geo.undo_global_offsets(self.geo.to_lab([0., 0., 0.], det)))
        return self._centres[det]

    def fit_data(self, track):
        """(detectors, array of x, y, z, ex, ey, x/X0 and the chip centre xc, yc, zc per plane, and with
        fit_material_layers all the material along the track, else None)."""
        cls = [track.trkcls[det] for det in track.detectors]
        rows = [[c.xTnoGmm, c.yTnoGmm, c.zTnoGmm, self.cerr.x(c), self.cerr.y(c), self.material.plane_xX0(c.y)]
                + self.chip_centre(c.det) for c in cls]
        return (list(track.detectors), np.array(rows), MSLayers(self.material, cls) if self.cfg["fit_material_layers"] else None)

    def refit_track(self, dets, coords, dx_f, dy_f, dt_f, dz_f, ax_f=None, ay_f=None):
        """One track refitted with the constants (fit_method CHI2; MLE goes through TrackBatch)."""
        cfg = self.cfg
        w = coords.copy()
        for i, det in enumerate(dets):
            if det not in self.refdet and det in self.det_map:
                idx = self.det_map[det]
                if ax_f is not None and (ax_f[idx] != 0 or ay_f[idx] != 0):  # the tilts about the chip centre first
                    w[i, 0], w[i, 1], w[i, 2] = tilt_about(*w[i, 0:3], *w[i, 6:9], ax_f[idx], ay_f[idx])
                theta = dt_f[idx]
                c, s = np.cos(theta), np.sin(theta)
                x_old, y_old = w[i, 0], w[i, 1]
                w[i, 0] = x_old * c - y_old * s + dx_f[idx]
                w[i, 1] = x_old * s + y_old * c + dy_f[idx]
                w[i, 2] = w[i, 2] + dz_f[idx]  # the plane's dz: the hit is where it is in x, y, but at z+dz
        x, y, z = w[:, 0], w[:, 1], w[:, 2]
        ex, ey = w[:, 3], w[:, 4]
        ez = np.zeros_like(ex)
        xX0 = w[:, 5] if w.shape[1] > 5 else None
        nll = None
        if cfg["fit_method"] == "CHI2":
            params, parerr, parcov, chisq, ndof, success = lines.fit_chi2(x, y, z, ex, ey, ez)
        elif cfg["fit_method"] == "MLE":
            params, parerr, parcov, nll, chisq, ndof, success = lines.fit_mle(
                x, y, z, ex, ey, ez, self.material, cfg["fit_theta2_pMeV"], fixtheta2=True,
                chi2_with_theta2=cfg["fit_chi2_with_theta2"], runsimplex=True, xX0=xX0)
        else:
            raise WTrackerError(f"the alignment supports fit_method CHI2 and MLE, not {cfg['fit_method']}")
        return chisq, ndof, nll, success

    def refit_tracks(self, track_data, dx_f, dy_f, dt_f, dz_f, ax_f=None, ay_f=None):
        """(chisq, ndof, nll, success) of every track for the given constants."""
        if self.cfg["fit_method"] == "MLE":
            chisq, ndof, nll = TrackBatch(track_data, self.det_map, self.cfg, self.material).refit(dx_f, dy_f, dt_f, dz_f, ax_f, ay_f)
            return list(zip(chisq, ndof, nll, np.isfinite(chisq) & np.isfinite(nll)))
        return [self.refit_track(dets, coords, dx_f, dy_f, dt_f, dz_f, ax_f, ay_f) for dets, coords, _ in track_data]

    # ------------------------------------------------------------------------------------------------ weak modes
    def zrel(self):
        """The z of every fitted chip from the mean z of the real references (not the held-fixed chips)."""
        cfg = self.cfg
        zref_dets = [d for d in self.refdet if d not in self.fixdet]
        zref = np.mean([cfg["rdetectors"][d][2] for d in zref_dets]) if len(zref_dets) > 0 else 0.0
        return np.array([cfg["rdetectors"][d][2] - zref for d in self.aligned])

    # ------------------------------------------------------------------------------------------------ the fit
    def fit(self, tracks, axes):
        """Returns params, parerr, parcov, the cost at the minimum, valid."""
        cfg = self.cfg
        ndet2align = len(self.aligned)
        nparperdet = len(axes_blocks(axes))
        track_data = [self.fit_data(t) for t in tracks]
        batch = TrackBatch(track_data, self.det_map, cfg, self.material) if cfg["fit_method"] == "MLE" else None
        zrel = self.zrel()
        zz = float((zrel * zrel).sum()) if len(zrel) > 0 else 1.0
        sig_shear = cfg["alignment_shear_prior"]
        sig_torsion = cfg["alignment_torsion_prior"]
        sig_zscale = cfg["alignment_zscale_prior"]
        blocks = axes_blocks(axes)

        def weakmode_penalty(dx_f, dy_f, dt_f, dz_f):
            pen = 0.0
            if sig_shear > 0:
                ax = float((zrel * np.asarray(dx_f)).sum()) / zz
                ay = float((zrel * np.asarray(dy_f)).sum()) / zz
                pen += (ax / sig_shear) ** 2 + (ay / sig_shear) ** 2
            if sig_torsion > 0:
                b = float((zrel * np.asarray(dt_f)).sum()) / zz
                pen += (b / sig_torsion) ** 2
            if sig_zscale > 0 and "z" in blocks:
                c = float((zrel * np.asarray(dz_f)).sum()) / zz
                pen += (c / sig_zscale) ** 2
            return pen

        def cost(params):
            dx_f, dy_f, dt_f, dz_f, ax_f, ay_f, _ = init_params(axes, ndet2align, params)
            total = weakmode_penalty(dx_f, dy_f, dt_f, dz_f)
            if batch is not None:
                return total + float(batch.nll(dx_f, dy_f, dt_f, dz_f, ax_f, ay_f).sum())
            for dets, coords, _ in track_data:
                chisq, ndof, nll, success = self.refit_track(dets, coords, dx_f, dy_f, dt_f, dz_f, ax_f, ay_f)
                if not success:
                    total += 1e9  # a huge penalty
                    continue
                total += chisq
            return total

        b = cfg["alignmentbounds"]
        ranges = []
        if "x" in blocks:
            ranges.extend([(b["dx"]["min"], b["dx"]["max"])] * ndet2align)
        if "y" in blocks:
            ranges.extend([(b["dy"]["min"], b["dy"]["max"])] * ndet2align)
        if "theta" in blocks:
            ranges.extend([(b["theta"]["min"], b["theta"]["max"])] * ndet2align)
        if "z" in blocks:  # optional "dz" bounds (default +-0.2 mm)
            ranges.extend([(b.get("dz", {"min": -0.2})["min"], b.get("dz", {"max": +0.2})["max"])] * ndet2align)
        for bl in ("tiltx", "tilty"):  # optional tilt bounds (rad, default +-0.03)
            if bl in blocks:
                ranges.extend([(b.get(bl, {"min": -0.03})["min"], b.get(bl, {"max": +0.03})["max"])] * ndet2align)
        n_params = nparperdet * ndet2align
        if batch is not None:
            self.log(f"Starting Migrad Alignment with Hesse errors ({len(track_data)} tracks, {n_params} parameters)...")
            steps = [STEPS[blocks[i // ndet2align]] for i in range(n_params)]
            m = minimize_migrad(cost, ranges, steps, log=self.log)
            parcov = np.array(m.covariance).tolist() if m.covariance is not None else None
            return np.array(m.values), np.array(m.errors), parcov, m.fval, m.valid
        # CHI2: Powell, then Hesse at its minimum (as before)
        from scipy.optimize import minimize
        self.log("Starting Powell Alignment with Hesse errors...")
        result = minimize(cost, np.zeros(n_params), method="Powell", bounds=tuple(ranges), options={"disp": True, "maxiter": 2000})
        self.log(f"Powell: success={result.success}, {result.nfev} cost evaluations, {result.nit} iterations, cost={result.fun:.6g} "
                 f"({result.message})")
        m = Minuit(cost, result.x)
        m.hesse()
        return result.x, np.array(m.errors), None, result.fun, result.success
