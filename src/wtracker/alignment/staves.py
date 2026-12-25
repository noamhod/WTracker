# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The stave-to-stave alignment, ``wtracker align staves`` (port of scripts/stave_alignment_fitter.py): step 2 of the ELI
alignment, after each stave was aligned internally with ``wtracker align chips``.

Fits the rigid move of one stave relative to the other, which is held fixed, from the tracks that cross both staves.
Six parameters, exactly the move the geometry applies (ALIGNMENT.deltax .. deltathetaz):
    r -> R (r - P) + P + D,   R = Rz(deltathetaz) Ry(deltathetay) Rx(deltathetax),   P = stavepivot,   D = (deltax, deltay, deltaz)
The reco positions already carry the move of the job, so the fit finds an increment on top of it; the written layer
has the two combined. Every track's straight lines are refitted for every trial move (the lines are profiled out) and
the total chi2 of the cross tracks is minimised with Gauss-Newton on the exact (not linearised) move. The lines are
fitted as in the reco: the hit errors and, with fit_material_layers, the scattering in all the material on the track.
The track selection is that of the chip alignment (alignment.chips): the CUTS applied again (they can only narrow
those of the analysis) and the per-run butterfly.

Outputs in <output_root>/<job>/alignment/[iter<N>/]<name>_stave<N>/ (iter<N>: see io/paths.py):
    <stem>.pdf / .root      page 1 chi2/ndof, pages 2-5 leave-one-out residuals per chip before/after the fit, then the
                            pages of the chip alignment for the cross-stave tracks as reconstructed (before the fit)
    <stem>.pkl              everything (the increment, its covariance, the per-run and trimmed fits, the chi2/ndof)
    <stem>_alignment.toml   the job's alignment layer with the new move of the moving stave
    <stem>_config_lines.txt the same as old-style [ALIGNMENT] lines
"""
from __future__ import annotations

import array
import collections
import math
import pickle
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..config import toml_io
from ..config.legacy import _docs, _subtables, tables_of
from ..config.resolve import stave_centre, stave_rotation
from ..config.schema import SCHEMA
from ..errors import WTrackerError
from ..fitting import lines
from ..fitting.covariance import Cxy, scattering_structure
from ..fitting.loo import loo_residuals
from ..fitting.track_fit import TrackFitter
from ..geometry import Geometry
from ..io import eventstore
from ..io.paths import RunPaths, cuts_vs_analysis, find_raw_file, iter_dir, stale_alignment
from ..io.rootenv import import_root
from ..io.runs import facility_of
from ..plotting import set_style
from ..reco.selections import Selections
from ..analysis.combine import butterfly_cut, pass_alignment_selections
from .history import fit_record
from .fitlog import POINTER, FitLog, comment_block

ROOT = import_root()

NAMES = ["deltax", "deltay", "deltaz", "deltathetax", "deltathetay", "deltathetaz"]
UNITS = ["um", "um", "um", "mrad", "mrad", "mrad"]
STEPS = np.array([1e-4, 1e-4, 1e-4, 1e-7, 1e-7, 1e-7])  # finite-difference steps of the Jacobian: 0.1 um and 0.1 urad
CUTS = ["alignment selections", "butterfly"]
zELIwall = -1000  # mm
absRes = 0.05
nResBins = 50


def angles_of(R):
    """R = Rz Ry Rx -> (tx, ty, tz), the inverse of stave_rotation."""
    ty = -math.asin(max(-1., min(1., R[2, 0])))
    tx = math.atan2(R[2, 1], R[2, 2])
    tz = math.atan2(R[1, 0], R[0, 0])
    return tx, ty, tz


def compose(old, inc):
    """Two moves about the same pivot, inc after old: R = Ri Ro, D = Ri Do + Di."""
    Ro = stave_rotation(*old[3:])
    Ri = stave_rotation(*inc[3:])
    D = Ri @ np.array(old[:3]) + np.array(inc[:3])
    return np.array(list(D) + list(angles_of(Ri @ Ro)))


@dataclass
class StaveAlignmentResult:
    outdir: Path
    n_cross: int
    n_single: int
    increment: np.ndarray
    new: np.ndarray
    layer: Path
    seconds: float = 0.


class StaveAlignment:
    def __init__(self, cfgs, output_root, name, moving_stave=1, sigma=-1., trim=0.9, log=print):
        if not cfgs:
            raise WTrackerError("align staves needs at least one run")
        log = self.fitlog = FitLog(log)    # everything printed from here on also goes into the layer
        self.cfgs = cfgs
        self.cfg = cfg = next(iter(cfgs.values()))
        self.output_root = Path(output_root)
        self.name, self.trim, self.log = name, trim, log
        self.SIGMA = sigma
        if sigma > 0 and cfg["use_const_clserr_for_algnmnt"] > 0 and abs(sigma - cfg["use_const_clserr_for_algnmnt"]) > 1e-12:
            raise WTrackerError(f"--sigma {sigma} differs from use_const_clserr_for_algnmnt = {cfg['use_const_clserr_for_algnmnt']}, "
                                "which is used everywhere else")
        if moving_stave not in cfg["staves"] or len(cfg["staves"]) != 2:
            raise WTrackerError(f"needs exactly two staves and --stave one of them: staves={cfg['staves']}, --stave {moving_stave}")
        if cfg["alignment_stave_tracks"] == "single":
            raise WTrackerError("CUTS.combine_stave_tracks = single: no cross-stave track can pass it (use cross or all)")
        self.MOV = moving_stave
        self.FIX = [s for s in cfg["staves"] if s != moving_stave][0]
        pp = cfg["stave_move_pars"]
        if moving_stave in pp["stavepivot"]:
            self.P = np.array(pp["stavepivot"][moving_stave])
        else:  # the default pivot (as in the reco): the stave's centre; written into the new layer
            self.P = np.array(stave_centre(cfg.map, moving_stave))
            log(f"stave {moving_stave} has no ALIGNMENT.stavepivot: its centre {self.P.tolist()} is used (and written into the new layer)")
        self.OLD = np.array([pp["deltax"][moving_stave], pp["deltay"][moving_stave], pp["deltaz"][moving_stave],
                             pp["deltathetax"][moving_stave] * np.pi / 180., pp["deltathetay"][moving_stave] * np.pi / 180.,
                             pp["deltathetaz"][moving_stave] * np.pi / 180.])
        self.geo = Geometry(cfg)
        self.fitter = TrackFitter(cfg, self.geo)
        self.material, self.cerr = self.fitter.material, self.fitter.errors
        self.sel = Selections(cfg, self.geo)
        # the scattering variance of one full chip at the fixed momentum of the config (as in the reco)
        self.TH2 = float(np.exp(self.material.highland_log_theta_sq(cfg["fit_theta2_pMeV"]))) if cfg["fit_material_layers"] else 0.
        job = cfg.job.name if cfg.job else "nojob"
        self.outdir = iter_dir(self.output_root / job / "alignment", cfg.job) / f"{name}_stave{moving_stave}"
        self.stem = f"{name}_stave{moving_stave}"

    def path(self, sfx):
        return self.outdir / f"{self.stem}{sfx}"

    # -------------------------------------------------------------------------------- the model
    def move_hits(self, H, mov, p):
        """H: (n, 3) hit positions, mov: mask of the moving-stave hits, p: the 6 parameters (mm, rad)."""
        X = H.copy()
        if np.any(mov):
            R = stave_rotation(p[3], p[4], p[5])
            X[mov] = (R @ (H[mov] - self.P).T).T + self.P + p[:3]
        return X

    def errs(self, t, d):
        if self.SIGMA > 0:
            return self.SIGMA, self.SIGMA
        return self.cerr.x(t.trkcls[d]), self.cerr.y(t.trkcls[d])

    def scattering(self, t, dets):
        """The scattering part (Cx, Cy) of the hits' covariance V = diag(E^2) + TH2 C; None without layers."""
        if not self.cfg["fit_material_layers"]:
            return None
        cls = [t.trkcls[d] for d in dets]
        return Cxy(scattering_structure(np.array([c.zTnoGmm for c in cls]), self.material.clusters_xX0(cls), self.material))

    def weights(self, E, C):
        """Per axis the matrix L with L^T L = V^-1: L (residuals) are then independent with unit errors."""
        if C is None:
            return [np.diag(1. / E[:, k]) for k in (0, 1)]
        return [np.linalg.inv(np.linalg.cholesky(np.diag(E[:, k] ** 2) + self.TH2 * C[k])) for k in (0, 1)]

    @staticmethod
    def fit_lines(X, W):
        """The best lines for the weights W: [(a, b) of x = a + b z, (a, b) of y = a + b z]."""
        A = np.vstack([np.ones(len(X)), X[:, 2]]).T
        ab = []
        for k in (0, 1):
            LA = W[k] @ A
            ab.append(np.linalg.solve(LA.T @ LA, LA.T @ (W[k] @ X[:, k])))
        return A, ab

    def residuals(self, rec, p):
        """The independent unit-error residuals (x then y): their sum of squares is the chi2."""
        X = self.move_hits(rec["H"], rec["mov"], p)
        A, ab = self.fit_lines(X, rec["W"])
        return np.concatenate([rec["W"][k] @ (X[:, k] - A @ ab[k]) for k in (0, 1)])

    def leave_one_out(self, rec, X, E):
        """(dx, dy, vx, vy) per hit for the hits X (moved or not): the track predicted from the OTHER hits minus the
        hit, and the variance of that prediction."""
        t = rec["trk"]
        th2 = t.theta2 if self.cfg["fit_chi2_with_theta2"] else 0.
        cls = [t.trkcls[d] for d in rec["dets"]]
        return loo_residuals(X[:, 0], X[:, 1], X[:, 2], E[:, 0], E[:, 1], self.material, self.material.clusters_xX0(cls), th2)

    def chi2ndof(self, rec, p):
        r = self.residuals(rec, p)
        return (r @ r) / (len(r) - 4)

    def fit(self, recs, nit=30, quiet=False):
        p = np.zeros(6)
        for it in range(nit):
            A = np.zeros((6, 6))
            g = np.zeros(6)
            c2 = 0.
            nd = 0
            for rec in recs:
                r = self.residuals(rec, p)
                J = np.zeros((len(r), 6))
                for k in range(6):
                    dp = np.zeros(6)
                    dp[k] = STEPS[k]
                    J[:, k] = (self.residuals(rec, p + dp) - self.residuals(rec, p - dp)) / (2 * STEPS[k])
                A += J.T @ J
                g += J.T @ r
                c2 += r @ r
                nd += len(r) - 4
            step = -np.linalg.solve(A, g)
            p += step
            if not quiet:
                self.log(f"   iteration {it + 1}: chi2/ndof = {c2 / nd:9.3f}   step " + " ".join(f"{s * 1e3:+.3f}" for s in step))
            if np.all(np.abs(step) < STEPS * 0.01):
                break
        C = np.linalg.inv(A)
        c2 = sum(self.chi2ndof(rec, p) * (2 * len(rec["dets"]) - 4) for rec in recs)
        nd = sum(2 * len(rec["dets"]) - 4 for rec in recs)
        return p, C, c2 / nd

    def show(self, p, C, scale, label):
        e = np.sqrt(np.diag(C)) * scale
        self.log(f"\n{label}")
        for i, (n, u) in enumerate(zip(NAMES, UNITS)):
            self.log(f"   {n:12s} {p[i] * 1e3:+10.3f} +- {e[i] * 1e3:7.3f} {u:5s}  ({abs(p[i]) / e[i]:6.1f} sigma)")

    # -------------------------------------------------------------------------------- the tracks
    def collect(self):
        """The selected cross-stave tracks and, as a reference, the single-stave ones (the same cuts without the
        CUTS.combine_stave_tracks split)."""
        cfg, MOV, FIX = self.cfg, self.MOV, self.FIX
        flow_cross, flow_single = collections.Counter(), collections.Counter()
        c2reco_all, nmaxcls_all = [], 0
        cross, single = [], []
        for run, rcfg in self.cfgs.items():
            raw = find_raw_file(rcfg["inputfile"], rcfg["is_file_per_shot"])
            paths = RunPaths(self.output_root, rcfg.job.name, run, raw, facility_of(rcfg["inputfile"]), rcfg["hfilesufx"])
            path = paths.dir / f"{paths.stem}_alltrks.pkl"
            if not path.exists():
                self.log(f"WARNING: {path} does not exist, skipping run {run}")
                continue
            stale = stale_alignment(rcfg, paths)
            if stale:
                raise WTrackerError(f"run {run}: {'; '.join(stale)} - rerun `wtracker reco` and `wtracker analyze` on it "
                                    "first (a fit on these tracks would add its result to the wrong constants)")
            loose, record = cuts_vs_analysis(rcfg, paths)
            if loose and record == "analysis":
                raise WTrackerError(f"run {run}: the cuts here can only narrow those of the analysis, whose tracks they "
                                    f"read: {'; '.join(loose)}. Narrow them again, or rerun `wtracker analyze` with the wider cuts")
            if loose:
                self.log(f"WARNING: run {run}: its analysis left no record of its cuts; against those of its "
                         f"reconstruction: {'; '.join(loose)}")
            for e in eventstore.read_file(path):
                t = e["track"]
                dets = list(t.detectors)
                stv = np.array([cfg["det2stvchp"][d][0] for d in dets])
                iscross = np.any(stv == MOV) and np.any(stv == FIX)
                if iscross:
                    c2reco_all.append(t.chi2ndof)
                    nmaxcls_all += t.maxcls > cfg["cut_maxcls"]
                flow = flow_cross if iscross else flow_single
                checks = (lambda: pass_alignment_selections(t, cfg, self.sel, self.cerr, stave_split=iscross),
                          lambda: butterfly_cut(t, rcfg))
                failed = next((c for c, ok in zip(CUTS, checks) if not ok()), None)
                if failed is not None:
                    flow[failed] += 1
                    continue
                H = np.array([[t.trkcls[d].xTnoGmm, t.trkcls[d].yTnoGmm, t.trkcls[d].zTnoGmm] for d in dets])
                E = np.array([self.errs(t, d) for d in dets])
                loc = [(t.trkcls[d].xmm, t.trkcls[d].ymm, t.trkcls[d].zmm) for d in dets]
                C = self.scattering(t, dets)
                rec = {"run": run, "dets": dets, "H": H, "W": self.weights(E, C), "mov": (stv == MOV), "loc": loc}
                if iscross:  # for the chip-alignment pages: the track, and the cluster errors even with --sigma
                    rec["trk"] = t
                    rec["E"] = E
                    rec["Ecls"] = np.array([(self.cerr.x(t.trkcls[d]), self.cerr.y(t.trkcls[d])) for d in dets])
                    rec["C"] = C
                    rec["Wcls"] = self.weights(rec["Ecls"], C)
                    cross.append(rec)
                else:
                    single.append(rec)
        return cross, single, flow_cross, flow_single, np.array(c2reco_all), nmaxcls_all

    # -------------------------------------------------------------------------------- run
    def run(self) -> StaveAlignmentResult:
        t0 = time.time()
        cfg, log, MOV = self.cfg, self.log, self.MOV
        set_style()
        cross, single, flow_cross, flow_single, c2reco_all, nmaxcls_all = self.collect()
        lo, hi = cfg["chi2dofalgn_min"], cfg["chi2dofalgn_max"]
        log(f"\nthe alignment selection (CUTS): cut_chi2dof=[{lo:g},{hi:g}] cut_maxcls={cfg['cut_maxcls']} "
            f"cut_dk_algn={cfg['cut_dk_algn']} cut_antidk_algn={cfg['cut_antidk_algn']} combine_stave_tracks={cfg['alignment_stave_tracks']}")
        if len(c2reco_all) > 0:
            q = np.percentile(c2reco_all, [5, 50, 95])
            log(f"   cross-stave tracks in the pickles: {len(c2reco_all)}, reco chi2/ndof 5/50/95% = {q[0]:.2f}/{q[1]:.2f}/{q[2]:.2f}; "
                f"{np.sum((c2reco_all < lo) | (c2reco_all > hi))} outside cut_chi2dof, {nmaxcls_all} above cut_maxcls")
        log("   cross-stave tracks rejected by: " + ", ".join(f"{c} {flow_cross[c]}" for c in CUTS) + f"  ->  selected {len(cross)}")
        log("   single-stave tracks (same cuts without the stave split) rejected by: " + ", ".join(f"{c} {flow_single[c]}" for c in CUTS) + f"  ->  selected {len(single)}")
        log(f"cross-stave tracks: {len(cross)}   single-stave tracks: {len(single)}")
        log("cross-stave tracks per run: " + str(dict(collections.Counter(r["run"] for r in cross))))
        nmin = max(50, cfg["alignmentmintrks"])
        if len(cross) < nmin:
            raise WTrackerError(f"fewer than {nmin} selected cross-stave tracks: not enough for a 6-parameter fit (cut_chi2dof too tight?)")
        log(f"moving stave {MOV} (fixed stave {self.FIX}), pivot P = {self.P.tolist()} mm")
        log("the move already in the config (the reco used it): " + "  ".join(f"{n}={v * 1e3:+.2f} {u}" for n, v, u in zip(NAMES, self.OLD, UNITS)))
        log("hit errors: " + (f"constant {self.SIGMA * 1e3:.1f} um" if self.SIGMA > 0 else "the cluster errors of the alignment"))
        log("scattering: " + (f"all the material along the track (fit_material_layers), p = {cfg['fit_theta2_pMeV']:g} MeV"
                              if cfg["fit_material_layers"] else "not included (fit_material_layers is off)"))

        # the fit
        log("\nFIT, all cross-stave tracks:")
        p, C, c2n = self.fit(cross)
        scale = math.sqrt(max(c2n, 1.))  # inflate the errors by sqrt(chi2/ndof) when it is above 1
        c_before = np.array([self.chi2ndof(r, np.zeros(6)) for r in cross])
        c_after = np.array([self.chi2ndof(r, p) for r in cross])
        c_single = np.array([self.chi2ndof(r, np.zeros(6)) for r in single]) if len(single) > 0 else np.array([np.nan])
        self.show(p, C, scale, f"increment on top of the config's move, {len(cross)} tracks (errors scaled by sqrt(chi2/ndof) = {scale:.2f}):")
        log(f"   median chi2/ndof of the cross-stave tracks: {np.median(c_before):.2f} -> {np.median(c_after):.2f}   (single-stave tracks: {np.median(c_single):.2f})")
        cor = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
        log("   correlations:\n" + "\n".join("      " + f"{NAMES[i]:12s}" + " ".join(f"{cor[i, j]:+5.2f}" for j in range(6)) for i in range(6)))
        # robustness: trimmed, and per run
        keep = [r for r, c in zip(cross, c_after) if c <= np.percentile(c_after, 100 * self.trim)]
        pt, Ct, _ = self.fit(keep, quiet=True)
        log(f"\ntrimmed (best {100 * self.trim:.0f}%, {len(keep)} tracks): " + "  ".join(f"{n}={v * 1e3:+.2f}" for n, v in zip(NAMES, pt)))
        log("per run (runs with at least 30 cross-stave tracks):")
        perrun = {}
        for run in self.cfgs:
            rr = [r for r in cross if r["run"] == run]
            if len(rr) < 30:
                log(f"   run {run}: {len(rr)} cross-stave tracks, skipped")
                continue
            pr, Cr, c2r = self.fit(rr, quiet=True)
            er = np.sqrt(np.diag(Cr)) * math.sqrt(max(c2r, 1.))
            perrun[run] = (pr, er)
            log(f"   run {run} ({len(rr):4d}): " + "  ".join(f"{n}={v * 1e3:+8.2f}+-{s * 1e3:5.2f}" for n, v, s in zip(NAMES, pr, er)))

        # the new constants: the fitted increment composed with the config's move
        NEW = compose(self.OLD, p)
        pp = cfg["stave_move_pars"]

        def fmt(stv, i):
            if stv != MOV:
                return f"{stv}:{pp[NAMES[i]][stv]:g}"
            v = NEW[i] if i < 3 else NEW[i] * 180. / np.pi
            return f"{stv}:{v:.6f}"
        cfg_lines = [f"{n:11s} = " + " ".join(fmt(stv, i) for stv in cfg["staves"]) for i, n in enumerate(NAMES)]
        log(f"\nthe new total move of stave {MOV} (config's move + this fit): " + "  ".join(f"{n}={v * 1e3:+.2f} {u}" for n, v, u in zip(NAMES, NEW, UNITS)))
        log("config lines for [ALIGNMENT] (shifts in mm, rotations in degrees; stavepivot unchanged):")
        for ln in cfg_lines:
            log("   " + ln)
        c_reco = self.closure(cross, p, NEW)

        # outputs
        self.outdir.mkdir(parents=True, exist_ok=True)
        self.path("_config_lines.txt").write_text("\n".join(cfg_lines) + "\n")
        with open(self.path(".pkl"), "wb") as f:
            pickle.dump({"job": cfg.job.name if cfg.job else None, "runs": list(self.cfgs), "moving_stave": MOV, "pivot": self.P,
                         "old": self.OLD, "increment": p, "cov": C, "scale": scale, "new": NEW, "trimmed": pt, "perrun": perrun,
                         "chi2ndof_before": c_before, "chi2ndof_after": c_after, "chi2ndof_single": c_single,
                         "chi2ndof_reco": np.array(c_reco), "lines": cfg_lines,
                         "selection": {"chi2dofalgnrange": (lo, hi), "cut_maxcls": cfg["cut_maxcls"], "cut_dk_algn": cfg["cut_dk_algn"],
                                       "cut_antidk_algn": cfg["cut_antidk_algn"], "alignment_stave_tracks": cfg["alignment_stave_tracks"],
                                       "rejected_cross": dict(flow_cross), "rejected_single": dict(flow_single),
                                       "reco_chi2ndof_cross_all": c2reco_all}}, f, protocol=pickle.HIGHEST_PROTOCOL)
        self.write_layer(NEW)
        self.pages(cross, p, c_before, c_after, c_single)
        log(f"\nwritten: {self.path('_config_lines.txt')}\n         {self.path('.pkl')}\n         {self.path('.pdf')}\n"
            f"         {self.path('.root')}\n         {self.path('_alignment.toml')}")
        return StaveAlignmentResult(self.outdir, len(cross), len(single), p, NEW, self.path("_alignment.toml"), time.time() - t0)

    def closure(self, cross, p, NEW):
        """Recompute the moving-stave hits from their chip-local coordinates with the new constants, through the
        geometry as the next reco will, and compare with the fitted model."""
        cfg, log, MOV = self.cfg, self.log, self.MOV

        def reco_positions(rec, geo):
            X = rec["H"].copy()
            for k, (d, (xl, yl, zl)) in enumerate(zip(rec["dets"], rec["loc"])):
                X[k] = geo.undo_global_offsets(geo.to_lab([xl, yl, zl], d))
            return X
        dev0 = max(np.abs(reco_positions(r, self.geo) - r["H"]).max() for r in cross[:300])
        m2 = dict(cfg.map)
        m2["stave_move"] = dict(cfg["stave_move"])
        R_new = stave_rotation(*NEW[3:])
        m2["stave_move"][MOV] = {"on": True, "P": self.P.tolist(), "D": NEW[:3].tolist(), "T": NEW[3:].tolist(), "M": (R_new - np.eye(3)).tolist()}
        geo2 = Geometry(m2)
        dev1, c_reco = 0., []
        for r in cross:
            X = reco_positions(r, geo2)
            dev1 = max(dev1, np.abs(X - self.move_hits(r["H"], r["mov"], p)).max())
            rr = dict(r)
            rr["H"] = X
            c_reco.append(self.chi2ndof(rr, np.zeros(6)))
        log(f"\nclosure: the config's constants reproduce the stored hit positions to {dev0 * 1e3:.4f} um"
            + ("" if dev0 < 1e-5 else "   <-- NOT the config the reco ran with?"))
        log(f"closure: the new constants through the geometry vs the fitted model: max deviation {dev1 * 1e3:.4f} um")
        log(f"closure: median cross-stave chi2/ndof with the new constants through the geometry: {np.median(c_reco):.2f}")
        return c_reco

    def write_layer(self, NEW):
        """The job's alignment layer with the new move of the moving stave (shifts in mm, rotations in degrees)."""
        cfg, MOV = self.cfg, self.MOV
        values = {(k.section, k.name): cfg.values[k.name] for k in SCHEMA
                  if k.layer == "alignment" and cfg.values.get(k.name) is not None}
        for i, n in enumerate(NAMES):
            cur = dict(values.get(("ALIGNMENT", n)) or {})
            cur[MOV] = float(NEW[i] if i < 3 else NEW[i] * 180. / np.pi)
            values[("ALIGNMENT", n)] = cur
        pivots = dict(values.get(("ALIGNMENT", "stavepivot")) or {})
        if MOV not in pivots:  # the default pivot the fit used
            values[("ALIGNMENT", "stavepivot")] = {**pivots, MOV: self.P.tolist()}
        tables = tables_of(values)
        header = (f"alignment {self.stem}\nwritten by `wtracker align staves` on {time.strftime('%Y-%m-%d %H:%M')} from job "
                  f"{cfg.job.name if cfg.job else '?'}, runs {', '.join(str(r) for r in self.cfgs)}: stave {MOV} moved, stave {self.FIX} fixed\n"
                  + fit_record(cfg, "staves", self.cfgs, moved=MOV, fixed=self.FIX) + "\n"
                  "layer: alignment  (keys documented in docs/configuration.md)\n" + POINTER)
        report = comment_block("the fit: what `wtracker align staves` printed", self.fitlog.lines, self.output_root)
        self.path("_alignment.toml").write_text(toml_io.dumps(tables, docs=_docs(tables), header=header, subtable_keys=_subtables(tables))
                                                + report)

    # -------------------------------------------------------------------------------- the pages
    def pages(self, cross, p, c_before, c_after, c_single):
        cfg, MOV = self.cfg, self.MOV
        fpdf = str(self.path(".pdf"))
        histos = {}

        def H1(name, title, n, lo, hi):
            histos[name] = ROOT.TH1D(name, title, n, lo, hi)
            return histos[name]
        lgb = array.array("d", np.logspace(-1, 4, 101))
        for tag, vals, col in (("before", c_before, ROOT.kRed), ("after", c_after, ROOT.kBlue), ("single", c_single, ROOT.kGray + 2)):
            h = ROOT.TH1D(f"h_chi2_{tag}", ";#chi^{2}/N_{dof};Tracks", 100, lgb)
            for v in vals:
                if np.isfinite(v):
                    h.Fill(v)
            h.SetLineColor(col)
            h.SetLineWidth(2)
            histos[h.GetName()] = h
        # the residuals of the cross-stave tracks per chip, before and after: a wide window (before the fit the stave
        # offset spreads them to about +-0.7 mm) and a narrow one (after the fit)
        RANGES = (("wide", 1.0), ("zoom", 0.1))
        for det in cfg["detectors"]:
            for ax in ("x", "y"):
                for rng, lim in RANGES:
                    for tag in ("before", "after"):
                        H1(f"h_d{ax}_{rng}_{tag}_{det}", f"{det} (cross-stave tracks);#Delta{ax}_{{LOO}} = {ax}_{{trk}}^{{LOO}}-{ax}_{{cls}} [mm];Hits", 100, -lim, +lim)
        for r in cross:
            for tag, q in (("before", np.zeros(6)), ("after", p)):
                dx, dy, _, _ = self.leave_one_out(r, self.move_hits(r["H"], r["mov"], q), r["E"])
                for k, d in enumerate(r["dets"]):
                    for rng, _ in RANGES:
                        histos[f"h_dx_{rng}_{tag}_{d}"].Fill(dx[k])
                        histos[f"h_dy_{rng}_{tag}_{d}"].Fill(dy[k])
        pages = []
        # page 1: chi2/ndof, log x (before and after) and linear x (after vs the single-stave tracks)
        cnv = ROOT.TCanvas("cnv_chi2", "", 2500, 1000)
        cnv.Divide(2, 1)
        cnv.cd(1)
        ROOT.gPad.SetLogx()
        ROOT.gPad.SetTicks(1, 1)
        hb, ha, hs = histos["h_chi2_before"], histos["h_chi2_after"], histos["h_chi2_single"]
        if hs.Integral() > 0:
            hs.Scale(hb.Integral() / hs.Integral())
        hb.SetMaximum(1.2 * max(hb.GetMaximum(), ha.GetMaximum(), hs.GetMaximum()))
        hb.SetTitle(f"stave {MOV} rigid move: cross-stave tracks before/after, single-stave (scaled);#chi^{{2}}/N_{{dof}};Tracks")
        hb.Draw("hist")
        ha.Draw("hist same")
        hs.Draw("hist same")
        leg = ROOT.TLegend(0.50, 0.70, 0.88, 0.88)
        leg.AddEntry(hb, f"cross, before (median {np.median(c_before):.1f})", "l")
        leg.AddEntry(ha, f"cross, after (median {np.median(c_after):.1f})", "l")
        leg.AddEntry(hs, f"single-stave (median {np.median(c_single):.1f})", "l")
        leg.Draw()
        cnv.cd(2)
        ROOT.gPad.SetTicks(1, 1)
        hal = H1("h_chi2_after_lin", "cross-stave after the fit vs single-stave (scaled);#chi^{2}/N_{dof};Tracks", 60, 0, 30)
        hsl = H1("h_chi2_single_lin", "", 60, 0, 30)
        for v in c_after:
            hal.Fill(v)
        for v in c_single:
            if np.isfinite(v):
                hsl.Fill(v)
        if hsl.Integral() > 0:
            hsl.Scale(hal.Integral() / hsl.Integral())
        hal.SetLineColor(ROOT.kBlue)
        hsl.SetLineColor(ROOT.kGray + 2)
        hal.SetLineWidth(2)
        hsl.SetLineWidth(2)
        hal.SetMaximum(1.2 * max(hal.GetMaximum(), hsl.GetMaximum()))
        hal.Draw("hist")
        hsl.Draw("hist same")
        pages.append(cnv)
        legs = [leg]  # the canvases are saved at the end, so their legends must stay alive until then
        for rng, _ in RANGES:
            for ax in ("x", "y"):
                cnv = ROOT.TCanvas(f"cnv_{rng}_{ax}", "", 2500, 1000)
                cnv.Divide(5, 2)
                for det in cfg["detectors"]:
                    cnv.cd(int(det.split("_")[-1]) + 1)
                    ROOT.gPad.SetTicks(1, 1)
                    hb = histos[f"h_d{ax}_{rng}_before_{det}"]
                    ha = histos[f"h_d{ax}_{rng}_after_{det}"]
                    hb.SetLineColor(ROOT.kRed)
                    ha.SetLineColor(ROOT.kBlue)
                    hb.SetLineWidth(2)
                    ha.SetLineWidth(2)
                    hb.SetMaximum(1.15 * max(hb.GetMaximum(), ha.GetMaximum(), 1))
                    hb.Draw("hist")
                    ha.Draw("hist same")
                    leg = ROOT.TLegend(0.60, 0.75, 0.88, 0.88)
                    leg.AddEntry(hb, "before", "l")
                    leg.AddEntry(ha, "after", "l")
                    leg.Draw()
                    legs.append(leg)
                pages.append(cnv)
        pages[0].Print(fpdf + "[")
        for c in pages:
            c.Print(fpdf)
        mrhistos = ChipPagesBefore(self, fpdf).draw(cross)
        pages[0].Print(fpdf + "]")
        fout = ROOT.TFile(str(self.path(".root")), "RECREATE")
        for h in histos.values():
            h.Write()
        for hs in mrhistos.values():
            for h in hs.values():
                h.Write()
        fout.Close()


class ChipPagesBefore:
    """The pages of the chip alignment (its ELI branch: the same histograms, binning, drawing and order) for the
    cross-stave tracks as reconstructed. The differences: the track is the line refitted to the hits in the TnoG frame
    with the reco's weights, taken at each hit's own z; chi2/ndof is the reco's definition of that line; the wide
    cross-track windows are used while the stave offset is still in the residuals (median |dx| > 50 um)."""

    def __init__(self, sa: StaveAlignment, fpdf):
        self.sa, self.cfg, self.fpdf = sa, sa.cfg, fpdf
        self.ncnv = 0

    def state(self, rec, q):
        """The hits after the move q, the line refit, the track at each hit's z, the reco's chi2/ndof of it and the
        leave-one-out residuals."""
        sa, cfg = self.sa, self.cfg
        X = sa.move_hits(rec["H"], rec["mov"], q)
        A, ab = sa.fit_lines(X, rec["Wcls"])
        th2 = sa.TH2 if cfg["fit_chi2_with_theta2"] else 0.  # as the reco stores it
        c2 = lines.chi2_at_planes([ab[0][0], ab[0][1], ab[1][0], ab[1][1]], X[:, 0], X[:, 1], X[:, 2],
                                  rec["Ecls"][:, 0], rec["Ecls"][:, 1], None, theta2=th2, C_geom=rec["C"])
        return X, A @ ab[0], A @ ab[1], ab, c2 / (2 * len(X) - 4), sa.leave_one_out(rec, X, rec["Ecls"])

    def book(self, tag, label, wide):
        cfg = self.cfg
        hs = {}

        def T1(name, title, *b):
            hs[name] = ROOT.TH1D(f"{name}_{tag}", title, *b)

        def T2(name, title, *b):
            hs[name] = ROOT.TH2D(f"{name}_{tag}", title, *b)
        dxcore = 0.5 if wide else absRes * 3
        dxmid = 0.8 if wide else absRes * 5
        dxzoom = 0.8 if wide else 0.25
        lab = "cross-stave tracks, " + label
        T1("hChi2DoF", lab + ";#chi^{2}/N_{DoF};Tracks", 200, 0, 50 * 4)
        T1("hChi2DoF_full", lab + ";#chi^{2}/N_{DoF};Tracks", 200, 0, cfg["cut_chi2dof_max"] * 4)
        T1("hChi2DoF_mid", lab + ";#chi^{2}/N_{DoF};Tracks", 200, 0, 200 * 4)
        T1("hChi2DoF_small", lab + ";#chi^{2}/N_{DoF};Tracks", 100, 0, 20 * 4)
        T1("hChi2DoF_zoom", lab + ";#chi^{2}/N_{DoF};Tracks", 200, 0, 5 * 4)
        T1("hChi2DoF_tiny", lab + ";#chi^{2}/N_{DoF};Tracks", 200, 0, 5)
        T1("h_residual_x_ful_inc", "all chips, " + label + ";#Deltax_{LOO} [mm];Tracks", nResBins * 2, -0.05, +0.05)
        T1("h_residual_y_ful_inc", "all chips, " + label + ";#Deltay_{LOO} [mm];Tracks", nResBins * 2, -0.05, +0.05)
        T1("h_response_x_ful_inc", "all chips, " + label + ";#Deltax_{LOO}/#sigma_{LOO};Tracks", 50, -5, +5)
        T1("h_response_y_ful_inc", "all chips, " + label + ";#Deltay_{LOO}/#sigma_{LOO};Tracks", 50, -5, +5)
        T2("hD_ELI_wall", f"ELI wall plane (z~{zELIwall} mm), {label};x [mm];y [mm];Extrapolated Tracks", 100, -1000, +1000, 100, -1000, +1000)
        for det in cfg["detectors"]:
            dl = f"{det}, {label}"
            cx, cy = cfg["rdetectors"][det][0], cfg["rdetectors"][det][1]
            xlo, xhi, ylo, yhi = cx - cfg["chipY"] / 2., cx + cfg["chipY"] / 2., cy - cfg["chipX"] / 2., cy + cfg["chipX"] / 2.
            T1(f"h_cls_size_{det}", dl + ";N^{pix};Tracks", 6, 0, 6)
            T1(f"h_cls_size_x_{det}", dl + ";N_{x}^{pix};Tracks", 6, 0, 6)
            T1(f"h_cls_size_y_{det}", dl + ";N_{y}^{pix};Tracks", 6, 0, 6)
            T2(f"h_y_vs_x_{det}", dl + ";x_{trk} [mm];y_{trk} [mm];Tracks", 128, xlo, xhi, 128, ylo, yhi)
            T2(f"h_dx_vs_x_{det}", dl + ";x_{trk} [mm];#Deltax_{LOO} [mm];Tracks", 128, xlo, xhi, nResBins * 2, -absRes * 20, +absRes * 20)
            T2(f"h_dx_vs_y_{det}", dl + ";y_{trk} [mm];#Deltax_{LOO} [mm];Tracks", 128, ylo, yhi, nResBins * 2, -absRes * 20, +absRes * 20)
            T2(f"h_dy_vs_x_{det}", dl + ";x_{trk} [mm];#Deltay_{LOO} [mm];Tracks", 128, xlo, xhi, nResBins * 2, -absRes * 20, +absRes * 20)
            T2(f"h_dy_vs_y_{det}", dl + ";y_{trk} [mm];#Deltay_{LOO} [mm];Tracks", 128, ylo, yhi, nResBins * 2, -absRes * 20, +absRes * 20)
            T2(f"h_dx_vs_x_zoom_{det}", dl + ";x_{trk} [mm];#Deltax_{LOO} [mm];Tracks", 500, xlo, xhi, 300, -dxzoom, +dxzoom)
            T2(f"h_dx_vs_y_zoom_{det}", dl + ";y_{trk} [mm];#Deltax_{LOO} [mm];Tracks", 1000, ylo, yhi, 300, -dxzoom, +dxzoom)
            T2(f"h_dy_vs_x_zoom_{det}", dl + ";x_{trk} [mm];#Deltay_{LOO} [mm];Tracks", 500, xlo, xhi, 300, -0.25, +0.25)
            T2(f"h_dy_vs_y_zoom_{det}", dl + ";y_{trk} [mm];#Deltay_{LOO} [mm];Tracks", 1000, ylo, yhi, 300, -0.25, +0.25)
            T2(f"h_residual_zeroshrcls_xy_{det}", dl + ";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks", nResBins, -dxcore, +dxcore, nResBins, -absRes * 3, +absRes * 3)
            T2(f"h_residual_zeroshrcls_xy_mid_{det}", dl + ";#Deltax_{LOO} [mm];#Deltay_{LOO} [mm];Tracks", nResBins, -dxmid, +dxmid, nResBins, -absRes * 5, +absRes * 5)
            T1(f"h_residual_x_ful_{det}", dl + ";#Deltax_{LOO} [mm];Tracks", nResBins * 2, -0.05, +0.05)
            T1(f"h_residual_y_ful_{det}", dl + ";#Deltay_{LOO} [mm];Tracks", nResBins * 2, -0.05, +0.05)
            T1(f"h_response_x_ful_{det}", dl + ";#Deltax_{LOO}/#sigma_{LOO};Tracks", 50, -5, +5)
            T1(f"h_response_y_ful_{det}", dl + ";#Deltay_{LOO}/#sigma_{LOO};Tracks", 50, -5, +5)
        return hs

    def fill(self, hs, rec, st):
        cfg = self.cfg
        X, xt, yt, ab, c2n, loo = st
        for nm in ("hChi2DoF", "hChi2DoF_full", "hChi2DoF_mid", "hChi2DoF_small", "hChi2DoF_zoom", "hChi2DoF_tiny"):
            hs[nm].Fill(c2n)
        t = rec["trk"]
        for k, det in enumerate(rec["dets"]):
            c = t.trkcls[det]
            dx, dy, vx, vy = [v[k] for v in loo]  # track - cluster
            ex, ey = rec["Ecls"][k]  # the hit errors of this page's chi2 and LOO
            sx, sy = math.sqrt(ex ** 2 + vx), math.sqrt(ey ** 2 + vy)
            hs[f"h_cls_size_{det}"].Fill(c.nx + c.ny)
            hs[f"h_cls_size_x_{det}"].Fill(c.ny)  # swapped on purpose
            hs[f"h_cls_size_y_{det}"].Fill(c.nx)
            hs[f"h_y_vs_x_{det}"].Fill(xt[k], yt[k])
            for sfx in ("", "_zoom"):
                hs[f"h_dx_vs_x{sfx}_{det}"].Fill(xt[k], dx)
                hs[f"h_dx_vs_y{sfx}_{det}"].Fill(yt[k], dx)
                hs[f"h_dy_vs_x{sfx}_{det}"].Fill(xt[k], dy)
                hs[f"h_dy_vs_y{sfx}_{det}"].Fill(yt[k], dy)
            hs[f"h_residual_zeroshrcls_xy_{det}"].Fill(dx, dy)
            hs[f"h_residual_zeroshrcls_xy_mid_{det}"].Fill(dx, dy)
            hs[f"h_residual_x_ful_{det}"].Fill(dx)
            hs[f"h_residual_y_ful_{det}"].Fill(dy)
            hs[f"h_response_x_ful_{det}"].Fill(dx / sx)
            hs[f"h_response_y_ful_{det}"].Fill(dy / sy)
            hs["h_residual_x_ful_inc"].Fill(dx)
            hs["h_residual_y_ful_inc"].Fill(dy)
            hs["h_response_x_ful_inc"].Fill(dx / sx)
            hs["h_response_y_ful_inc"].Fill(dy / sy)
        # the wall, in the lab frame of the current config (TnoG line + global offsets, then the global alignment)
        zw = zELIwall - cfg["zGlobalOffset"]
        rW = self.sa.geo.global_alignment_to_point([ab[0][0] + ab[0][1] * zw + cfg["xGlobalOffset"], ab[1][0] + ab[1][1] * zw + cfg["yGlobalOffset"], zELIwall])
        hs["hD_ELI_wall"].Fill(rW[0], rW[1])

    # every canvas gets its own name: a new TCanvas with an existing name makes ROOT delete the old one
    def canvas(self, w, h):
        self.ncnv += 1
        return ROOT.TCanvas(f"cnv_mr{self.ncnv}", "", w, h)

    def det_canvas(self):
        cnv = self.canvas(2500, 1000)
        cnv.Divide(5, 2)
        for ichip in range(10):
            if f"ALPIDE_{ichip}" in self.cfg["detectors"]:
                continue
            cnv.cd(ichip + 1)
            tx = ROOT.TLatex()
            tx.SetNDC()
            tx.SetTextAlign(22)
            tx.SetTextSize(0.07)
            tx.SetTextColor(ROOT.kGray + 1)
            tx.DrawLatex(0.5, 0.5, f"ALPIDE_{ichip} not in config")
        return cnv

    @staticmethod
    def profile(h):
        pr = h.ProfileX(f"pr_{h.GetName()}")
        nrb = max(1, pr.GetNbinsX() // 100)
        if nrb > 1 and pr.GetNbinsX() % nrb == 0:
            pr.Rebin(nrb)
        pr.SetLineColor(ROOT.kRed)
        pr.SetMarkerColor(ROOT.kRed)
        pr.SetMarkerStyle(20)
        pr.SetMarkerSize(0.5)
        pr.Draw("same")
        ROOT.SetOwnership(pr, False)

    def detpage(self, hs, name, opt, profile=False):
        cnv = self.det_canvas()
        for det in self.cfg["detectors"]:
            cnv.cd(int(det.split("_")[-1]) + 1)
            ROOT.gPad.SetTicks(1, 1)
            hs[f"{name}_{det}"].Draw(opt)
            if profile:
                self.profile(hs[f"{name}_{det}"])
            ROOT.gPad.RedrawAxis()
        cnv.Update()
        cnv.Print(self.fpdf)

    def chi2page(self, h, logy):
        cnv = self.canvas(500, 500)
        cnv.SetTicks(1, 1)
        h.Draw("hist")
        if logy:
            cnv.SetLogy()
        cnv.RedrawAxis()
        cnv.Update()
        cnv.Print(self.fpdf)

    def incpage(self, h, unit):
        """An inclusive residual / pull with a Gaussian fit, mu and sigma printed (in um for the residuals)."""
        cnv = self.canvas(500, 500)
        cnv.SetTicks(1, 1)
        h.SetMinimum(0)
        h.SetMarkerSize(0.8)
        h.SetMarkerStyle(20)
        h.SetMarkerColor(ROOT.kBlack)
        h.SetLineColor(ROOT.kBlack)
        h.Draw("e1p")
        if h.Integral() > 0:
            g1 = ROOT.TF1(f"g1_{h.GetName()}", "gaus", h.GetXaxis().GetXmin(), h.GetXaxis().GetXmax())
            g1.SetLineColor(ROOT.kBlue)
            h.Fit(g1, "EMRSQ")
            f = 1e3 if unit == "um" else 1.
            u = " #mum" if unit == "um" else ""
            s = ROOT.TLatex()
            s.SetNDC(1)
            s.SetTextAlign(13)
            s.SetTextColor(ROOT.kBlack)
            s.SetTextFont(22)
            s.SetTextSize(0.06)
            s.DrawLatex(0.2, 0.85, "#mu = %.2f#pm%.2f%s" % (f * g1.GetParameter(1), f * g1.GetParError(1), u))
            s.DrawLatex(0.2, 0.78, "#sigma = %.2f#pm%.2f%s" % (f * g1.GetParameter(2), f * g1.GetParError(2), u))
        cnv.RedrawAxis()
        cnv.Update()
        cnv.Print(self.fpdf)

    def draw(self, cross):
        mrhistos = {}
        for tag, label, q in (("before", "before the stave fit", np.zeros(6)),):
            states = [self.state(r, q) for r in cross]
            meddx = float(np.nanmedian(np.abs(np.concatenate([st[5][0] for st in states]))))
            wide = meddx > absRes
            self.sa.log(f"chip-alignment pages, {label}: median |dx| = {meddx * 1e3:.1f} um -> {'wide (cross-track)' if wide else 'normal'} windows")
            hs = self.book(tag, label, wide)
            for r, st in zip(cross, states):
                self.fill(hs, r, st)
            mrhistos[tag] = hs
            self.detpage(hs, "h_y_vs_x", "col")
            cnv = self.canvas(500, 500)
            ROOT.gPad.SetTicks(1, 1)
            ROOT.gPad.SetGridx()
            ROOT.gPad.SetGridy()
            hs["hD_ELI_wall"].Draw("colz")
            ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.Print(self.fpdf)
            del cnv
            self.detpage(hs, "h_residual_zeroshrcls_xy", "colz")
            self.detpage(hs, "h_residual_zeroshrcls_xy_mid", "colz")
            cnv = self.det_canvas()
            for det in self.cfg["detectors"]:
                cnv.cd(int(det.split("_")[-1]) + 1)
                ROOT.gPad.SetTicks(1, 1)
                ROOT.gPad.SetLogy()
                h0, hx, hy = hs[f"h_cls_size_{det}"], hs[f"h_cls_size_x_{det}"], hs[f"h_cls_size_y_{det}"]
                hmax = 5 * max(h0.GetMaximum(), hx.GetMaximum(), hy.GetMaximum())
                for h, col in ((h0, ROOT.kBlack), (hx, ROOT.kRed), (hy, ROOT.kBlue)):
                    h.SetMaximum(hmax)
                    h.SetLineColor(col)
                h0.Draw("hist")
                hx.Draw("hist same")
                hy.Draw("hist same")
                ROOT.gPad.RedrawAxis()
            cnv.Update()
            cnv.Print(self.fpdf)
            del cnv
            for name in ("h_dx_vs_x", "h_dx_vs_x_zoom", "h_dx_vs_y", "h_dx_vs_y_zoom", "h_dy_vs_x", "h_dy_vs_x_zoom", "h_dy_vs_y", "h_dy_vs_y_zoom"):
                self.detpage(hs, name, "col", profile=True)
            for name, logy in (("hChi2DoF", True), ("hChi2DoF_full", True), ("hChi2DoF_mid", True), ("hChi2DoF_small", False),
                               ("hChi2DoF_zoom", False), ("hChi2DoF_tiny", False)):
                self.chi2page(hs[name], logy)
            for name in ("h_residual_x_ful", "h_residual_y_ful", "h_response_x_ful", "h_response_y_ful"):
                self.detpage(hs, name, "col")
            self.incpage(hs["h_residual_x_ful_inc"], "um")
            self.incpage(hs["h_residual_y_ful_inc"], "um")
            self.incpage(hs["h_response_x_ful_inc"], "")
            self.incpage(hs["h_response_y_ful_inc"], "")
        return mrhistos


def align_staves(cfgs, output_root, name, moving_stave=1, sigma=-1., trim=0.9, log=print) -> StaveAlignmentResult:
    return StaveAlignment(cfgs, output_root, name, moving_stave, sigma, trim, log).run()
