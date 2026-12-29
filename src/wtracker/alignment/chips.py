# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The chip-by-chip alignment fit, ``wtracker align chips`` (port of scripts/alignment_fitter_multirun.py).

Reads the selected tracks of the analysis step (<run folder>/<stem>_alltrks.pkl) of one or more runs, keeps those
that pass the alignment selections, refits them with the alignment constants as free parameters and writes the
result as a NEW alignment layer, into <output_root>/<job>/alignment/[iter<N>/]<name>[_ref...]/ (iter<N> for a job
at alignment iteration N >= 1, see io/paths.py):
    <stem>.root / .pdf          the pages of `wtracker combine` for the tracks that go in (before the fit)
    <stem>_tracks.pkl           those tracks ({"run", "itrk", "track"} records)
    <stem>_summary.json         the cuts and the counts
    <stem>_alignment.toml       the composed constants: the job's alignment layer with the new misalignment
    <stem>_result.json          the fitted increments, their errors, the cost before and after, the weak modes
The pickles carry the alignment of the job, so what is fitted is the leftover on top of it; after pointing a job at the
new layer, `wtracker reco` and `wtracker analyze` must be re-run before the next iteration.

The tracks are those of `wtracker combine` with the same cuts (CUTS, applied again; analysis/combine.py), and the .root/.pdf
are its pages; `wtracker combine` on the reco of the new alignment re-draws them after the fit.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import geometry as G
from ..analysis.combine import Combination, stave_suffix
from ..config.legacy import _docs, _subtables, tables_of
from ..config import toml_io
from ..config.schema import SCHEMA
from ..errors import WTrackerError
from ..fitting.track_fit import TrackFitter
from ..geometry import Geometry
from ..io.paths import iter_dir
from .history import fit_record
from .chips_fit import ChipFit, axes_blocks, init_params
from .fitlog import POINTER, FitLog, comment_block


# ------------------------------------------------------------------------------------------------ the step
@dataclass
class ChipAlignmentResult:
    outdir: Path
    n_tracks: int
    n_selected: int
    fitted: bool = False
    layer: Path | None = None
    increments: dict = field(default_factory=dict)
    totals: dict = field(default_factory=dict)
    seconds: float = 0.


class ChipAlignment:
    """cfgs: {run: Config} of the runs whose tracks go in (the first one's configuration drives the fit).
    refdet: the reference chips (not fitted)."""

    def __init__(self, cfgs, output_root, name, refdet=(), tracks_per_run=-1, log=print):
        if not cfgs:
            raise WTrackerError("align chips needs at least one run")
        log = self.fitlog = FitLog(log)    # everything printed from here on also goes into the layer (write_layer)
        self.cfgs = cfgs
        self.cfg = cfg = next(iter(cfgs.values()))
        self.output_root = Path(output_root)
        self.name = name
        self.tracks_per_run = tracks_per_run
        self.log = log
        self.beam_line = cfg["beam_line"]
        if 0 < tracks_per_run < 10:
            raise WTrackerError("--tracks-per-run must be at least 10 for the fit to make sense")
        for det in refdet:
            if det not in cfg["detectors"]:
                raise WTrackerError(f"unknown reference detector {det} (detectors: {', '.join(cfg['detectors'])})")
        refdet, fixdet = list(refdet), []
        # alignment_stave = 0/1: only that stave's tracks are used, so the other stave's chips have no data. They are
        # held fixed (not fitted, constants unchanged) and kept out of the weak-mode prior
        if cfg["alignment_stave"] != -1:
            stave = cfg["alignment_stave"]
            fixdet = [d for d in cfg["detectors"] if cfg["det2stvchp"][d][0] != stave]
            dropped = [d for d in refdet if d in fixdet]
            refdet = [d for d in refdet if d not in fixdet]
            if dropped:
                log(f"alignment_stave={stave}: {dropped} are on the other stave, which is held fixed anyway - not used as references")
            if not refdet:
                raise WTrackerError(f"alignment_stave={stave} needs at least one reference chip on stave {stave} (--ref), "
                                    "otherwise the stave position is not defined")
            log(f"alignment_stave={stave}: references {refdet}, held fixed (other stave, no tracks) {fixdet}")
        self.realref = refdet
        self.fixdet = fixdet
        self.refdet = refdet + fixdet  # from here on: "not fitted"
        self.axes = cfg["axes2align"]
        blocks = axes_blocks(self.axes)
        if ("tiltx" in blocks or "tilty" in blocks) and not self.realref:
            raise WTrackerError("tiltx/tilty in axes2align need a reference chip (--ref), whose tilts stay fixed")
        self.geo = Geometry(cfg)
        self.fitter = TrackFitter(cfg, self.geo)
        self.chipfit = ChipFit(cfg, self.geo, self.fitter, self.refdet, self.fixdet, log)
        self._names()
        self.combination = Combination(cfgs, output_root, name, tracks_per_run, outdir=self.outdir, stem=self.stem,
                                       geo=self.geo, fitter=self.fitter, chipfit=self.chipfit, log=log, strict=True)

    # -------------------------------------------------------------------------------- names
    def _names(self):
        cfg = self.cfg
        job = cfg.job.name if cfg.job else "nojob"
        ref = "ref" + "-".join(self.realref) if self.realref else "refnone"  # fits with other references do not overwrite each other
        sample = f"{self.tracks_per_run}rndtrksprun" if self.tracks_per_run > 0 else "alltrks"
        self.outdir = iter_dir(self.output_root / job / "alignment", cfg.job) / f"{self.name}_{ref}"
        self.stem = f"{self.name}{stave_suffix(cfg)}_{ref}_{sample}"
        self.root_path = self.outdir / f"{self.stem}.root"
        self.pdf_path = self.outdir / f"{self.stem}.pdf"
        self.tracks_path = self.outdir / f"{self.stem}_tracks.pkl"
        self.layer_path = self.outdir / f"{self.stem}_alignment.toml"
        self.result_path = self.outdir / f"{self.stem}_result.json"

    # -------------------------------------------------------------------------------- run
    def run(self) -> ChipAlignmentResult:
        t0 = time.time()
        cfg, log = self.cfg, self.log
        comb = self.combination.run()  # the tracks that go in, and their pages
        goodtracks, chisqtot0, nll0, ngood = comb.goodtracks, comb.chisqtot0, comb.nll0, comb.n_selected
        result = ChipAlignmentResult(self.outdir, comb.n_tracks, ngood)
        ndet2align = len(self.chipfit.aligned)
        blocks = axes_blocks(self.axes)
        if "z" in blocks:  # dz shows only through the spread of the track slopes (dx = -m_x*dz)
            smx, smy = np.std([t.params[1] for t in goodtracks]), np.std([t.params[3] for t in goodtracks])
            log(f"dz is fitted: the spread of the track slopes is {smx:.4f} (x) and {smy:.4f} (y)")
            if max(smx, smy) < 0.01:
                log("WARNING: the slopes hardly vary, so dz is almost degenerate with dx/dy here. drop z from axes2align for these tracks")
        if ngood < cfg["alignmentmintrks"]:
            raise WTrackerError(f'too few tracks ({ngood} < ALIGNMENT.alignmentmintrks={cfg["alignmentmintrks"]}) for the '
                                f'chi2/dof window cut_chi2dof={cfg["cut_chi2dof"]}')
        params, parerr, parcov, metric, success = self.chipfit.fit(goodtracks, self.axes)
        dxF, dyF, thF, dzF, txF, tyF, _ = init_params(self.axes, ndet2align, params)
        chisqtot1, nll1, n1 = 0., 0., 0
        for chisq, ndof, nll, ok in self.chipfit.refit_tracks([self.chipfit.fit_data(t) for t in goodtracks], dxF, dyF, thF, dzF, txF, tyF):
            if not ok:
                continue
            nll1 += nll if (nll is not None and cfg["fit_method"] == "MLE") else 0
            chisqtot1 += chisq
            n1 += 1
        nll1 /= max(n1, 1)
        inc, tot, lines = self.compose(dxF, dyF, thF, dzF, txF, tyF)
        weak = self.weak_modes(dxF, dyF, thF, dzF)
        self.summary(n1, success, nll0, nll1, chisqtot0, chisqtot1, thF, dzF, txF, tyF, params, parerr, weak, lines)
        self.write_layer(tot, self.chip_table(parerr, inc, tot))
        with open(self.result_path, "w") as f:
            json.dump({"job": cfg.job.name if cfg.job else None, "runs": list(self.cfgs), "axes": self.axes,
                       "references": self.realref, "held_fixed": self.fixdet, "tracks": n1, "success": bool(success),
                       "nll_per_track": [nll0, nll1], "chi2": [chisqtot0, chisqtot1],
                       "params": [float(p) for p in params], "errors": [float(e) for e in parerr],
                       "increments": inc, "constants": tot, "weak_modes": weak, "layer": str(self.layer_path)}, f, indent=1)
        result.fitted, result.layer, result.increments, result.totals = True, self.layer_path, inc, tot
        result.seconds = time.time() - t0
        return result

    # -------------------------------------------------------------------------------- the constants
    def compose(self, dxF, dyF, thF, dzF, txF, tyF):
        """The fitted leftover composed with the job's constants. Applying (dx0, dy0, th0) and then (dxf, dyf, thf)
        is the same as applying once theta = th0 + thf and d = R(thf) d0 + df; dz and the tilts just add."""
        cfg = self.cfg
        mis = cfg["misalignment"]
        blocks = axes_blocks(self.axes)
        tilts = ("tiltx" in blocks or "tilty" in blocks or
                 any(mis[d].get(t, 0.) != 0 for d in cfg["detectors"] for t in ("tiltx", "tilty")))
        inc, tot = {}, {}
        salignment, sincrement = "misalignment = ", "this iteration only: "
        k = 0
        for det in cfg["detectors"]:
            m = mis[det]
            tx0, ty0 = m.get("tiltx", 0.), m.get("tilty", 0.)
            if det in self.refdet:
                t = {"dx": m["dx"], "dy": m["dy"], "dz": m.get("dz", 0.), "theta": m["theta"]}
                i = {"dx": 0., "dy": 0., "dz": 0., "theta": 0.}
                if tilts:
                    t.update(tiltx=tx0, tilty=ty0)
                    i.update(tiltx=0., tilty=0.)
            else:
                dx0r, dy0r = G.rotate(thF[k], m["dx"], m["dy"])
                t = {"dx": dxF[k] + dx0r, "dy": dyF[k] + dy0r, "dz": dzF[k] + m.get("dz", 0.), "theta": thF[k] + m["theta"]}
                i = {"dx": dxF[k], "dy": dyF[k], "dz": dzF[k], "theta": thF[k]}
                if tilts:
                    t.update(tiltx=txF[k] + tx0, tilty=tyF[k] + ty0)
                    i.update(tiltx=txF[k], tilty=tyF[k])
                k += 1
            t = {a: float(v) for a, v in t.items()}
            i = {a: float(v) for a, v in i.items()}
            tot[det], inc[det] = t, i
            salignment += f"{det}:" + ",".join(f"{a}={v:.2E}" for a, v in t.items()) + " "
            sincrement += f"{det}:" + ",".join(f"{a}={v:.2E}" for a, v in i.items()) + " "
        return inc, tot, (sincrement, salignment)

    def weak_modes(self, dxF, dyF, thF, dzF):
        z = self.chipfit.zrel()
        zz = float((z * z).sum())
        w = {"shear_x": float((z * np.asarray(dxF)).sum()) / zz, "shear_y": float((z * np.asarray(dyF)).sum()) / zz,
             "torsion": float((z * np.asarray(thF)).sum()) / zz}
        if "z" in axes_blocks(self.axes):
            w["zscale"] = float((z * np.asarray(dzF)).sum()) / zz
        return w

    def summary(self, n1, success, nll0, nll1, chisqtot0, chisqtot1, thF, dzF, txF, tyF, params, parerr, weak, lines):
        cfg, log = self.cfg, self.log
        blocks = axes_blocks(self.axes)
        log("\n----------------------------------------")
        log(f"Alignment axes: {self.axes}")
        log(f"Reference detectors: {self.realref}" if self.refdet else "No reference detector")
        if self.fixdet:
            log(f"Held fixed (alignment_stave={cfg['alignment_stave']}, other stave): {self.fixdet}")
        log(f"Tracks used: {n1}")
        log(f"Success?     {success}")
        if cfg["fit_method"] == "MLE":
            log(f"nll:     {nll1:3f} (original: {nll0:3f})")
        log(f"chi2:        {chisqtot1:3f} (original: {chisqtot0:3f})")
        log(f"theta final: {thF}")
        if "z" in blocks:
            log(f"dz final:    {dzF}")
        if "tiltx" in blocks:
            log(f"tiltx final: {txF}")
        if "tilty" in blocks:
            log(f"tilty final: {tyF}")
        log(f"weak modes of this answer:  shear x = {weak['shear_x']:.3e} mm/mm   shear y = {weak['shear_y']:.3e} mm/mm   "
            f"torsion = {weak['torsion']:.3e} rad/mm   (priors: shear {cfg['alignment_shear_prior']}, torsion {cfg['alignment_torsion_prior']})")
        if "zscale" in weak:
            log(f"weak mode of dz:  z-scale = {weak['zscale']:.3e} mm/mm   (prior {cfg['alignment_zscale_prior']})")
        # a shear is a rigid tilt of the whole tracker about the reference plane, so the global correction can carry it:
        # x -> x + z*ty (rotation about y), y -> y - z*tx (about x). A single stave's shear is not.
        if not self.fixdet:
            log(f"the shear of this step as a global rotation:  global_corr_thetay += {weak['shear_x'] * 180 / np.pi:+.4e} deg   "
                f"global_corr_thetax += {-weak['shear_y'] * 180 / np.pi:+.4e} deg   (the config takes degrees)")
        else:
            log(f"the shear of this step belongs to stave {cfg['alignment_stave']} only, so it stays in the per-chip constants (no global rotation)")
        log(f"Parameters:  {params}")
        log(f"Errors:      {parerr}")
        log("----------------------------------------\n")
        log(lines[0])
        log(lines[1])

    def chip_table(self, parerr, inc, tot) -> list[str]:
        """Per chip and constant: this fit's increment +- its Hesse error, and the new constant (the order of the
        parameters is that of compose: the fitted chips in the order of the detectors, block by block)."""
        fitted = {"x": "dx", "y": "dy", "theta": "theta", "z": "dz", "tiltx": "tiltx", "tilty": "tilty"}
        blocks = [fitted[b] for b in axes_blocks(self.axes)]
        err = dict(zip(("dx", "dy", "theta", "dz", "tiltx", "tilty"), init_params(self.axes, len(self.chipfit.aligned), parerr)[:6]))
        out = ["per chip: this fit's increment +- its Hesse error  ->  the new constant   (dx, dy, dz in mm; theta, tilts in rad)"]
        k = 0
        for det in self.cfg["detectors"]:
            if det in self.refdet:
                why = "reference" if det in self.realref else "held fixed (other stave)"
                out.append(f"  {det:10s} {why}, not fitted: " + ", ".join(f"{a} = {v:.6g}" for a, v in tot[det].items()))
                continue
            for a, v in inc[det].items():
                if a in blocks:
                    out.append(f"  {det:10s} {a:6s} {v:+.4e} +- {float(err[a][k]):.4e}  ->  {tot[det][a]:+.6e}")
                else:
                    out.append(f"  {det:10s} {a:6s} not fitted                  ->  {tot[det][a]:+.6e}")
            k += 1
        return out

    def write_layer(self, tot, table=()):
        """The job's alignment layer (the alignment keys as resolved for the first run) with the new misalignment,
        and at its end, as comments, everything the fit printed and the per-chip table (fitlog.py)."""
        cfg = self.cfg
        values = {(k.section, k.name): cfg.values[k.name] for k in SCHEMA
                  if k.layer == "alignment" and cfg.values.get(k.name) is not None}
        values[("ALIGNMENT", "misalignment")] = tot
        tables = tables_of(values)
        src = ", ".join(str(Path(p).name) for p in (cfg.job.layers if cfg.job else []))
        header = (f"alignment {self.stem}\nwritten by `wtracker align chips` on {time.strftime('%Y-%m-%d %H:%M')} from job "
                  f"{cfg.job.name if cfg.job else '?'} (layers: {src}), runs {', '.join(str(r) for r in self.cfgs)}\n"
                  f"axes2align = {self.axes}, references: {', '.join(self.realref) or 'none'}\n"
                  + fit_record(cfg, "chips", self.cfgs, axes=self.axes, ref=list(self.realref)) + "\n"
                  "layer: alignment  (keys documented in docs/configuration.md)\n" + POINTER)
        self.outdir.mkdir(parents=True, exist_ok=True)
        report = comment_block("the fit: what `wtracker align chips` printed", self.fitlog.lines + [""] + list(table),
                               self.output_root)
        self.layer_path.write_text(toml_io.dumps(tables, docs=_docs(tables), header=header, subtable_keys=_subtables(tables))
                                   + report)
        self.log(f"new alignment layer: {self.layer_path}")


def align_chips(cfgs, output_root, name, refdet=(), tracks_per_run=-1, log=print) -> ChipAlignmentResult:
    return ChipAlignment(cfgs, output_root, name, refdet, tracks_per_run, log).run()
