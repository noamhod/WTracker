# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Testing and validating a trained BDT: the tables of studies/darkcurrent/bdt_final.py.

test      the DATA: AUCs; at every working point the tracks kept of every data sample (w.r.t. its base tracks and per
          good trigger) after the BDT alone, then chi2/dof < chi2dof_after, then the butterfly; the training samples
          out-of-fold; and the MC-free figure of merit (signal per trigger at fixed rates of the first test sample).
validate  the MC: the signal efficiency (core particles, w.r.t. the base selection and overall), the broad
          population, the MC background rates, the closure data / (MC signal + MC background), AUCs, and data vs MC
          of every input and of the score.
"""
from __future__ import annotations

import json
import pickle

import numpy as np

from ..errors import WTrackerError
from .model import FoldedBDT
from .spec import Spec
from .train import core_keys, features

STAGES = ("BDT", "+chi2", "+bfly")


def auc(s_sig, s_bkg) -> float:
    """The area under the ROC curve (signal scores low, background high)."""
    from sklearn.metrics import roc_auc_score
    s_sig, s_bkg = np.asarray(s_sig), np.asarray(s_bkg)
    if len(s_sig) == 0 or len(s_bkg) == 0:
        return float("nan")
    return float(roc_auc_score(np.r_[np.zeros(len(s_sig)), np.ones(len(s_bkg))], np.r_[s_sig, s_bkg]))


class Evaluation:
    """The spec, its model, the features and the scores (as `wtracker bdt train` left them)."""

    def __init__(self, spec: Spec, output_root, log=print):
        self.spec, self.log = spec, log
        out = spec.outdir(output_root)
        self.model = FoldedBDT.load(spec.model_path(output_root))
        p = out / "scores.pkl"
        if not p.exists():
            raise WTrackerError(f"no {p}: run `wtracker bdt train {spec.name}` first")
        with open(p, "rb") as f:
            self.scores = pickle.load(f)
        self.data = features(spec, output_root, log=log)
        missing = [lab for lab in self.data if lab not in self.scores]
        for lab in missing:   # a sample added to the spec after the training
            d = self.data[lab]
            self.scores[lab] = self.model.score(d.inputs(self.model.inputs), d.trigger)
        self.cuts = {e: self.model.threshold(e) for e in spec.working_points}
        self.c2 = spec.chi2dof_after
        self.outdir = out

    def views(self, roles):
        """(label, mask, good triggers, out-of-fold?) of every sample of these roles and of its views."""
        out = []
        for s in self.spec.of_role(*roles):
            d = self.data[s.label]
            oof = s.role in ("signal", "background")
            out.append((s.label, np.ones(len(d.trigger), bool), d.ngood, oof, s.label))
            for v, runs in s.views.items():
                out.append((v, np.isin(d.run, runs), d.ngood_of(runs), oof, s.label))
        return out

    def stage_mask(self, label, cut, stage):
        d, s = self.data[label], self.scores[label]
        m = s <= cut
        if stage != "BDT":
            m &= d.col("chi2dof") < self.c2
        if stage == "+bfly":
            m &= d.butterfly
        return m

    # -------------------------------------------------------------------------------------------- test
    def test(self) -> dict:
        sp = self.spec
        sig = sp.of_role("signal")[0].label
        bkg = [s.label for s in sp.of_role("background")]
        tests = [s.label for s in sp.of_role("test")]
        res = {"auc": {}, "wp": {}, "fom": {}}
        sb = np.concatenate([self.scores[b] for b in bkg])
        res["auc"][f"{sig} vs {'+'.join(bkg)} (out-of-fold)"] = auc(self.scores[sig], sb)
        for t in tests:
            res["auc"][f"{sig} vs {t}"] = auc(self.scores[sig], self.scores[t])
        for e, c in self.cuts.items():
            rows = {}
            for lab, mask, ng, oof, src in self.views(("signal", "background", "test")):
                rows[lab + (" (OOF)" if oof else "")] = {
                    st: _kept(self.stage_mask(src, c, st)[mask], ng) for st in STAGES}
            res["wp"][f"{e:g}"] = {"threshold": c, "rows": rows}
        if tests:
            t = tests[0]
            dt, st = self.data[t], self.scores[t]
            ds, ss = self.data[sig], self.scores[sig]
            s0 = np.sort(st[dt.col("chi2dof") < self.c2])
            for rt in sp.fom_rates:
                n = int(round(rt * dt.ngood))
                if n < 1 or n > len(s0):
                    continue
                cut = s0[n - 1]
                res["fom"][f"{rt:g}"] = {"test_tracks": n, "cut": float(cut),
                                         "signal_per_trigger": float(((ss <= cut) & (ds.col("chi2dof") < self.c2)).sum() / ds.ngood)}
        return res

    # -------------------------------------------------------------------------------------------- validate
    def validate(self) -> dict:
        sp = self.spec
        mcs = sp.of_role("mc_signal")
        if not mcs:
            raise WTrackerError(f"the spec {sp.name} has no mc_signal sample: nothing to validate against")
        M = self.data[mcs[0].label]
        sm = self.scores[M.label]
        truth, keys = core_keys(M, sp.mc_core_population)
        btruth = {(int(r), int(t), int(p)) for r, t, p, q in M.particles if q >= 0 and q != sp.mc_core_population}
        bkeys = [(int(r), int(t), int(p)) if (q >= 0 and q != sp.mc_core_population) else None
                 for r, t, p, q in zip(M.run, M.trigger, M.match_pid, M.match_pop)]

        def eff(mask, keys_, truth_):
            found = {k for k, x in zip(keys_, mask) if x and k is not None}
            return len(found) / len(truth_) if truth_ else float("nan")
        one = np.ones(len(sm), bool)
        base_core, base_broad = eff(one, keys, truth), eff(one, bkeys, btruth)
        core = np.array([k is not None for k in keys])
        res = {"baseline": {"core_overall": base_core, "broad_overall": base_broad, "ncore_truth": len(truth),
                            "nbroad_truth": len(btruth)}, "auc": {}, "wp": {}, "closure": {}, "compare": {}}
        for s in sp.of_role("mc_background") + sp.of_role("test"):
            res["auc"][f"MC core ({M.label}) vs {s.label}"] = auc(sm[core], self.scores[s.label])
        for e, c in self.cuts.items():
            st = {}
            for stage in STAGES:
                m = self.stage_mask(M.label, c, stage)
                r = {"core_wrt_baseline": eff(m, keys, truth) / base_core,
                     "core_overall": eff(m, keys, truth),
                     "broad_wrt_baseline": eff(m, bkeys, btruth) / base_broad if base_broad > 0 else float("nan")}
                for s in sp.of_role("mc_background"):
                    r[s.label] = _kept(self.stage_mask(s.label, c, stage), self.data[s.label].ngood)
                st[stage] = r
            res["wp"][f"{e:g}"] = {"threshold": c, "stages": st}
            if sp.closure:
                dlab, mlabs = sp.closure["data"], sp.closure["mc"]
                res["closure"][f"{e:g}"] = {
                    stage: _ratio(self.stage_mask(dlab, c, stage).sum() / self.data[dlab].ngood,
                                  sum(self.stage_mask(x, c, stage).sum() / self.data[x].ngood for x in mlabs))
                    for stage in STAGES}
        # data vs MC: the signal against the MC core tracks, each background against each MC background
        pairs = [(sp.of_role("signal")[0].label, M.label, core)]
        for b in sp.of_role("background") + sp.of_role("test"):
            for mb in sp.of_role("mc_background"):
                pairs.append((b.label, mb.label, None))
        from scipy.stats import ks_2samp
        for dl, ml, mmask in pairs:
            d, m = self.data[dl], self.data[ml]
            mm = np.ones(len(m.trigger), bool) if mmask is None else mmask
            rows = {}
            for name in list(sp.inputs) + ["chi2dof", "score"]:
                x = self.scores[dl] if name == "score" else d.col(name)
                y = self.scores[ml][mm] if name == "score" else m.col(name)[mm]
                if len(x) == 0 or len(y) == 0:
                    continue
                rows[name] = {"median_data": float(np.median(x)), "median_mc": float(np.median(y)),
                              "ks": float(ks_2samp(x, y).statistic)}
            res["compare"][f"{dl} vs {ml}{' core' if mmask is not None else ''}"] = rows
        return res

    # -------------------------------------------------------------------------------------------- text
    def write(self, what: str, res: dict) -> str:
        txt = (format_test if what == "test" else format_validate)(self, res)
        (self.outdir / f"{what}.txt").write_text(txt)
        (self.outdir / f"{what}.json").write_text(json.dumps(res, indent=1, default=float))
        return txt


def _kept(mask, ngood):
    n = int(mask.sum())
    return {"n": n, "per_trigger": n / ngood if ngood else float("nan"), "of_base": n / len(mask) if len(mask) else float("nan")}


def _ratio(a, b):
    return a / b if b > 0 else float("nan")


def format_test(ev: Evaluation, res: dict) -> str:
    sp = ev.spec
    L = [f"BDT {sp.name}: test on the data (base selection; {sp.nfold} folds by trigger; training samples out-of-fold)",
         f"working points: the BDT cut alone keeping a fraction of {ev.model.meta['pool']}", ""]
    for k, v in res["auc"].items():
        L.append(f"AUC {k}: {v:.3f}")
    L.append("")
    L.append(f"tracks kept: % of the sample's base tracks and per good trigger, after the BDT, then chi2/dof < {ev.c2:g}, "
             "then the butterfly")
    for e, w in res["wp"].items():
        L.append(f"WP {100 * float(e):g}%  (score <= {w['threshold']:.5f})")
        L.append(f"   {'':<26}" + "".join(f"{st:>22}" for st in STAGES))
        for lab, r in w["rows"].items():
            L.append(f"   {lab:<26}" + "".join(f"{100 * r[st]['of_base']:9.2f}% {r[st]['per_trigger']:9.4f}/trg"
                                               for st in STAGES))
        L.append("")
    if res["fom"]:
        t = sp.of_role("test")[0].label
        sig = sp.of_role("signal")[0].label
        L.append(f"without MC: {sig} tracks per trigger at a fixed rate of {t} (both with chi2/dof < {ev.c2:g})")
        for rt, f in res["fom"].items():
            L.append(f"   {t} {float(rt):.3f}/trg ({f['test_tracks']} tracks, score <= {f['cut']:.5f}): "
                     f"{sig} {f['signal_per_trigger']:.3f}/trg")
    return "\n".join(L) + "\n"


def format_validate(ev: Evaluation, res: dict) -> str:
    sp = ev.spec
    b = res["baseline"]
    L = [f"BDT {sp.name}: validation with the MC",
         f"baseline: {100 * b['core_overall']:.1f}% of the {b['ncore_truth']} core particles crossing all planes are "
         f"found by the base selection (broad: {100 * b['broad_overall']:.1f}% of {b['nbroad_truth']})", ""]
    for k, v in res["auc"].items():
        L.append(f"AUC {k}: {v:.3f}")
    L.append("")
    mcb = [s.label for s in sp.of_role("mc_background")]
    for e, w in res["wp"].items():
        L.append(f"WP {100 * float(e):g}%  (score <= {w['threshold']:.5f})   stages: " + ", ".join(STAGES))
        st = w["stages"]
        L.append("   core efficiency w.r.t. the baseline [%] " + " ".join(f"{100 * st[x]['core_wrt_baseline']:8.2f}" for x in STAGES))
        L.append("   core efficiency overall [%]             " + " ".join(f"{100 * st[x]['core_overall']:8.2f}" for x in STAGES))
        L.append("   broad efficiency w.r.t. the baseline [%]" + " ".join(f"{100 * st[x]['broad_wrt_baseline']:8.2f}" for x in STAGES))
        for m in mcb:
            L.append(f"   {m + ' /trg':<40}" + " ".join(f"{st[x][m]['per_trigger']:8.4f}" for x in STAGES))
        if e in res["closure"]:
            c = res["closure"][e]
            L.append(f"   closure {sp.closure['data']}/({'+'.join(sp.closure['mc'])})".ljust(43) +
                     " ".join(f"{c[x]:8.3f}" for x in STAGES))
        L.append("")
    L.append("data vs MC: medians and the Kolmogorov-Smirnov distance")
    for k, rows in res["compare"].items():
        L.append(f"   {k}")
        for name, r in rows.items():
            L.append(f"      {name:<8} data {r['median_data']:10.4f}  MC {r['median_mc']:10.4f}  KS {r['ks']:.3f}")
    return "\n".join(L) + "\n"
