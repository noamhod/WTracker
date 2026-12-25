# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The plots of a trained BDT, one PDF: <output_root>/bdt/<name>/<name>_plots.pdf

  1. the inputs (and chi2/dof): every sample, normalised (data solid, MC dashed; the MC signal: its core tracks)
  2. the score of every sample (log y), with the working points
  3. ROC curves: the background kept vs the signal kept (data, out-of-fold; and the MC core particles if any)
  4. per working point: the signal efficiency vs the rate of every test and background sample, after each stage
"""
from __future__ import annotations

import numpy as np

from .features import INPUTS
from .report import STAGES, Evaluation
from .train import core_keys, particle_curve

# the data samples take these hues in order; an MC sample takes the hue of the data sample it is `like` (dashed),
# else the next free one
HUES = ["#2a6fdb", "#e8833a", "#c0392b", "#7d3c98", "#16a085", "#7f8c8d", "#b7950b"]


def _style(spec):
    col, free = {}, iter(HUES * 3)
    for s in spec.samples:
        if not s.is_mc:
            col[s.label] = next(free)
    for s in spec.samples:
        if s.is_mc:
            col[s.label] = col[s.like] if s.like else next(free)
    return {s.label: dict(color=col[s.label], ls="--" if s.is_mc else "-", lw=1.6) for s in spec.samples}


def plot(ev: Evaluation):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    sp, data, scores = ev.spec, ev.data, ev.scores
    sty = _style(sp)
    path = ev.outdir / f"{sp.name}_plots.pdf"
    mcs = sp.of_role("mc_signal")
    core = None
    if mcs:
        _, keys = core_keys(data[mcs[0].label], sp.mc_core_population)
        core = np.array([k is not None for k in keys])

    def sel(lab):   # the tracks drawn for a sample: the MC signal's core tracks
        d = data[lab]
        return core if (mcs and lab == mcs[0].label) else np.ones(len(d.trigger), bool)

    with PdfPages(path) as pdf:
        # 1. inputs
        names = list(sp.inputs) + (["chi2dof"] if "chi2dof" not in sp.inputs else [])
        nc = 3
        nr = int(np.ceil(len(names) / nc))
        fig, axs = plt.subplots(nr, nc, figsize=(13, 3.6 * nr), squeeze=False)
        for ax, name in zip(axs.flat, names):
            vals = {lab: data[lab].col(name)[sel(lab)] for lab in data}
            allv = np.concatenate([v for v in vals.values() if len(v)])
            lo, hi = np.percentile(allv, [0.5, 99.5]) if len(allv) else (0, 1)
            if name == "chi2dof":
                lo, hi = 0, min(hi, 10)
            bins = np.linspace(lo, hi, 61)
            for lab, v in vals.items():
                if len(v):
                    ax.hist(np.clip(v, lo, hi), bins=bins, density=True, histtype="step", label=lab, **sty[lab])
            ax.set_xlabel(f"{name}: {INPUTS[name]}", fontsize=9)
            ax.set_yticks([])
        for ax in list(axs.flat)[len(names):]:
            ax.axis("off")
        axs.flat[0].legend(fontsize=7, frameon=False)
        fig.suptitle(f"{sp.name}: the inputs (base selection, normalised; MC dashed: the MC signal's core tracks)")
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # 2. scores
        fig, ax = plt.subplots(figsize=(9, 6))
        bins = np.linspace(0, 1, 101)
        for lab in data:
            s = scores[lab][sel(lab)]
            if len(s):
                ax.hist(s, bins=bins, density=True, histtype="step", label=f"{lab} ({len(s)})", **sty[lab])
        for e, c in ev.cuts.items():
            ax.axvline(c, color="#999999", lw=0.8)
            ax.text(c, ax.get_ylim()[1] if ax.get_ylim()[1] > 0 else 1, f" {100 * e:g}%", rotation=90, fontsize=7,
                    va="top", color="#666666")
        ax.set_yscale("log")
        ax.set_xlabel("BDT score (probability of background; the cut keeps score <= threshold)")
        ax.set_ylabel("tracks (normalised)")
        ax.legend(fontsize=8, frameon=False)
        ax.set_title(f"{sp.name}: the score of every sample\n(training samples out-of-fold; grey: the working points)",
                     fontsize=10)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # 3. ROC: fraction of a background-like sample kept vs fraction of the signal kept
        fig, ax = plt.subplots(figsize=(8, 6))
        sig = sp.of_role("signal")[0].label
        grid = np.linspace(0, 1, 401)[1:]
        s_sig = np.sort(scores[sig])
        for s in sp.of_role("background", "test", "mc_background"):
            sb = np.sort(scores[s.label])
            if len(sb) == 0:
                continue
            cuts = np.quantile(s_sig, grid)
            ax.plot(grid, np.searchsorted(sb, cuts, side="right") / len(sb), label=f"{sig} vs {s.label}", **sty[s.label])
        if mcs:
            M = data[mcs[0].label]
            _, keys = core_keys(M, sp.mc_core_population)
            curve = particle_curve(scores[M.label], keys)
            for s in sp.of_role("test"):
                sb = np.sort(scores[s.label])
                if len(curve) and len(sb):
                    effs = np.arange(1, len(curve) + 1) / len(curve)
                    ax.plot(effs, np.searchsorted(sb, curve, side="right") / len(sb), color=sty[s.label]["color"],
                            ls=":", lw=1.6, label=f"MC core particles vs {s.label}")
        ax.set_yscale("log")
        ax.set_xlabel("signal kept (fraction of its base tracks; MC: of the core particles found)")
        ax.set_ylabel("background kept (fraction of its base tracks)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, frameon=False)
        ax.set_title(f"{sp.name}: ROC (the BDT cut alone)")
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # 4. per working point: rate of every test/background sample per stage
        others = sp.of_role("background", "test", "mc_background")
        if others:
            fig, axs = plt.subplots(1, len(STAGES), figsize=(14, 5), sharey=True)
            effs = sorted(ev.cuts)
            for ax, stage in zip(axs, STAGES):
                for s in others:
                    d = data[s.label]
                    y = [ev.stage_mask(s.label, ev.cuts[e], stage).sum() / d.ngood for e in effs]
                    ax.plot([100 * e for e in effs], y, marker="o", ms=4, label=s.label, **sty[s.label])
                ax.set_xscale("log")
                ax.set_yscale("log")
                ax.set_xlabel("working point: signal efficiency of the BDT alone [%]")
                ax.set_title(f"after {stage}" if stage != "BDT" else "the BDT alone")
                ax.grid(alpha=0.3, which="both")
            axs[0].set_ylabel("tracks per good trigger")
            axs[0].legend(fontsize=8, frameon=False)
            fig.suptitle(f"{sp.name}: rates at the working points (chi2/dof < {ev.c2:g}, then the butterfly)")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    return path
