# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Per-trigger multiplicities (pixels/layer, clusters/layer, seeds, good and selected tracks) and their plot
vs the trigger number, <run>_multiplicities_vs_triggers.pdf/.png (port of tracker_lib/counters.py)."""
import array

import numpy as np

from ..io.rootenv import import_root

ROOT = import_root()

# the pad margins when this module is imported (ROOT's defaults): plot_counters restores THESE afterwards, also
# when the caller had set others before (as the old code did; the later analysis pages are drawn with them)
pad_mrg_bot = ROOT.gStyle.GetPadBottomMargin()
pad_mrg_lft = ROOT.gStyle.GetPadLeftMargin()
pad_mrg_rgt = ROOT.gStyle.GetPadRightMargin()

COUNTERS = ["Pixels/layer", "Clusters/layer", "Track Seeds", "Good Tracks", "Selected Tracks"]
counters_cols = [ROOT.kBlack, ROOT.kBlue, ROOT.kRed, ROOT.kOrange + 1, ROOT.kGreen + 2]
counters_mrks = [23, 22, 26, 24, 20]


class TriggerCounters:
    def __init__(self):
        self.counters_x_trg = array.array('d')
        self.counters_y_val = {c: array.array('d') for c in COUNTERS}

    def append_global_counters(self):
        for c in COUNTERS:
            self.counters_y_val[c].append(0)

    def set_global_counter(self, counter, idx, val):
        self.counters_y_val[counter][idx] = val

    def plot_counters(self, foutpdfname, runnum):
        x, yv = self.counters_x_trg, self.counters_y_val
        gmax, gmin = -1e10, +1e10
        for c in COUNTERS:
            mx, mn = max(yv[c]), min(yv[c])
            gmax = mx if mx > gmax else gmax
            gmin = mn if mn < gmin else gmin
        gmin = 0.5
        gmax = gmax * 5
        print(f"gmin={gmin}, gmax={gmax}")
        graphs = {}
        mg = ROOT.TMultiGraph()
        leg = ROOT.TLegend(0.06, 0.86, 0.99, 1.02)
        leg.SetNColumns(len(COUNTERS))
        leg.SetFillStyle(4000)
        leg.SetFillColor(0)
        leg.SetTextFont(42)
        leg.SetTextSize(0.045)
        leg.SetBorderSize(0)
        for i, c in enumerate(COUNTERS):
            gname = f"{c}_vs_trg"
            g = graphs[gname] = ROOT.TGraph(len(x), x, yv[c])
            g.SetBit(ROOT.TGraph.kIsSortedX)
            g.GetXaxis().SetLimits(x[0] - 2, x[-1] + 2)
            g.SetLineColor(counters_cols[i])
            g.SetMarkerColor(counters_cols[i])
            g.SetMarkerStyle(counters_mrks[i])
            g.SetMarkerSize(0.8)
            g.SetMaximum(gmax)
            g.SetMinimum(gmin)
            leg.AddEntry(g, f"{c}", "lp")
            mg.Add(g)
        ROOT.gStyle.SetPadBottomMargin(0.1)
        ROOT.gStyle.SetPadLeftMargin(0.08)
        ROOT.gStyle.SetPadRightMargin(0.04)
        cnv = ROOT.TCanvas("cnv_hits_vs_trg_all", "", 1000, 500)
        cnv.SetTicks(1, 1)
        cnv.SetGridx()
        cnv.SetGridy()
        cnv.SetLogy()
        mg.Draw("alp")
        mg.SetTitle(";EUDAQ Trigger Number;Multiplicity")
        mg.SetMaximum(gmax)
        mg.SetMinimum(gmin)
        mg.GetXaxis().SetLimits(x[0] - 2, x[-1] + 2)
        mg.GetXaxis().SetTitleSize(1.1 * mg.GetXaxis().GetTitleSize())
        mg.GetYaxis().SetTitleSize(1.1 * mg.GetYaxis().GetTitleSize())
        cnv.RedrawAxis()
        leg.Draw()
        s = ROOT.TLatex()
        s.SetNDC(1)
        s.SetTextAlign(13)
        s.SetTextColor(ROOT.kBlack)
        s.SetTextFont(22)
        s.SetTextSize(0.045)
        s.DrawLatex(0.15, 0.85, f"Run {runnum}")
        cnv.Update()
        cnv.SaveAs(f"{foutpdfname}")
        cnv.SaveAs(f'{foutpdfname.replace(".pdf", ".png")}')
        ctr = COUNTERS[-1]
        print(f"Avg+/-Std for {ctr}: {np.mean(yv[ctr])} +/- {np.std(yv[ctr])}")
        ROOT.gStyle.SetPadBottomMargin(pad_mrg_bot)
        ROOT.gStyle.SetPadLeftMargin(pad_mrg_lft)
        ROOT.gStyle.SetPadRightMargin(pad_mrg_rgt)
