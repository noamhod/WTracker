### the beam-background runs vs Run940 and Run943 under the HT1500 dark-kill BDT: log10(score), and the rate
### per good trigger vs the MC core efficiency the cut corresponds to (chi2/dof < 3, no butterfly).
import sys,pickle,numpy as np
sys.path.append('dkstudy')
import ROOT
from scipy.stats import chi2 as CHI2
R = pickle.load(open("dkstudy/apply_bkg.pkl","rb")); E = R["effcurve"]
SM = [("Run943 (signal)",ROOT.kAzure+2),("Run940 (dark, OOF)",ROOT.kRed+1),("Run934 (beam bkg)",ROOT.kMagenta+1),("Runs 934-939 pooled",ROOT.kBlack)]
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
cv = ROOT.TCanvas("c","c",1600,600); cv.Divide(2,1); keep = []
cv.cd(1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
L1 = ROOT.TLegend(0.13,0.66,0.60,0.88); L1.SetBorderSize(0); L1.SetFillStyle(0)
for i,(nm,col) in enumerate(SM):
    d = R[nm]; h = ROOT.TH1D(f"h{i}",";log_{10}(BDT score)  (core-like #leftarrow #rightarrow dark-like);fraction of tracks / bin",50,-4,0)
    for x in np.log10(np.clip(d["s"],1e-4,1.)): h.Fill(min(x,-1e-9))
    h.Scale(1./h.Integral()); h.SetLineColor(col); h.SetLineWidth(2); h.SetMinimum(1e-5); h.SetMaximum(3)
    h.Draw("hist" if i==0 else "hist same"); L1.AddEntry(h,nm,"l"); keep.append(h)
for e,c in R["cuts"].items():
    l = ROOT.TLine(np.log10(c),1e-5,np.log10(c),3); l.SetLineStyle(7); l.SetLineColor(ROOT.kGreen+2); l.Draw(); keep.append(l)
L1.Draw(); keep.append(L1)
cv.cd(2); ROOT.gPad.SetLogy(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1)
fr = ROOT.gPad.DrawFrame(0,1e-4,0.25,50,"HT1500, BDT + #chi^{2}/dof < 3;MC core efficiency per 5-plane particle;tracks / good trigger"); keep.append(fr)
L2 = ROOT.TLegend(0.13,0.70,0.62,0.88); L2.SetBorderSize(0); L2.SetFillStyle(0)
idx = np.unique(np.linspace(0,len(E["v"])-1,300).astype(int)); eff = (idx+1)/E["ncore"]; th = E["v"][idx]
for nm,col in SM:
    d = R[nm]; s = np.sort(d["s"][d["c2"]<3]); n = np.searchsorted(s,th,side="right")
    m = n>=1; g = ROOT.TGraph(int(m.sum()),eff[m].astype(float),(n[m]/d["ng"]).astype(float)); g.SetLineColor(col); g.SetLineWidth(3); g.Draw("L same")
    L2.AddEntry(g,f"{nm}: {d['ng']} good trig","l"); keep.append(g)
b = ROOT.TLine(0,1e-3,0.25,1e-3); b.SetLineStyle(3); b.Draw(); keep.append(b)
L2.Draw(); keep.append(L2)
cv.SaveAs("dkstudy/apply_bkg.png"); cv.SaveAs("dkstudy/apply_bkg.pdf")
