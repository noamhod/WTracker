### the data-driven BDT (Run943 vs 936-939, bdt_data.py): (1) the 6 inputs for Run943, the pooled background
### runs, Run940 and the MC v4 core; (2) log10(score); (3) rate per good trigger vs the MC core efficiency,
### new BDT (solid) vs the MC-core-vs-940 BDT (dashed). chi2/dof < 3, no butterfly.
import sys,pickle,numpy as np
sys.path.append('dkstudy')
import ROOT
R = pickle.load(open("dkstudy/bdt_data.pkl","rb")); N,O,M = R["new"],R["old"],R["mc"]
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetTitleFontSize(0.06)
COL = {"Run943":ROOT.kAzure+2,"936-939 pooled":ROOT.kBlack,"Run940":ROOT.kRed+1,"Run934":ROOT.kMagenta+1,"MC core":ROOT.kGreen+2}
LAB = {"Run943":"Run943 (foil in)","936-939 pooled":"Runs 936-939 (foil out)","Run940":"Run940 (dark)","Run934":"Run934 (foil out)","MC core":"MC v4 core"}
keep = []
def h1(nm,x,b,t):
    h = ROOT.TH1D(nm,t,len(b)-1,np.asarray(b,float))
    for v in np.clip(x,b[0]+1e-9,b[-1]-1e-9): h.Fill(v)
    if(h.Integral()>0): h.Scale(1./h.Integral())
    keep.append(h); return h
### 1: inputs
NM = ["x_{D} [mm]","y_{D} [mm]","#theta_{xz} [mrad]","#theta_{yz} [mrad]","x_{0} [mm]","y_{0} [mm]"]
BB = [np.arange(-15,40.01,1.0),np.arange(-50,15.01,1.0),np.arange(-10,3.01,0.65),np.arange(22,46.01,1.0),np.arange(-10,12.01,0.25),np.arange(72,106.01,0.5)]
SX = {"Run943":N["Run943"]["X"],"936-939 pooled":np.vstack([N[f"Run{r}"]["X"] for r in (936,937,938,939)]),
      "Run940":N["Run940"]["X"],"MC core":M["X"][M["lab"]==0]}
cv = ROOT.TCanvas("ci","ci",1800,900); cv.Divide(3,2)
for j in range(6):
    cv.cd(j+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLeftMargin(0.13); hs = []
    for nm,X in SX.items():
        h = h1(f"i{j}{nm}",X[:,j],BB[j],f";{NM[j]};fraction of base tracks"); h.SetLineColor(COL[nm]); h.SetLineWidth(2); hs.append(h)
    mx = max(h.GetMaximum() for h in hs)
    for i,h in enumerate(hs): h.SetMaximum(1.15*mx); h.Draw("hist" if i==0 else "hist same")
    if(j==0):
        L = ROOT.TLegend(0.45,0.60,0.89,0.89); L.SetBorderSize(0); L.SetFillStyle(0)
        for nm,h in zip(SX,hs): L.AddEntry(h,LAB[nm],"l")
        L.Draw(); keep.append(L)
cv.SaveAs("dkstudy/bdt_data_inputs.png"); cv.SaveAs("dkstudy/bdt_data_inputs.pdf")
### 2+3: score and rate vs core efficiency
cv = ROOT.TCanvas("c","c",2400,600); cv.Divide(3,1)
cv.cd(1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
L1 = ROOT.TLegend(0.13,0.64,0.62,0.89); L1.SetBorderSize(0); L1.SetFillStyle(0)
SS = {k:N[k]["s"] for k in ("Run943","936-939 pooled","Run940","Run934")}|{"MC core":M["s"][M["lab"]==0]}
for i,(nm,s) in enumerate(SS.items()):
    h = h1(f"s{i}",np.log10(np.clip(s,1e-4,1.)),np.linspace(-4,0,51),
           "HT1500, BDT Run943 vs Runs 936-939;log_{10}(BDT score)  (signal-like #leftarrow #rightarrow background-like);fraction of tracks / bin")
    h.SetLineColor(COL[nm]); h.SetLineWidth(2); h.SetMinimum(1e-5); h.SetMaximum(3); h.Draw("hist" if i==0 else "hist same")
    L1.AddEntry(h,LAB[nm]+(" (OOF)" if nm in ("Run943","936-939 pooled") else " (unseen)"),"l")
for e,c in R["cuts"].items():
    l = ROOT.TLine(np.log10(c),1e-5,np.log10(c),3); l.SetLineStyle(7); l.SetLineColor(ROOT.kGreen+2); l.Draw(); keep.append(l)
L1.Draw(); keep.append(L1)
cv.cd(2); ROOT.gPad.SetLogy(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1)
fr = ROOT.gPad.DrawFrame(0,1e-4,0.25,500,"BDT + #chi^{2}/dof < 3:  solid = Run943 vs 936-939,  dashed = MC core vs Run940;MC core efficiency per 5-plane particle;tracks / good trigger"); keep.append(fr)
L2 = ROOT.TLegend(0.12,0.77,0.55,0.89); L2.SetBorderSize(0); L2.SetFillStyle(0)
for D,E,ls in ((N,R["eff"],1),(O,R["eff_old"],2)):
    idx = np.unique(np.linspace(0,len(E["v"])-1,300).astype(int)); eff = (idx+1)/E["ncore"]; th = E["v"][idx]
    for nm in ("Run943","936-939 pooled","Run940"):
        d = D[nm]; s = np.sort(d["s"][d["c2"]<3]); n = np.searchsorted(s,th,side="right"); m = n>=1
        g = ROOT.TGraph(int(m.sum()),eff[m].astype(float),(n[m]/d["ng"]).astype(float)); g.SetLineColor(COL[nm]); g.SetLineWidth(3); g.SetLineStyle(ls); g.Draw("L same")
        if(ls==1): L2.AddEntry(g,f"{LAB[nm]}: {d['ng']} good trig","l")
        keep.append(g)
b = ROOT.TLine(0,1e-3,0.25,1e-3); b.SetLineStyle(3); b.Draw(); keep.append(b)
L2.Draw(); keep.append(L2)
### 4: data only - Run943 kept vs the background rate (Run940 + 936-939 pooled), no MC involved
cv.cd(3); ROOT.gPad.SetLogx(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1)
fr = ROOT.gPad.DrawFrame(1e-3,0,1,25,"data only, #chi^{2}/dof < 3;background tracks / good trigger  (Run940 + Runs 936-939);Run943 tracks / good trigger"); keep.append(fr)
L3 = ROOT.TLegend(0.13,0.75,0.60,0.89); L3.SetBorderSize(0); L3.SetFillStyle(0)
for nm,ls,lab in (("new",1,"BDT Run943 vs Runs 936-939"),("old",2,"BDT MC core vs Run940")):
    r,n9,_ = R["fom"][nm]; i = np.unique(np.geomspace(1,len(r),400).astype(int))-1
    g = ROOT.TGraph(len(i),r[i].astype(float),n9[i].astype(float)); g.SetLineColor(ROOT.kAzure+2); g.SetLineWidth(3); g.SetLineStyle(ls); g.Draw("L same")
    L3.AddEntry(g,lab,"l"); keep.append(g)
t = ROOT.TLine(1e-3,0,1e-3,25); t.SetLineStyle(3); t.Draw(); keep.append(t)
L3.Draw(); keep.append(L3)
cv.SaveAs("dkstudy/bdt_data.png"); cv.SaveAs("dkstudy/bdt_data.pdf")
