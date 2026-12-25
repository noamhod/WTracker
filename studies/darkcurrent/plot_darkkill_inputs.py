### the dark-kill BDT (MC core truth vs Run940, darkkill.py) at one HT: its 6 inputs, chi2/dof (a cut, not an
### input), and its score, for Run943, Run940 and the final Run943-like MC (total, core, broad). unit area.
### Run940 and MC scores are out-of-fold, Run943 is scored by the mean of the 5 fold models.
### usage: python dkstudy/plot_darkkill_inputs.py [HT] [MCTAG]
import sys,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import darkkill as DK, bdt
import ROOT
H = int(sys.argv[1]) if(len(sys.argv)>1) else 1500
TAG = sys.argv[2] if(len(sys.argv)>2) else "MC943v3"
DK.TAG = TAG
P,run = DK.mc_truth(TAG); D = DK.train(H,P,run)
dm = D["dm"]; lab = dm["lab"]
t10,e10 = DK.cut_for(dm,D["sm"],dm["c2"]<3,0.10)
r940 = ((D["s0"]<=t10)&(D["d0"]["c2"]<3)).sum()/D["n0"]; r943 = ((D["s9"]<=t10)&(D["d9"]["c2"]<3)).sum()/D["n9"]
auc = bdt.auc(D["sm"][D["sig"]],D["s0"])
print(f"HT{H}: AUC(core vs 940) {auc:.3f};  cut at 10% core efficiency: score <= {t10:.4f}  -> Run940 {r940:.4f}/trig, Run943 {r943:.2f}/trig")

ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetTitleFontSize(0.05)
### the fitted slopes are quantised by the pixel pitch, so the angles get coarse bins (fine ones show a comb)
V = [("x at the dipole exit [mm]",0,-15,40,55),("y at the dipole exit [mm]",1,-50,15,65),("#theta_{xz} [mrad]",2,-10,3,20),
     ("#theta_{yz} [mrad]",3,22,46,24),("x at ALPIDE_0 [mm]",4,-10,12,88),("y at ALPIDE_0 [mm]",5,72,106,68)]
keep = []
def hist(nm,v,lo,hi,nb,col,w=None):
    h = ROOT.TH1D(nm,"",nb,lo,hi); h.Sumw2()
    for j,x in enumerate(v): h.Fill(min(max(x,lo+1e-9),hi-1e-9),1. if(w is None) else w[j])
    h.SetLineColor(col); h.SetMarkerColor(col); h.SetLineWidth(2); keep.append(h); return h
def panel(i,v9,v0,vm,xt,lo,hi,nb,lg=True,cut=None):
    a = hist(f"a{i}",v9,lo,hi,nb,ROOT.kAzure+2); a.SetFillColorAlpha(ROOT.kAzure-9,0.55)
    b = hist(f"b{i}",v0,lo,hi,nb,ROOT.kRed+1); b.SetMarkerStyle(20); b.SetMarkerSize(0.55)
    m = hist(f"m{i}",vm,lo,hi,nb,ROOT.kBlack)
    mc = hist(f"c{i}",vm[lab==0],lo,hi,nb,ROOT.kBlue+1); mc.SetLineStyle(2)
    mb = hist(f"r{i}",vm[lab>=1],lo,hi,nb,ROOT.kOrange+7); mb.SetLineStyle(2)
    for h in (a,b): h.Scale(1./max(h.Integral(),1))
    nm = max(m.Integral(),1)
    for h in (m,mc,mb): h.Scale(1./nm)                 ### core and broad as fractions of the MC total
    a.SetTitle(";"+xt+";fraction of tracks / bin")
    mx = max(a.GetMaximum(),b.GetMaximum(),m.GetMaximum())
    if(lg): a.SetMaximum(6*mx); a.SetMinimum(1e-5)
    else:   a.SetMaximum(1.3*mx); a.SetMinimum(0)
    a.Draw("hist"); mc.Draw("hist same"); mb.Draw("hist same"); m.Draw("hist same"); b.Draw("e1 same")
    if(cut is not None):
        l = ROOT.TLine(cut,a.GetMinimum() if lg else 0,cut,a.GetMaximum()); l.SetLineStyle(7); l.SetLineWidth(2); l.SetLineColor(ROOT.kGreen+2); l.Draw(); keep.append(l)
    return a,b,m,mc,mb
cv = ROOT.TCanvas("c","c",2000,820); cv.Divide(5,2)
for i,(xt,j,lo,hi,nb) in enumerate(V):
    cv.cd(i+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(1)
    hs = panel(i,D["X9"][:,j],D["X0"][:,j],D["Xm"][:,j],xt,lo,hi,nb)
cv.cd(7); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(1)
panel(6,D["d9"]["c2"],D["d0"]["c2"],dm["c2"],"#chi^{2}/dof  (a cut at 3, not a BDT input)",0,6,60,cut=3)
### the score linearly, and as log10 so the region of the tight cuts (score of a few %) opens up
cv.cd(8); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(1)
panel(8,D["s9"],D["s0"],D["sm"],"BDT score (core-like #rightarrow 0, dark-like #rightarrow 1)",0,1,50,cut=t10)
cv.cd(9); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(1)
lg10 = lambda v: np.log10(np.clip(v,1e-5,1.))
panel(9,lg10(D["s9"]),lg10(D["s0"]),lg10(D["sm"]),"log_{10}(BDT score)",-5,0,50,cut=np.log10(t10))
cv.cd(10)
a,b,m,mc,mb = hs
L = ROOT.TLegend(0.05,0.42,0.95,0.95); L.SetBorderSize(0); L.SetFillStyle(0); L.SetTextSize(0.055)
L.SetHeader(f"HT{H}, base selection, #chi^{{2}} open")
L.AddEntry(a,f"Run943 ({len(D['X9'])} tracks)","f"); L.AddEntry(b,f"Run940 dark ({len(D['X0'])} tracks)","pe")
L.AddEntry(m,f"MC total ({len(D['Xm'])} tracks)","l"); L.AddEntry(mc,"   MC core (truth)","l"); L.AddEntry(mb,"   MC broad (truth)","l"); L.Draw(); keep.append(L)
T = ROOT.TPaveText(0.05,0.03,0.95,0.40,"NDC"); T.SetFillStyle(0); T.SetBorderSize(0); T.SetTextAlign(12); T.SetTextSize(0.05)
for s in (f"AUC (MC core vs Run940) = {auc:.3f}",f"dashed green: cut at 10% core efficiency",f"   (score #leq {t10:.3f}, with #chi^{{2}}/dof < 3)",
          f"   Run940: {r940:.4f} / good trigger",f"   Run943: {r943:.2f} / good trigger"): T.AddText(s)
T.Draw(); keep.append(T)
cv.SaveAs(f"dkstudy/darkkill_inputs_HT{H}.png"); cv.SaveAs(f"dkstudy/darkkill_inputs_HT{H}.pdf")
