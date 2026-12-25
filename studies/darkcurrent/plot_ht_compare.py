### seeding scenarios compared: background rate vs the OVERALL core efficiency (baseline efficiency x efficiency
### w.r.t. the baseline), BDT + chi2/dof < 3, for each HT with a result pickle (bdt_final_HT<H>.pkl).
### left: Run940 (independent) and the beam-off background MC; right: Run943 kept per trigger.
### usage: python dkstudy/plot_ht_compare.py [SETUP] [HT ...]   (default "data raw6", 500 1500)
import sys,pickle,numpy as np
import ROOT
SET = sys.argv[1] if(len(sys.argv)>1) else "data raw6"
HTS = [int(h) for h in sys.argv[2:]] or [500,1500]
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetTitleFontSize(0.05)
ROOT.gStyle.SetLabelSize(0.045,"XY"); ROOT.gStyle.SetTitleSize(0.05,"XY")
ROOT.gStyle.SetPadBottomMargin(0.15); ROOT.gStyle.SetPadLeftMargin(0.15); ROOT.gStyle.SetTitleOffset(1.2,"X"); ROOT.gStyle.SetTitleOffset(1.45,"Y")
COL = {500:ROOT.kOrange+7,750:ROOT.kGreen+2,1000:ROOT.kMagenta+1,1250:ROOT.kCyan+2,1500:ROOT.kAzure+2}
keep = []
def curve(R,k,npt=400):
    RR = R["res"][SET]; S = R["samples"]; d = S[k]; m = d["c2"]<3.0
    v = RR["curves"]["+chi2"]; idx = np.unique(np.linspace(0,len(v)-1,npt).astype(int))
    eff = (idx+1)/RR["npool"]*RR["base_eff"]; th = v[idx]
    s = np.sort(RR["scores"][k][m]); n = np.searchsorted(s,th,side="right"); ok = n>=1
    return eff[ok],n[ok]/d["ng"]
cv = ROOT.TCanvas("c","c",1500,650); cv.Divide(2,1)
cv.cd(1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1)
fr = ROOT.gPad.DrawFrame(0,1e-4,0.5,10,f"BDT + #chi^{{2}}/dof < 3 ({SET});overall core efficiency;background tracks / good trigger"); keep.append(fr)
L = ROOT.TLegend(0.48,0.18,0.96,0.42); L.SetBorderSize(0); L.SetFillStyle(1001); L.SetFillColor(ROOT.kWhite); L.SetTextSize(0.036); keep.append(L)
R = {h:pickle.load(open(f"dkstudy/bdt_final_HT{h}.pkl","rb")) for h in HTS}
for h in HTS:
    for k,ls,lab in (("Run940",1,"Run940"),("MC bkg off",2,"MC bkg, beam off")):
        x,y = curve(R[h],k)
        g = ROOT.TGraph(len(x),x.astype(float),y.astype(float)); g.SetLineColor(COL[h]); g.SetLineWidth(3); g.SetLineStyle(ls); g.Draw("L same"); keep.append(g)
        L.AddEntry(g,f"HT{h}: {lab}","l")
b = ROOT.TLine(0,1e-3,0.5,1e-3); b.SetLineStyle(3); b.Draw(); keep.append(b); L.Draw()
cv.cd(2); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1)
fr = ROOT.gPad.DrawFrame(0,0,0.5,60,f"BDT + #chi^{{2}}/dof < 3 ({SET});overall core efficiency;Run943 tracks / good trigger"); keep.append(fr)
L2 = ROOT.TLegend(0.18,0.75,0.6,0.90); L2.SetBorderSize(0); L2.SetFillStyle(1001); L2.SetFillColor(ROOT.kWhite); L2.SetTextSize(0.036); keep.append(L2)
for h in HTS:
    x,y = curve(R[h],"Run943")
    g = ROOT.TGraph(len(x),x.astype(float),y.astype(float)); g.SetLineColor(COL[h]); g.SetLineWidth(3); g.Draw("L same"); keep.append(g)
    L2.AddEntry(g,f"HT{h}: Run943","l")
L2.Draw()
cv.SaveAs("dkstudy/final_ht_compare.png"); cv.SaveAs("dkstudy/final_ht_compare.pdf")
