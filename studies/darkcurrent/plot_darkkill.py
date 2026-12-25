### Run940 rate (tracks per good trigger) vs core signal efficiency per 5-plane particle, per HT, for the
### core-vs-Run940 BDT (+ chi2/dof < 3, with and without the butterfly). the target box: <= 0.001 at >= 10%.
### below ~10 surviving Run940 tracks the 95% CL upper limit is drawn as a dashed line.
### usage: python dkstudy/plot_darkkill.py MCTAG
import sys,pickle,numpy as np
sys.path.append('dkstudy')
import ROOT
from scipy.stats import chi2 as CHI2
TAG = sys.argv[1] if(len(sys.argv)>1) else "MC943v3"
R = pickle.load(open(f"dkstudy/darkkill_{TAG}.pkl","rb"))
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
cv = ROOT.TCanvas("c","c",1500,560); cv.Divide(len(R),1); keep = []
for j,(H,D) in enumerate(R.items()):
    cv.cd(j+1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetGrid(); ROOT.gPad.SetTicks(1,1)
    fr = ROOT.gPad.DrawFrame(0,2e-5,0.32,5,f"HT{H};core signal efficiency per 5-plane particle (MC);Run940 tracks / good trigger"); keep.append(fr)
    for bf,col in ((False,ROOT.kGreen+2),(True,ROOT.kRed+1)):
        ### per core particle: its best eligible track score; their sorted values give the efficiency curve
        ext = (D["c2m"]<3)&(D["bfm"] if bf else True); best = {}
        for k,l,s,e in zip(D["key"],D["lab"],D["sm"],ext):
            if(l==0 and e): best[k] = min(best.get(k,9.),s)
        v = np.sort(np.array(list(best.values())))
        s0 = np.sort(D["s0"][(D["c20"]<3)&(D["bf0"] if bf else True)])
        idx = np.unique(np.linspace(0,len(v)-1,400).astype(int)); eff = (idx+1)/D["ncore"]
        cnt = np.searchsorted(s0,v[idx],side="right"); rate = cnt/D["n0"]; ul = 0.5*CHI2.ppf(0.95,2*(cnt+1))/D["n0"]
        m = cnt>=1
        g = ROOT.TGraph(int(m.sum()),eff[m].astype(float),rate[m].astype(float)); g.SetLineColor(col); g.SetLineWidth(3); g.Draw("L same")
        u = ROOT.TGraph(len(eff),eff.astype(float),ul.astype(float)); u.SetLineColor(col); u.SetLineStyle(2); u.SetLineWidth(2); u.Draw("L same")
        g.SetTitle("BDT + #chi^{2}/dof<3"+(" + butterfly" if bf else "")); keep += [g,u]
    box = ROOT.TBox(0.10,2e-5,0.32,1e-3); box.SetFillColorAlpha(ROOT.kAzure-9,0.35); box.Draw(); keep.append(box)
    for x1,y1,x2,y2 in ((0,1e-3,0.32,1e-3),(0.10,2e-5,0.10,5)):
        l = ROOT.TLine(x1,y1,x2,y2); l.SetLineStyle(3); l.Draw(); keep.append(l)
    if(j==0):
        L = ROOT.TLegend(0.13,0.70,0.65,0.88); L.SetBorderSize(0); L.SetFillStyle(0)
        L.AddEntry(keep[1],"BDT + #chi^{2}/dof<3","l"); L.AddEntry(keep[3],"BDT + #chi^{2}/dof<3 + butterfly","l")
        L.AddEntry(keep[2],"95% CL upper limit","l"); L.AddEntry(box,"target","f"); L.Draw(); keep.append(L)
cv.SaveAs(f"dkstudy/darkkill_{TAG}.png"); cv.SaveAs(f"dkstudy/darkkill_{TAG}.pdf")
