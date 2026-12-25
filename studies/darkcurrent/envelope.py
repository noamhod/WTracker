### the beam envelope: robust spread (half the 16-84% interval) of the straight-line track extrapolations
### vs z, in lab x and y, from the dipole exit to the tracker. the WAIST is where the spread is smallest.
### Run940 and Run943 are data (base selection, HT1250, no other cut); MC core/broad use the truth labels.
### NB upstream of the steel window (z<0) every line is smeared by its ~1 mrad multiple scattering there.
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import table, compare, mceff, cutflow as CF, darkkill as DK
import ROOT
ZS = np.r_[np.arange(-3030,-400,50),np.arange(-400,210,10)]
def env(T,ax):
    r0 = np.array([t["r0"] for t in T]); th = np.array([t["thx"] if ax==0 else t["thy"] for t in T])
    X = r0[:,ax][:,None]+np.tan(th)[:,None]*(ZS[None,:]-r0[:,2][:,None])
    return 0.5*(np.percentile(X,84,0)-np.percentile(X,16,0))
S = {"Run940 (dark current)":compare.tracks(table.feats("HT1250",940),CF.BASE,None),
     "Run943 (all)":compare.tracks(table.feats("HT1250",943),CF.BASE,None)}
M = pickle.load(open("dkstudy/feat/MC943v3HT1250_30.pkl","rb")); P = DK.pop_truth("data/e320_dkstudy/MC943v3_misaligned_wbkg/runs/tree_Run30.root")
sel = mceff.stage(M,CF.BASE,None); lab = np.array([P.get((i,mceff.match(t)[1]),[-1])[0] if mceff.match(t)[0]==5 else -1 for i,t in sel])
S["MC core (truth)"] = [t for (i,t),l in zip(sel,lab) if l==0]; S["MC broad (truth)"] = [t for (i,t),l in zip(sel,lab) if l>=1]
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
cv = ROOT.TCanvas("c","c",1500,560); cv.Divide(2,1); keep = []
cols = [ROOT.kRed+1,ROOT.kAzure+2,ROOT.kBlack,ROOT.kOrange+7]
for j,ax in enumerate((0,1)):
    cv.cd(j+1); ROOT.gPad.SetGrid(); ROOT.gPad.SetLogy(1)
    fr = ROOT.gPad.DrawFrame(-3100,0.2,250,30,";lab z [mm]  (dipole exit -3032, window 0, ALPIDE_0 +125);"+("x" if ax==0 else "y")+" spread of the extrapolated tracks [mm]"); keep.append(fr)
    L = ROOT.TLegend(0.14,0.70,0.62,0.89); L.SetBorderSize(0); L.SetFillStyle(0)
    for (nm,T),c in zip(S.items(),cols):
        w = env(T,ax); i = int(np.argmin(w)); g = ROOT.TGraph(len(ZS),ZS.astype(float),w); g.SetLineColor(c); g.SetLineWidth(3); g.Draw("L same")
        L.AddEntry(g,f"{nm}: waist {w[i]:.2f} mm at z = {ZS[i]:.0f}","l"); keep.append(g)
        print(f"{'xy'[ax]}  {nm:24s} waist {w[i]:5.2f} mm at z = {ZS[i]:6.0f} mm ({124.8-ZS[i]:5.0f} mm upstream of ALPIDE_0);  at ALPIDE_0 {w[np.argmin(abs(ZS-125))]:.2f}, at window {w[np.argmin(abs(ZS))]:.2f}, at dipole exit {w[0]:.2f}")
    L.Draw(); keep.append(L)
    for z in (0,124.8): l = ROOT.TLine(z,0.2,z,30); l.SetLineStyle(3); l.Draw(); keep.append(l)
cv.SaveAs("dkstudy/envelope.png"); cv.SaveAs("dkstudy/envelope.pdf")
