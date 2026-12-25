### Run943 vs the fitted two-population MC (core + broad stacked), the 7 kinematic BDT inputs
import sys,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('.')
import ROOT
from fit2pop import BINS,NAMES
Z=np.load(sys.argv[1] if len(sys.argv)>1 else "dkstudy/mc/fit2pop.npz"); X,pop,w,XD=Z["X"],Z["pop"],Z["w"],Z["X943"]
### 13 columns = the 7 engineered features + the 6 raw track parameters (fit3pop.py)
if(X.shape[1]==13):
    import fit3pop; BINS=BINS+fit3pop.RAWB
out=sys.argv[2] if len(sys.argv)>2 else "dkstudy/mc/fit2pop"
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
TT=["d^{2}","u_{x}","u_{y}","z(#theta_{xz})","z(#theta_{yz})","z(x_{0})","z(y_{0})",
    "x at the dipole exit [mm]","y at the dipole exit [mm]","#theta_{xz} [mrad]","#theta_{yz} [mrad]","x at ALPIDE_0 [mm]","y at ALPIDE_0 [mm]"]
cv=ROOT.TCanvas("c","c",2000,820*(2 if len(BINS)>8 else 1)); cv.Divide(4,2*(2 if len(BINS)>8 else 1)); keep=[]
for j,b in enumerate(BINS):
    cv.cd(j+1); ROOT.gPad.SetLogy(1); ROOT.gPad.SetTicks(1,1)
    x=np.clip(X[:,j],b[0]+1e-9,b[-1]-1e-9); xd=np.clip(XD[:,j],b[0]+1e-9,b[-1]-1e-9)
    hd,_=np.histogram(xd,b); nd=hd.sum(); W=w.sum()
    def H(nm,v,ww,col):
        h=ROOT.TH1D(nm,";"+TT[j]+";fraction / bin",len(b)-1,b.astype(float)); 
        for a,c in zip(v,ww): h.Fill(a,c)
        h.Scale(1./W); h.SetLineColor(col); h.SetLineWidth(2); keep.append(h); return h
    hc=H(f"c{j}",x[pop==0],w[pop==0],ROOT.kAzure+2); hb=H(f"b{j}",x[pop==1],w[pop==1],ROOT.kOrange+7)
    hs=hc.Clone(f"s{j}"); hs.Add(hb); hs.SetLineColor(ROOT.kBlack); keep.append(hs)
    g=ROOT.TH1D(f"d{j}","",len(b)-1,b.astype(float))
    for i,v in enumerate(hd): g.SetBinContent(i+1,v/nd); g.SetBinError(i+1,np.sqrt(v)/nd)
    g.SetMarkerStyle(20); g.SetMarkerSize(0.5); keep.append(g)
    hs.SetMinimum(1e-5); hs.SetMaximum(3*max(hs.GetMaximum(),g.GetMaximum())); hs.Draw("hist"); hc.Draw("hist same"); hb.Draw("hist same"); g.Draw("pe same")
    if(j==0):
        L=ROOT.TLegend(0.35,0.66,0.88,0.88); L.SetBorderSize(0); L.SetFillStyle(0)
        L.AddEntry(g,"Run943","pe"); L.AddEntry(hs,"MC core + broad","l"); L.AddEntry(hc,"MC core","l"); L.AddEntry(hb,"MC broad","l"); L.Draw(); keep.append(L)
cv.SaveAs(out+".png")
