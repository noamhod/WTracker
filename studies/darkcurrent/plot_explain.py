### illustrate how d2, u_x and u_y are built, with Run943's calibration and dark track #175
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt,knn,locus,table,compare
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetPalette(ROOT.kBird); ROOT.gStyle.SetTitleFontSize(0.045)
base=dict(c2min=0.2,c2max=0.7,maxcls=4)
K={r:bdt.matrix(compare.tracks(table.feats("HT1250",r),base,table.butterfly(r,cfg)),bdt.KIN) for r in (943,940)}
A,D=K[943],K[940]
c,Si=knn.robust_cov(A); S=np.linalg.inv(Si)
Py=locus.calib_profile(A,3,1,np.arange(20,48,0.5)); Px=locus.calib_profile(A,2,0,np.arange(-12,4,0.25))
ex=np.load("dkstudy/explain_example.npy"); v=ex[:4]
keep=[]
def ellipse(i,j,k,col):
    ### contour d2 = k^2 of the 2D MARGINAL of the 4D gaussian: its covariance is the sub-block of S
    L=np.linalg.cholesky(S[np.ix_([i,j],[i,j])]); t=np.linspace(0,2*np.pi,200)
    P=(L@np.vstack([np.cos(t),np.sin(t)])*k).T+c[[i,j]]
    g=ROOT.TGraph(len(P),np.ascontiguousarray(P[:,0]),np.ascontiguousarray(P[:,1])); g.SetLineColor(col); g.SetLineWidth(3); keep.append(g); return g
def band(P,k,col,style=1,flat=False):
    x,m,w=P; y=(np.zeros_like(m) if flat else m)+k*w
    g=ROOT.TGraph(len(x),np.ascontiguousarray(x),np.ascontiguousarray(y)); g.SetLineColor(col); g.SetLineWidth(2); g.SetLineStyle(style); keep.append(g); return g
def star(x,y):
    g=ROOT.TGraph(1,np.array([float(x)]),np.array([float(y)])); g.SetMarkerStyle(29); g.SetMarkerSize(3.2); g.SetMarkerColor(ROOT.kMagenta+1); keep.append(g); return g
def dark(x,y):
    g=ROOT.TGraph(len(x),np.ascontiguousarray(x),np.ascontiguousarray(y)); g.SetMarkerStyle(20); g.SetMarkerSize(0.4); g.SetMarkerColor(ROOT.kRed); keep.append(g); return g
cv=ROOT.TCanvas("c","c",1600,1250); cv.Divide(2,2)
### (a) y plane: the 2D ellipse (what d2 assumes) vs the measured curved locus (what u_y uses)
cv.cd(1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogz(); ROOT.gPad.SetRightMargin(0.12)
h=ROOT.TH2D("hy","(a) y plane: black = d^{2} ellipse 1,2,3#sigma,  white = locus m_{y} #pm 1,2 w_{y};#theta_{yz} [mrad];y_{dipole} [mm]",90,25,43,90,-50,10)
for a in A: h.Fill(a[3],a[1])
h.Draw("colz"); keep.append(h)
dark(D[:,3],D[:,1]).Draw("P same")
for k in (1,2,3): ellipse(3,1,k,ROOT.kBlack).Draw("L same")
band(Py,0,ROOT.kWhite).Draw("L same")
for k in (-2,-1,1,2): band(Py,k,ROOT.kWhite,2 if abs(k)==2 else 1).Draw("L same")
star(v[3],v[1]).Draw("P same")
### (b) x plane, raw: the beam is a needle along slope ~ -L, because it is focused at the tracker
cv.cd(2); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogz(); ROOT.gPad.SetRightMargin(0.12)
h2=ROOT.TH2D("hx","(b) x plane: correlation -0.993, the ellipse is a needle;#theta_{xz} [mrad];x_{dipole} [mm]",90,-9,1,90,0,28)
for a in A: h2.Fill(a[2],a[0])
h2.Draw("colz"); keep.append(h2)
dark(D[:,2],D[:,0]).Draw("P same")
for k in (1,2,3): ellipse(2,0,k,ROOT.kBlack).Draw("L same")
star(v[2],v[0]).Draw("P same")
### (c) x plane, flattened: x_dipole minus the locus, so the needle's width is visible = u_x
cv.cd(3); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogz(); ROOT.gPad.SetRightMargin(0.12)
h3=ROOT.TH2D("hxf","(c) x plane flattened, lines = #pm1, #pm2 w_{x};#theta_{xz} [mrad];x_{dipole} - m_{x}(#theta_{xz}) [mm]",90,-9,1,90,-4,4)
rA=A[:,0]-np.interp(A[:,2],Px[0],Px[1]); rD=D[:,0]-np.interp(D[:,2],Px[0],Px[1])
for a,r in zip(A,rA): h3.Fill(a[2],r)
h3.Draw("colz"); keep.append(h3)
dark(D[:,2],rD).Draw("P same")
for k in (-2,-1,1,2): band(Px,k,ROOT.kBlack,2 if abs(k)==2 else 1,flat=True).Draw("L same")
star(v[2],v[0]-np.interp(v[2],Px[0],Px[1])).Draw("P same")
### (d) d2: the signal follows chi2 with 4 dof, the dark current has the long tail
cv.cd(4); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy()
d2=lambda V:np.einsum('ij,jk,ik->i',V-c,Si,V-c)
hs=ROOT.TH1D("hs","(d) d^{2} = (v-c)^{T} S^{-1} (v-c);d^{2};fraction of tracks",60,0,40); hd=ROOT.TH1D("hd","",60,0,40); hs.Sumw2(); hd.Sumw2()
for x in d2(A): hs.Fill(min(x,39.99))
for x in d2(D): hd.Fill(min(x,39.99))
hs.Scale(1./hs.Integral()); hd.Scale(1./hd.Integral())
hs.SetLineColor(ROOT.kAzure+2); hs.SetFillColorAlpha(ROOT.kAzure-9,0.6); hs.SetLineWidth(2); hs.SetMinimum(2e-5); hs.SetMaximum(0.3)
hd.SetMarkerStyle(20); hd.SetMarkerColor(ROOT.kRed+1); hd.SetLineColor(ROOT.kRed+1)
hs.Draw("hist"); hd.Draw("e1 same")
bw=40./60; f=ROOT.TF1("chi2_4","[0]*x*exp(-x/2)/4",0,40); f.SetParameter(0,bw); f.SetLineColor(ROOT.kBlack); f.SetLineStyle(2); f.Draw("same")
ln=ROOT.TLine(ex[4],2e-5,ex[4],0.3); ln.SetLineColor(ROOT.kMagenta+1); ln.SetLineWidth(3); ln.Draw()
lg=ROOT.TLegend(0.42,0.62,0.89,0.88); lg.SetBorderSize(0); lg.SetFillStyle(0)
lg.AddEntry(hs,"Run943 signal","f"); lg.AddEntry(hd,"Run940 dark","pe"); lg.AddEntry(f,"#chi^{2} with 4 dof (gaussian beam)","l"); lg.AddEntry(ln,"dark track #175, d^{2}=%.1f"%ex[4],"l"); lg.Draw()
keep+=[hs,hd,f,ln,lg]
cv.SaveAs("dkstudy/feature_explainer.png"); cv.SaveAs("dkstudy/feature_explainer.pdf")
