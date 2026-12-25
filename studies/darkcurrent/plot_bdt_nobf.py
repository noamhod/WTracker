### compare, in OVERALL efficiency relative to the no-butterfly sample:
###   butterfly only | A: butterfly then the old (in-butterfly) BDT | B: the new no-butterfly BDT then butterfly
###   | the new BDT alone. then plot the inputs and the score before/after the butterfly.
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N, bdt
import ROOT
### which no-butterfly BDT variant to show (default V5); outputs get a _v5-style suffix
### with DKCHI2=wide the chi2/dof window is open; the old in-butterfly BDT (A) is then not comparable
V=sys.argv[1] if(len(sys.argv)>1) else "V5"; SFX="_"+V.lower()+N.MSFX
Z=np.load(f"dkstudy/bdt_nobf{N.MSFX}_scores.npz"); ss,sd=Z[V+"_s"],Z[V+"_d"]; bs,bd=Z["bf_s"],Z["bf_d"]
print("variant",V)
O=np.load("dkstudy/bdt_scores_943_940.npz"); sA,dA=O["signal_score"],O["dark_score"]   ### old, inside the butterfly
if(N.WIDE): sA,dA=None,None
eb_s,eb_d=bs.mean(),bd.mean()
print("butterfly only:                 signal %5.1f%%  dark %5.1f%%  d/s %.3f"%(100*eb_s,100*eb_d,eb_d/eb_s))
print("%-10s | %-30s | %-30s | %-30s"%("overall sig","A: butterfly -> old BDT","B: new BDT -> butterfly","new BDT alone (no butterfly)"))
for E in (0.65,0.60,0.55,0.50,0.45,0.40,0.35,0.30):
    ### A: the old BDT acts inside the butterfly, so it must keep E/eb_s of it
    eA=E/eb_s; dAo=eb_d*(dA<=np.quantile(sA,eA)).mean() if(sA is not None) else float("nan")
    ### B: scan the new-BDT threshold until the overall (BDT AND butterfly) signal efficiency is E
    ts=np.quantile(ss,np.linspace(0.01,1,2000)); effB=np.array([((ss<=t)&bs).mean() for t in ts])
    tB=ts[np.argmin(abs(effB-E))]; dBo=((sd<=tB)&bd).mean(); sBo=((ss<=tB)&bs).mean()
    tC=np.quantile(ss,E); dCo=(sd<=tC).mean()
    print("   %5.0f%%   | dark %5.2f%%  d/s %.3f          | dark %5.2f%%  d/s %.3f  (sig %4.1f%%) | dark %5.2f%%  d/s %.3f"%(
        100*E,100*dAo,dAo/E,100*dBo,dBo/sBo,100*sBo,100*dCo,dCo/E))
### ---------------- plots ----------------
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetTitleFontSize(0.05)
K,P,C,X2=[x[Z["sub"]] for x in N.F[943]]; Kd,Pd,Cd,X2d=N.F[940]
### mean nx and ny over the 5 planes
def agg(C): return np.column_stack([C[:,1::3].mean(1),C[:,2::3].mean(1)])
cols_s=np.column_stack([K,P,X2,agg(C)]); cols_d=np.column_stack([Kd,Pd,X2d,agg(Cd)])
specs=[("d^{2}",0,40,80,True),("u_{x} [local #sigma]",-8,8,64,True),("u_{y} [local #sigma]",-8,8,64,True),
       ("z(#theta_{xz}) [#sigma]",-6,6,60,True),("z(#theta_{yz}) [#sigma]",-6,6,60,True),
       ("z(x_{0}) at the tracker [#sigma]",-8,8,64,True),("z(y_{0}) at the tracker [#sigma]",-4,4,40,False),
       (("#chi^{2}/dof",0,5,50,True) if(N.WIDE) else ("#chi^{2}/dof",0.2,0.7,25,False)),("mean cluster extent n_{x} [pixels]",1,3,20,False),("mean cluster extent n_{y} [pixels]",1,3,20,False)]
keep=[]
def pair(i,vs,vd,xt,lo,hi,nb,lg,tag):
    hs=ROOT.TH1D(f"s{tag}{i}",";"+xt+";fraction of tracks",nb,lo,hi); hd=ROOT.TH1D(f"d{tag}{i}","",nb,lo,hi); hs.Sumw2(); hd.Sumw2()
    for v in vs: hs.Fill(min(max(v,lo+1e-9),hi-1e-9))
    for v in vd: hd.Fill(min(max(v,lo+1e-9),hi-1e-9))
    hs.Scale(1./hs.Integral()); hd.Scale(1./hd.Integral())
    hs.SetLineColor(ROOT.kAzure+2); hs.SetFillColorAlpha(ROOT.kAzure-9,0.6); hs.SetLineWidth(2)
    hd.SetLineColor(ROOT.kRed+1); hd.SetMarkerColor(ROOT.kRed+1); hd.SetMarkerStyle(20); hd.SetMarkerSize(0.6)
    mx=max(hs.GetMaximum(),hd.GetMaximum())
    if(lg): hs.SetMaximum(5*mx); hs.SetMinimum(1e-5)
    else:   hs.SetMaximum(1.35*mx); hs.SetMinimum(0)
    hs.Draw("hist"); hd.Draw("e1 same"); keep.extend([hs,hd]); return hs,hd
cv=ROOT.TCanvas("c1","c1",2000,820); cv.Divide(5,2)
for i,(xt,lo,hi,nb,lg) in enumerate(specs):
    cv.cd(i+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(lg)
    hs,hd=pair(i,cols_s[:,i],cols_d[:,i],xt,lo,hi,nb,lg,"f")
    if(i==0):
        L=ROOT.TLegend(0.35,0.72,0.88,0.88); L.SetBorderSize(0); L.SetFillStyle(0)
        L.AddEntry(hs,"Run943 signal (%d)"%len(K),"f"); L.AddEntry(hd,"Run940 dark (%d)"%len(Kd),"pe"); L.Draw(); keep.append(L)
cv.SaveAs(f"dkstudy/bdt_nobf{SFX}_inputs.png"); cv.SaveAs(f"dkstudy/bdt_nobf{SFX}_inputs.pdf")
### per-plane nx (top) and ny (bottom), the actual BDT inputs
cv3=ROOT.TCanvas("c3","c3",2000,820); cv3.Divide(5,2)
for j,q in enumerate(("nx","ny")):
    for i,d in enumerate(N.DETS):
        cv3.cd(5*j+i+1); ROOT.gPad.SetTicks(1,1)
        col=3*i+1+j
        pair(10*j+i,C[:,col],Cd[:,col],f"cluster extent {q} [pixels], ALPIDE_{d[-1]}",0.5,4.5,4,False,"pp")
cv3.SaveAs(f"dkstudy/bdt_nobf{SFX}_clusters.png"); cv3.SaveAs(f"dkstudy/bdt_nobf{SFX}_clusters.pdf")
cv2=ROOT.TCanvas("c2","c2",2000,520); cv2.Divide(5,1)
for j,(sel_s,sel_d,lg,tt) in enumerate(((None,None,False,"no butterfly"),(None,None,True,"no butterfly"),(bs,bd,False,"after the butterfly"),(bs,bd,True,"after the butterfly"))):
    cv2.cd(j+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(lg)
    a=ss if sel_s is None else ss[sel_s]; b=sd if sel_d is None else sd[sel_d]
    hs,hd=pair(j,a,b,"BDT score (out-of-fold), "+tt,0,1,40,lg,"sc")
    L=ROOT.TLegend(0.30,0.74,0.88,0.88); L.SetBorderSize(0); L.SetFillStyle(0)
    L.AddEntry(hs,"signal (%d)"%len(a),"f"); L.AddEntry(hd,"dark (%d)"%len(b),"pe"); L.Draw(); keep.append(L)
cv2.cd(5); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetGrid()
fr=ROOT.gPad.DrawFrame(0,0,1,0.6,";overall signal kept (vs no butterfly);overall dark kept"); keep.append(fr)
q=np.linspace(0.01,1,200); gr=[]
xA=eb_s*q; yA=np.array([eb_d*(dA<=np.quantile(sA,x)).mean() for x in q]) if(sA is not None) else None
tsB=np.quantile(ss,q); xB=np.array([((ss<=t)&bs).mean() for t in tsB]); yB=np.array([((sd<=t)&bd).mean() for t in tsB])
yC=np.array([(sd<=t).mean() for t in tsB])
CUR=[(xB,yB,ROOT.kRed+1,"B: new BDT #rightarrow butterfly"),(q,yC,ROOT.kGreen+2,"new BDT alone")]
if(yA is not None): CUR=[(xA,yA,ROOT.kAzure+2,"A: butterfly #rightarrow old BDT")]+CUR
for x,y,col,lab in CUR:
    g=ROOT.TGraph(len(x),np.ascontiguousarray(x),np.ascontiguousarray(y)); g.SetLineColor(col); g.SetLineWidth(3); g.SetTitle(lab); g.Draw("L same"); gr.append(g)
pt=ROOT.TGraph(1,np.array([eb_s]),np.array([eb_d])); pt.SetMarkerStyle(29); pt.SetMarkerSize(2.5); pt.SetMarkerColor(ROOT.kBlack); pt.Draw("P same"); gr.append(pt)
L=ROOT.TLegend(0.12,0.68,0.70,0.88); L.SetBorderSize(0); L.SetFillStyle(0)
for g in gr[:len(CUR)]: L.AddEntry(g,g.GetTitle(),"l")
L.AddEntry(pt,"butterfly only","p"); L.Draw(); keep+=gr+[L]
cv2.SaveAs(f"dkstudy/bdt_nobf{SFX}_score.png"); cv2.SaveAs(f"dkstudy/bdt_nobf{SFX}_score.pdf")
