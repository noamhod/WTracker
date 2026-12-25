### Run943 (signal) vs Run940 (dark): the five BDT inputs, the out-of-fold BDT score and the ROC.
### inputs are calibrated on Run943 only and applied unchanged to Run940 (same dipole and XCOR):
###   d2      4D Mahalanobis distance from the beam ellipse in (xD, yD, thx, thy)
###   u_x     (xD - median_943(thx)) / width_943(thx)   residual from the curved x locus
###   u_y     (yD - median_943(thy)) / width_943(thy)   residual from the curved y locus
###   z_thx   (thx - median) / width,   z_thy likewise
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt,knn,locus,table,compare
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
import ROOT
base=dict(c2min=0.2,c2max=0.7,maxcls=4)
K={r:bdt.matrix(compare.tracks(table.feats("HT1250",r),base,table.butterfly(r,cfg)),bdt.KIN) for r in (943,940)}
A=K[943]
c,Si=knn.robust_cov(A)
Py=locus.calib_profile(A,3,1,np.arange(20,48,0.5)); Px=locus.calib_profile(A,2,0,np.arange(-12,4,0.25))
m=np.median(A,axis=0); w=0.5*(np.percentile(A,84,axis=0)-np.percentile(A,16,axis=0))
def feats(B):
    d2=np.einsum('ij,jk,ik->i',B-c,Si,B-c)
    return np.column_stack([d2,locus.resid(B,2,0,Px),locus.resid(B,3,1,Py),(B[:,2]-m[2])/w[2],(B[:,3]-m[3])/w[3]])
rng=np.random.default_rng(3); sub=rng.choice(len(A),30000,replace=False)
Fs=feats(A[sub]); Fd=feats(K[940])
ss,sd=bdt.oof(Fs,Fd)
np.savez("dkstudy/bdt_scores_943_940.npz",signal_features=Fs,dark_features=Fd,signal_score=ss,dark_score=sd,
         names=np.array(["d2","u_x","u_y","z_thx","z_thy"]))
es,ed=Fs[:,0],Fd[:,0]                         ### the ellipse alone is just a cut on d2
print("N signal %d (random subsample of %d), N dark %d"%(len(ss),len(A),len(sd)))
print("AUC  BDT %.3f   ellipse(d2) %.3f"%(bdt.auc(ss,sd),bdt.auc(es,ed)))
for e in (0.95,0.9,0.8,0.7,0.6,0.5):
    t=np.quantile(ss,e); te=np.quantile(es,e)
    print("   keep %3.0f%% signal: BDT score < %.3f -> dark %5.1f%%  d/s %.3f   | ellipse d2 < %5.2f -> dark %5.1f%%  d/s %.3f"%(
        100*e,t,100*(sd<=t).mean(),(sd<=t).mean()/e,te,100*(ed<=te).mean(),(ed<=te).mean()/e))

ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0); ROOT.gStyle.SetTitleFontSize(0.05)
specs=[("d2",0,30,60,True,"d^{2} (4D Mahalanobis from the beam ellipse)"),
       ("u_x",-6,6,60,True,"u_{x} = residual from the x locus [local #sigma]"),
       ("u_y",-6,6,60,True,"u_{y} = residual from the y locus [local #sigma]"),
       ("z_thx",-5,5,50,True,"z(#theta_{xz}) [#sigma]"),
       ("z_thy",-5,5,50,True,"z(#theta_{yz}) [#sigma]")]
cv=ROOT.TCanvas("c","c",1600,820); cv.Divide(4,2); keep=[]
def pair(name,vs,vd,lo,hi,nb,logy,xt):
    hs=ROOT.TH1D("s_"+name,";"+xt+";fraction of tracks",nb,lo,hi); hd=ROOT.TH1D("d_"+name,";"+xt+";fraction of tracks",nb,lo,hi)
    hs.Sumw2(); hd.Sumw2()
    for v in vs: hs.Fill(min(max(v,lo+1e-9),hi-1e-9))      ### fold the tails into the edge bins
    for v in vd: hd.Fill(min(max(v,lo+1e-9),hi-1e-9))
    hs.Scale(1./hs.Integral()); hd.Scale(1./hd.Integral())
    hs.SetLineColor(ROOT.kAzure+2); hs.SetFillColorAlpha(ROOT.kAzure-9,0.6); hs.SetLineWidth(2)
    hd.SetLineColor(ROOT.kRed+1); hd.SetMarkerColor(ROOT.kRed+1); hd.SetMarkerStyle(20); hd.SetMarkerSize(0.7)
    mx=max(hs.GetMaximum(),hd.GetMaximum())
    if(logy): hs.SetMaximum(5*mx); hs.SetMinimum(2e-5)
    else:     hs.SetMaximum(1.3*mx); hs.SetMinimum(0)
    hs.Draw("hist"); hd.Draw("e1 same")
    keep.extend([hs,hd]); return hs,hd
for i,(nm,lo,hi,nb,lg,xt) in enumerate(specs):
    cv.cd(i+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(lg)
    hs,hd=pair(nm,Fs[:,i],Fd[:,i],lo,hi,nb,lg,xt)
    if(i==0):
        lg_=ROOT.TLegend(0.40,0.72,0.88,0.88); lg_.SetBorderSize(0); lg_.SetFillStyle(0)
        lg_.AddEntry(hs,"Run943 signal (%d)"%len(ss),"f"); lg_.AddEntry(hd,"Run940 dark (%d)"%len(sd),"pe"); lg_.Draw(); keep.append(lg_)
for j,lg in ((6,False),(7,True)):
    cv.cd(j); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(lg)
    pair("score%d"%j,ss,sd,0,1,40,lg,"BDT score, out-of-fold (high = dark-like)")
### ROC: dark kept vs signal kept, BDT and the ellipse (= a d2 cut)
cv.cd(8); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetGrid()
def roc(a,b):
    q=np.linspace(0.02,1,50); return np.array([np.quantile(a,x) for x in q]),q
gs=[]
for (a,b,col,lab) in ((ss,sd,ROOT.kRed+1,"BDT"),(es,ed,ROOT.kAzure+2,"ellipse (d^{2} cut)")):
    ts,q=roc(a,b); y=np.array([(b<=t).mean() for t in ts])
    g=ROOT.TGraph(len(q),np.ascontiguousarray(q),np.ascontiguousarray(y)); g.SetLineColor(col); g.SetLineWidth(3); g.SetTitle(lab); gs.append(g)
fr=ROOT.gPad.DrawFrame(0,0,1,1,";signal kept;dark kept"); keep.append(fr)
diag=ROOT.TLine(0,0,1,1); diag.SetLineStyle(2); diag.Draw(); keep.append(diag)
lr=ROOT.TLegend(0.15,0.72,0.62,0.88); lr.SetBorderSize(0); lr.SetFillStyle(0)
for g in gs: g.Draw("L same"); lr.AddEntry(g,g.GetTitle()+" (AUC %.3f)"%(bdt.auc(ss,sd) if g is gs[0] else bdt.auc(es,ed)),"l")
lr.Draw(); keep.extend(gs+[lr])
cv.SaveAs("dkstudy/bdt_inputs_and_score.png"); cv.SaveAs("dkstudy/bdt_inputs_and_score.pdf")
