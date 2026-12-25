### MC (truth 5/5) vs Run943 vs Run940: the BDT inputs, the BDT score, and the end-to-end
### efficiency per 5-plane particle against the Run940 rate, for the BDT scanned and fixed cuts.
### run with DKCHI2=wide after bdt_on_mc.py
import sys,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N
import ROOT
A=np.load("dkstudy/mc/bdt_on_mc.npz"); Z=np.load("dkstudy/bdt_nobf_wide_scores.npz")
f5,_=N.VAR["V5 V2 + chi2/dof + nx,ny"]
X943=f5(*[x[A["unseen"]] for x in N.F[943]]); X940=f5(*N.F[940])
ok5=A["dg"]==5; Xmc=A["Xmc"][ok5]
### the core-tuned weights from reweight.py (per 5/5 track, and per 5-plane particle)
RW=np.load("dkstudy/mc/reweight.npz"); wmc=RW["wtrk"]; W5={tuple(k):x for k,x in zip(RW["all5"],RW["w5"])}
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
specs=[("d^{2}",0,40,80,True),("u_{x} [local #sigma]",-8,8,64,True),("u_{y} [local #sigma]",-8,8,64,True),
       ("z(#theta_{xz}) [#sigma]",-6,6,60,True),("z(#theta_{yz}) [#sigma]",-6,6,60,True),
       ("z(x_{0}) at the tracker [#sigma]",-8,8,64,True),("z(y_{0}) at the tracker [#sigma]",-4,4,40,False),
       ("#chi^{2}/dof",0,5,50,True)]
keep=[]
def h(nm,v,xt,lo,hi,nb,col,sty,w=None):
    o=ROOT.TH1D(nm,";"+xt+";fraction of tracks",nb,lo,hi); o.Sumw2()
    for j,x in enumerate(v): o.Fill(min(max(x,lo+1e-9),hi-1e-9),1. if(w is None) else w[j])
    o.Scale(1./max(o.Integral(),1)); o.SetLineColor(col); o.SetMarkerColor(col); o.SetLineWidth(2)
    if(sty): o.SetMarkerStyle(sty); o.SetMarkerSize(0.6)
    keep.append(o); return o
def trio(i,vs,vm,vd,xt,lo,hi,nb,lg):
    a=h(f"s{i}",vs,xt,lo,hi,nb,ROOT.kAzure+2,0); a.SetFillColorAlpha(ROOT.kAzure-9,0.6)
    b=h(f"m{i}",vm,xt,lo,hi,nb,ROOT.kBlack,0,wmc); b.SetLineStyle(1); b.SetLineWidth(2)
    c=h(f"d{i}",vd,xt,lo,hi,nb,ROOT.kRed+1,20)
    mx=max(a.GetMaximum(),b.GetMaximum(),c.GetMaximum())
    if(lg): a.SetMaximum(5*mx); a.SetMinimum(1e-5)
    else:   a.SetMaximum(1.35*mx); a.SetMinimum(0)
    a.Draw("hist"); b.Draw("hist same"); c.Draw("e1 same"); return a,b,c
cv=ROOT.TCanvas("c","c",2000,820); cv.Divide(5,2)
for i,(xt,lo,hi,nb,lg) in enumerate(specs):
    cv.cd(i+1); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(lg)
    a,b,c=trio(i,X943[:,i],Xmc[:,i],X940[:,i],xt,lo,hi,nb,lg)
    if(i==0):
        L=ROOT.TLegend(0.30,0.70,0.88,0.88); L.SetBorderSize(0); L.SetFillStyle(0)
        L.AddEntry(a,"Run943 (unseen by the BDT)","f"); L.AddEntry(b,"MC truth 5/5, core-tuned","l"); L.AddEntry(c,"Run940 dark","pe"); L.Draw(); keep.append(L)
### the score: 943 unseen and MC from the final model, 940 out-of-fold
cv.cd(9); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetLogy(1)
trio(9,A["s943"],A["smc"][ok5],Z["V5_d"],"BDT score",0,1,40,True)
### efficiency per 5-plane particle vs the Run940 rate
cv.cd(10); ROOT.gPad.SetTicks(1,1); ROOT.gPad.SetGrid()
ng940=3362; n940=len(N.T[940]); n5=int(A["n5"])
smc=A["smc"]; key=A["key"]; bf=A["bfmc"]; bf940=N.BF[940]; ss,sd=Z["V5_s"],Z["V5_d"]; c2=A["c2mc"]
### a particle counts once: found if ANY of its tracks passes
def eff(mask):
    k={(a,b) for a,b in key[mask&(key[:,0]>=0)]}; return sum(W5.get(q,0.) for q in k)/sum(W5.values())
fr=ROOT.gPad.DrawFrame(0,0,0.32,1.0,";efficiency per 5-plane particle (core-tuned MC);Run940 tracks / trigger"); keep.append(fr)
E=np.linspace(0.05,1,40); gr=[]
for withbf,col,lab in ((False,ROOT.kGreen+2,"BDT (#chi^{2} open)"),(True,ROOT.kRed+1,"BDT + butterfly")):
    x=[];y=[]
    for e in E:
        t=np.quantile(A["s943"],e); to=np.quantile(ss,e)
        x.append(eff((smc<=t)&(bf if withbf else True))); y.append(((sd<=to)&(bf940 if withbf else True)).mean()*n940/ng940)
    g=ROOT.TGraph(len(x),np.array(x),np.array(y)); g.SetLineColor(col); g.SetLineWidth(3); g.SetTitle(lab); g.Draw("L same"); gr.append(g)
c2w=(c2>=0.2)&(c2<=0.7)
c940=np.array([0.2<=t["c2"]<=0.7 for t in N.T[940]])
pts=[("base (#chi^{2} open)",eff(np.ones(len(smc),bool)),n940/ng940,24),("butterfly",eff(bf),bf940.mean()*n940/ng940,25),
     ("#chi^{2}/dof 0.2-0.7",eff(c2w),c940.mean()*n940/ng940,26),("#chi^{2}/dof 0.2-0.7 + butterfly (today)",eff(c2w&bf),(c940&bf940).mean()*n940/ng940,29)]
L=ROOT.TLegend(0.12,0.56,0.62,0.88); L.SetBorderSize(0); L.SetFillStyle(0); L.SetTextSize(0.035)
for g in gr: L.AddEntry(g,g.GetTitle(),"l")
for nm,x,y,ms in pts:
    p=ROOT.TGraph(1,np.array([x]),np.array([y])); p.SetMarkerStyle(ms); p.SetMarkerSize(2); p.Draw("P same"); L.AddEntry(p,nm,"p"); gr.append(p)
    print("%-40s eff %.3f   Run940 %.3f/trig"%(nm,x,y))
L.Draw(); keep+=gr+[L]
cv.SaveAs("dkstudy/mc/mc_vs_data.png"); cv.SaveAs("dkstudy/mc/mc_vs_data.pdf")
