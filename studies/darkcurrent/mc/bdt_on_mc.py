### the wide-chi2 V5 BDT applied to the Run943-like MC: true end-to-end efficiency per particle.
### one final model on ALL the training data; its cut values come from the 943 tracks it never saw
### (the 120k outside the 40k training subsample), so "x% of Run943 kept" is unbiased.
### the Run940 numbers are the out-of-fold ones (every 940 track was used in training).
### usage: DKCHI2=wide python dkstudy/mc/bdt_on_mc.py FEAT.pkl TREE.root
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N, bdt, mceff, evaluate, table
assert N.WIDE, "run with DKCHI2=wide"
f5,_ = N.VAR["V5 V2 + chi2/dof + nx,ny"]
def X5(F): return f5(*F)
Xs,Xd = X5([x[N.sub] for x in N.F[943]]), X5(N.F[940])
X = np.vstack([Xs,Xd]); y = np.r_[np.zeros(len(Xs)),np.ones(len(Xd))]; wt = np.where(y==1,len(Xs)/len(Xd),1.0)
mdl = bdt.model().fit(X,y,sample_weight=wt)
unseen = np.setdiff1d(np.arange(len(N.T[943])),N.sub)
s943 = mdl.predict_proba(X5([x[unseen] for x in N.F[943]]))[:,1]
Z = np.load("dkstudy/bdt_nobf_wide_scores.npz"); ss_oof,sd_oof = Z["V5_s"],Z["V5_d"]
bf943 = N.BF[943][unseen]; bf940 = N.BF[940]

### the MC, through exactly the same base selection, with its truth
M = pickle.load(open(sys.argv[1],"rb")); TR = mceff.truth(sys.argv[2])
nany,nL0,n5,_ = mceff.acceptance(M,TR)
sel = mceff.stage(M,N.base,None); Tm = [t for _,t in sel]
smc = mdl.predict_proba(X5(N.feats_from(*N.raw(Tm))))[:,1]
B943 = table.butterfly(943,N.cfg)
bfmc = np.array([evaluate.in_btrfly(t,B943) for t in Tm])
dg = np.array([mceff.match(t)[0] for t in Tm])
ng943 = len(table.feats("HT1250",943)["events"]); ng940 = len(table.feats("HT1250",940)["events"]); ngmc = len(M["events"])
n943 = len(N.T[943]); n940 = len(N.T[940])
print(f"MC: {n5} particles on all 5 planes ({100*n5/nL0:.1f}% of those on ALPIDE_0), {len(Tm)} base tracks, {len(Tm)/ngmc:.2f}/trig;  data 943 {n943/ng943:.2f}/trig")
print("%-34s | %-26s | %-14s | %-34s"%("selection on top of base (chi2 open)","Run943 tracks/trig (kept)","Run940 /trig","MC: kept   eff per 5-plane particle"))
def line(nm,k943,k940,kmc):
    found = {(i,mceff.match(t)[1]) for (i,t),k in zip(sel,kmc) if k and mceff.match(t)[0]==5}
    print("%-34s | %6.2f  (%5.1f%%)           | %5.3f (%5.1f%%) | %5.1f%%   %5.1f%%  (purity 5/5 %5.1f%%)"%(
        nm,k943.mean()*n943/ng943,100*k943.mean(),k940.mean()*n940/ng940,100*k940.mean(),
        100*kmc.mean(),100*len(found)/n5,100*(dg[kmc]==5).mean()))
one = lambda a: np.ones(len(a),bool)
line("none",one(s943),one(sd_oof),one(smc))
line("butterfly",bf943,bf940,bfmc)
c2w = lambda T: np.array([0.2<=t["c2"]<=0.7 for t in T])
line("chi2/dof 0.2-0.7",c2w([N.T[943][i] for i in unseen]),c2w(N.T[940]),c2w(Tm))
line("chi2/dof 0.2-0.7 + butterfly",c2w([N.T[943][i] for i in unseen])&bf943,c2w(N.T[940])&bf940,c2w(Tm)&bfmc)
for E in (0.90,0.80,0.70,0.60,0.50):
    t = np.quantile(s943,E); to = np.quantile(ss_oof,E)
    line(f"BDT @ {100*E:.0f}% of Run943",s943<=t,sd_oof<=to,smc<=t)
for E in (0.90,0.80,0.70):
    t = np.quantile(s943,E); to = np.quantile(ss_oof,E)
    line(f"BDT @ {100*E:.0f}% + butterfly",(s943<=t)&bf943,(sd_oof<=to)&bf940,(smc<=t)&bfmc)
### per MC track: its features, and the particle it finds (event, pid; -1 unless 5/5)
Xmc = X5(N.feats_from(*N.raw(Tm)))
key = np.array([(i,mceff.match(t)[1]) if(mceff.match(t)[0]==5) else (-1,-1) for i,t in sel])
c2mc = np.array([t["c2"] for t in Tm])
np.savez("dkstudy/mc/bdt_on_mc.npz",smc=smc,dg=dg,bfmc=bfmc,s943=s943,bf943=bf943,unseen=unseen,Xmc=Xmc,key=key,c2mc=c2mc,n5=n5,ngmc=ngmc)
