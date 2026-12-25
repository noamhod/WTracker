### how far can the dark current be pushed? target: <= 0.001 Run940 tracks per good trigger, with a signal
### efficiency of ~10% per CORE particle crossing all 5 planes (truth, Run943-like two-population MC).
### the classifier is trained on TRUE signal (MC core particles, 5/5 truth match) against Run940 data, per HT,
### on the 6 raw track parameters (xD,yD,thx,thy,x0,y0: no calibration, nothing MC/data-sensitive like chi2).
### folds by trigger for Run940 and by event for the MC; Run943 is scored by the mean of the fold models.
### the working points are set by the MC signal efficiency, never by the Run940 counts.
### usage: python dkstudy/darkkill.py MCTAG   (MC feature files dkstudy/feat/<MCTAG>HT<H>_<run>.pkl)
import sys,json,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import bdt, table, evaluate, mceff, cutflow as CF
from scipy.stats import chi2 as CHI2
TAG = sys.argv[1] if(len(sys.argv)>1) else "MC943v3"
import os
HTS = tuple(int(h) for h in os.environ.get("DKHT","1000,1250,1500").split(","))
NFOLD = 5; fold = lambda g: np.asarray(g)%NFOLD
def raw6(T): return np.array([[t["rD"][0],t["rD"][1],t["thx"]*1e3,t["thy"]*1e3,t["r0"][0],t["r0"][1]] for t in T])
### Poisson 95% CL upper limit on a count
def ul95(n): return 0.5*CHI2.ppf(0.95,2*(n+1))
def pop_truth(tree):
    import ROOT
    f = ROOT.TFile.Open(tree); t = f.Get("MyTree"); P = {}
    for i in range(t.GetEntries()):
        t.GetEntry(i)
        for d,p,pp in zip(t.t_det,t.t_pid,t.t_pop):
            if(p<0): continue
            q = P.setdefault((i,int(p)),[int(pp),set()]); q[1].add(int(d))
    return P
def mc(H,P,run):
    F = pickle.load(open(f"dkstudy/feat/{TAG}HT{H}_{run}.pkl","rb"))
    sel = mceff.stage(F,CF.BASE,None); T = [t for _,t in sel]
    key = []; lab = []
    for i,t in sel:
        dg,p = mceff.match(t); q = P.get((i,p))
        key.append((i,p) if(dg==5) else None); lab.append(q[0] if(dg==5 and q is not None) else -1)
    evs = {E["trg"] for E in F["events"]}
    core5 = {k for k,q in P.items() if q[0]==0 and len(q[1])==5 and k[0] in evs}
    return dict(T=T,G=np.array([i for i,_ in sel]),key=key,lab=np.array(lab),core5=core5,
                c2=np.array([t["c2"] for t in T]),bf=np.array([evaluate.in_btrfly(t,CF.B943) for t in T]),ng=len(F["events"]))
def eff_core(D,m):
    f = {k for k,x,l in zip(D["key"],m,D["lab"]) if x and l==0}
    return len(f)/len(D["core5"])
### a core particle is found at cut t when its best eligible track scores <= t, so the sorted per-particle
### minima ARE the efficiency curve: the cut for a target efficiency is one of them
def cut_for(D,s,extra,target):
    best = {}
    for k,l,x,e in zip(D["key"],D["lab"],s,extra):
        if(l==0 and e): best[k] = min(best.get(k,9.),x)
    v = np.sort(np.array(list(best.values()))); n = len(D["core5"]); i = int(np.floor(target*n))-1
    if(i<0): return None,0.
    i = min(i,len(v)-1); return v[i],(i+1)/n

### the MC run number and its truth (per particle: population, planes fired)
def mc_truth(tag):
    cfgj = json.load(open(f"dkstudy/mc/gen_{tag}.json")); run = cfgj["run"]
    tree = cfgj["output"].replace("tree_RunX",f"tree_Run{run}").replace("/runs/","_misaligned_wbkg/runs/")
    return pop_truth(tree),run
### one HT: the three samples, their 6 raw inputs, and the scores (940 and MC out-of-fold, 943 fold mean)
def train(H,P,run):
    d0 = CF.sample(*CF.base_tracks(table.feats(f"HT{H}",940)),CF.B940); n0 = len(table.feats(f"HT{H}",940)["events"])
    F9 = table.feats(f"HT{H}c",943); d9 = CF.sample(*CF.base_tracks(F9),CF.B943); n9 = len(F9["events"])
    dm = mc(H,P,run)
    X0,X9,Xm = raw6(d0["T"]),raw6(d9["T"]),raw6(dm["T"])
    sig = dm["lab"]==0
    s0 = np.zeros(len(X0)); sm = np.zeros(len(Xm)); models = []
    for k in range(NFOLD):
        a,b = (fold(dm["G"])!=k)&sig, fold(d0["G"])!=k
        X = np.vstack([Xm[a],X0[b]]); y = np.r_[np.zeros(a.sum()),np.ones(b.sum())]
        mdl = bdt.model().fit(X,y,sample_weight=np.where(y==1,a.sum()/b.sum(),1.0)); models.append(mdl)
        s0[~b] = mdl.predict_proba(X0[~b])[:,1]; t = fold(dm["G"])==k; sm[t] = mdl.predict_proba(Xm[t])[:,1]
    s9 = np.mean([q.predict_proba(X9)[:,1] for q in models],axis=0)
    return dict(d0=d0,d9=d9,dm=dm,n0=n0,n9=n9,X0=X0,X9=X9,Xm=Xm,s0=s0,s9=s9,sm=sm,sig=sig,models=models)

if __name__=="__main__":
    P,run = mc_truth(TAG)
    RES = {}
    for H in HTS:
        D = train(H,P,run)
        d0,d9,dm,n0,n9,X0,s0,s9,sm,sig = (D[k] for k in ("d0","d9","dm","n0","n9","X0","s0","s9","sm","sig"))
        print(f"\n=== HT{H}: MC core 5/5 tracks {sig.sum()}, Run940 {len(X0)} tracks / {n0} trig, AUC(core vs 940) {bdt.auc(sm[sig],s0):.3f}")
        print(f"    baseline: core eff {100*eff_core(dm,np.ones(len(sm),bool)):.1f}%   Run940 {len(X0)/n0:.3f}/trig")
        print("    %-26s %-8s | %-30s | %-26s | %s"%("selection","core eff","Run940: count  /trig  (95% UL)","Run943/trig: data  MC+940","MC broad kept"))
        rows = []
        for bf in (False,True):
            for target in (0.30,0.20,0.15,0.10,0.075,0.05):
                ### the loosest BDT cut whose core efficiency (with chi2<3, butterfly if asked) is <= target
                ext = (dm["c2"]<3)&(dm["bf"] if bf else True)
                t,e = cut_for(dm,sm,ext,target)
                if(t is None): continue
                m0 = (s0<=t)&(d0["c2"]<3)&(d0["bf"] if bf else True); c0 = int(m0.sum())
                m9 = (s9<=t)&(d9["c2"]<3)&(d9["bf"] if bf else True)
                mb = (sm<=t)&(dm["c2"]<3)&(dm["bf"] if bf else True)
                br = mb[dm["lab"]>=1].mean() if((dm["lab"]>=1).any()) else float("nan")
                ### closure: the MC (core + broad + fakes) per event plus the Run940 dark rate should be Run943
                pm = mb.sum()/dm["ng"]+c0/n0
                nm = f"BDT{' + butterfly' if bf else ''} + chi2<3"
                print("    %-26s %5.1f%%   | %5d  %8.4f  (%7.4f)       | %8.2f   %8.2f      | %5.1f%%"%(nm,100*e,c0,c0/n0,ul95(c0)/n0,m9.sum()/n9,pm,100*br))
                rows.append((bf,target,e,c0,c0/n0,ul95(c0)/n0,m9.sum()/n9,pm))
        RES[H] = dict(rows=rows,s0=s0,sm=sm,sig=sig,key=dm["key"],lab=dm["lab"],c2m=dm["c2"],bfm=dm["bf"],c20=d0["c2"],bf0=d0["bf"],n0=n0,ncore=len(dm["core5"]))
    pickle.dump(RES,open(f"dkstudy/darkkill_{TAG}.pkl","wb"))
