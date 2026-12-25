### truth-level acceptance and efficiency of a Run943-like MC sample, stage by stage.
### a particle is IN ACCEPTANCE when it left a cluster on all 5 planes; a selected track FINDS it
### when all 5 of its clusters carry that particle's pid (5/5 truth match).
### usage: python dkstudy/mc/mceff.py FEAT.pkl TREE.root
import sys,pickle,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import evaluate
NDET = 5

### per event: pid -> set of planes it fired (background pids < 0 are dropped)
def truth(tree):
    import ROOT
    f = ROOT.TFile.Open(tree); t = f.Get("MyTree"); out = []
    for i in range(t.GetEntries()):
        t.GetEntry(i); m = {}
        for d,p in zip(t.t_det,t.t_pid):
            if(p>=0): m.setdefault(int(p),set()).add(int(d))
        out.append(m)
    return out

### (degree, best pid) of a track record
def match(t):
    cnt = {}
    for c in t["cl"].values():
        if(c[11]>=0): cnt[c[11]] = cnt.get(c[11],0)+1
    if(not cnt): return 0,-1
    b = max(cnt,key=cnt.get); return cnt[b],b

def stage(F,cuts,B):
    ### returns the selected tracks with their event index
    return [(E["trg"],t) for E in F["events"] for t in evaluate.select_event(E,cuts,B)]

def summarize(name,sel,TR,n5,keep=None):
    ### keep: optional per-track boolean mask on sel (e.g. a BDT cut)
    found = set(); n = 0; n5m = 0; n4m = 0
    for j,(i,t) in enumerate(sel):
        if(keep is not None and not keep[j]): continue
        n += 1; dg,p = match(t)
        if(dg==5): n5m += 1; found.add((i,p))
        if(dg>=4): n4m += 1
    eff = len(found)/n5 if n5 else float("nan")
    print(f"   {name:44s} tracks {n:7d}  eff(5/5 found) {100*eff:5.1f}%  purity 5/5 {100*n5m/max(n,1):5.1f}%  >=4/5 {100*n4m/max(n,1):5.1f}%")
    return eff,n,n5m

def acceptance(F,TR):
    ### only the events that survived into the records count; the tree entry IS the trigger number
    nL0 = n5 = nany = 0; hist = np.zeros(NDET+1,int)
    for E in F["events"]:
        m = TR[E["trg"]]
        for p,ds in m.items():
            nany += 1; hist[len(ds)] += 1
            if(0 in ds): nL0 += 1
            if(len(ds)==NDET): n5 += 1
    return nany,nL0,n5,hist
