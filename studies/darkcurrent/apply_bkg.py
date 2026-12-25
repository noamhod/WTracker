### the HT1500 dark-kill BDT (MC core truth vs Run940, darkkill.py, MC v4) applied to the beam-background runs
### (beam on, no foil). they were never seen in training, so they are scored by the mean of the 5 fold models,
### like Run943. butterfly = Run943's (identical to the one in the bkg config). rates per GOOD trigger.
### usage: python dkstudy/apply_bkg.py [RUN ...]
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import darkkill as DK, table, cutflow as CF
RUNS = [int(r) for r in sys.argv[1:]] or [934,936,937,938,939]
H = 1500; DK.TAG = "MC943v4"
P,run = DK.mc_truth(DK.TAG); D = DK.train(H,P,run)
dm = D["dm"]; models = D["models"]
TGT = (0.20,0.15,0.10,0.05)
CUT = {e:DK.cut_for(dm,D["sm"],dm["c2"]<3,e)[0] for e in TGT}
def score(X): return np.mean([m.predict_proba(X)[:,1] for m in models],axis=0)
S = {"Run940 (dark, OOF)":dict(s=D["s0"],c2=D["d0"]["c2"],bf=D["d0"]["bf"],ng=D["n0"]),
     "Run943 (signal)":dict(s=D["s9"],c2=D["d9"]["c2"],bf=D["d9"]["bf"],ng=D["n9"])}
pool = dict(s=[],c2=[],bf=[],ng=0)
for r in RUNS:
    F = table.feats(f"BKG{H}",r); T,G = CF.base_tracks(F)
    d = dict(s=score(DK.raw6(T)) if T else np.zeros(0),c2=np.array([t["c2"] for t in T]),
             bf=np.array([CF.evaluate.in_btrfly(t,CF.B943) for t in T],bool),ng=len(F["events"]))
    d["nall"],d["ncls"] = F["nall"],np.mean([np.mean([E["ncls"][q] for q in E["ncls"]]) for E in F["events"]])
    S[f"Run{r} (beam bkg)"] = d
    for k in ("s","c2","bf"): pool[k].append(d[k])
    pool["ng"] += d["ng"]
S["Runs 934-939 pooled"] = dict(s=np.concatenate(pool["s"]),c2=np.concatenate(pool["c2"]),bf=np.concatenate(pool["bf"]),ng=pool["ng"])
print(f"HT{H}, BDT cuts set by the MC core efficiency (with chi2/dof<3): "+"  ".join(f"{100*e:.0f}% -> score<={c:.4f}" for e,c in CUT.items()))
for nm,d in S.items():
    extra = f"  ({d['nall']} triggers, {d['ncls']:.1f} clusters/plane)" if("nall" in d) else ""
    print(f"\n{nm}: {d['ng']} good triggers{extra}")
    print("   %-34s %8s %10s %11s"%("selection","tracks","/trigger","95% UL"))
    rows = [("baseline (chi2 open, no butterfly)",np.ones(len(d["s"]),bool)),("chi2/dof < 3",d["c2"]<3)]
    for e,c in CUT.items(): rows.append((f"BDT @ {100*e:.0f}% core eff + chi2<3",(d["s"]<=c)&(d["c2"]<3)))
    for e,c in CUT.items(): rows.append((f"   ... + butterfly",(d["s"]<=c)&(d["c2"]<3)&d["bf"]))
    for lab,m in rows:
        n = int(m.sum()); print("   %-34s %8d %10.4f %11.4f"%(lab,n,n/d["ng"],DK.ul95(n)/d["ng"]))
### the MC core efficiency curve: per core particle its best eligible (chi2<3) track score, sorted
best = {}
for k,l,s,e in zip(dm["key"],dm["lab"],D["sm"],dm["c2"]<3):
    if(l==0 and e): best[k] = min(best.get(k,9.),s)
EFF = dict(v=np.sort(np.array(list(best.values()))),ncore=len(dm["core5"]))
pickle.dump({k:{q:v for q,v in d.items()} for k,d in S.items()}|{"cuts":CUT,"effcurve":EFF},open("dkstudy/apply_bkg.pkl","wb"))
