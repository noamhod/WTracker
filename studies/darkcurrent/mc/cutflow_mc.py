### the signal efficiency cut flow per MC core particle, stage by stage: each stage's efficiency is quoted both
### w.r.t. the previous stage (the "step") and w.r.t. all core particles crossing the 5 planes (cumulative).
### a particle is "found" at a stage if a track matched to it on all 5 planes survives that stage.
### usage: python dkstudy/mc/cutflow_mc.py TAG:RUN:HT [TAG:RUN:HT ...]   (feature file dkstudy/feat/<TAG>_<RUN>.pkl)
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import mceff, cutflow as CF, darkkill as DK
STAGES = [("fitted track (Hough seeding + fit)",dict(c2min=-1,c2max=1e30,maxcls=99,geo=False,tunnel=False,shared=False,btrfly=False)),
          ("+ max cluster size <= 4",dict(c2min=-1,c2max=1e30,maxcls=4,geo=False,tunnel=False,shared=False,btrfly=False)),
          ("+ geometry",dict(c2min=-1,c2max=1e30,maxcls=4,geo=True,tunnel=False,shared=False,btrfly=False)),
          ("+ best track per tunnel",dict(c2min=-1,c2max=1e30,maxcls=4,geo=True,tunnel=True,shared=False,btrfly=False)),
          ("+ shared-cluster removal = BASELINE",dict(CF.BASE))]
OUT = {}
for spec in sys.argv[1:]:
    tag,run,ht = spec.split(":")
    tree = f"data/e320_dkstudy/{tag.split('HT')[0] if 'HT' in tag else tag}_misaligned_wbkg/runs/tree_Run{run}.root"
    F = pickle.load(open(f"dkstudy/feat/{tag}_{run}.pkl","rb")); P = DK.pop_truth(tree); evs = {E["trg"] for E in F["events"]}
    core = {k:q for k,q in P.items() if q[0]==0 and k[0] in evs}
    n0 = sum(1 for q in core.values() if 0 in q[1]); n5 = sum(1 for q in core.values() if len(q[1])==5)
    print(f"\n{tag} (HT{ht}): core particles hitting ALPIDE_0 {n0}, crossing all 5 planes {n5} ({100*n5/n0:.1f}% of those on ALPIDE_0)")
    print("   %-38s %10s %10s %12s"%("stage","found","step","cumulative"))
    prev = n5; rows = []
    for nm,cuts in STAGES:
        sel = mceff.stage(F,cuts,None)
        f = set()
        for i,t in sel:
            dg,p = mceff.match(t)
            if(dg==5 and (i,p) in core and len(core[(i,p)][1])==5): f.add((i,p))
        pur = np.mean([mceff.match(t)[0]==5 for _,t in sel]) if sel else 0
        print("   %-38s %10d %9.1f%% %11.1f%%   (5/5-matched tracks %.1f%%)"%(nm,len(f),100*len(f)/prev,100*len(f)/n5,100*pur))
        rows.append((nm,len(f),len(f)/prev,len(f)/n5,pur)); prev = len(f)
    OUT[spec] = dict(n0=n0,n5=n5,rows=rows)
pickle.dump(OUT,open("dkstudy/mc/cutflow_mc.pkl","wb"))
