### are the run's track clusters sitting on positions that fire in many triggers (noisy pixels)?
### build, per plane, how many good triggers have a cluster centred on each pixel (all clusters,
### not just track ones), then look up every track cluster's 3x3 neighbourhood in that map.
import sys,glob,pickle,collections,math
sys.path.append('dkstudy'); sys.path.append('.')
from tracker_lib import config
config.Config(sys.argv[1]); cfg=config.Config().map
from tracker_lib import utils
import evaluate,table
run=int(sys.argv[2]); var=sys.argv[3]
rundir=f'data/e320_dkstudy/{var}/runs/run_{run:07d}'
bad=set(int(t) for t in pickle.load(open(f'{rundir}/beam_quality/tree_Run{run}_BadTriggers.pkl','rb')))
dets=cfg["detectors"]; B=table.butterfly(run,cfg)
occ={d:collections.Counter() for d in dets}
trk=[]; ngood=0
for fn in sorted(glob.glob(f'{rundir}/tree_Run{run}_[0-9].pkl')):
    with open(fn,'rb') as f:
        for ev in utils.read_pickle_stream(f):
            if(int(ev.trigger) in bad): continue
            ngood+=1
            for d in dets:
                ### a pixel counts once per trigger even if two clusters land there
                seen=set((int(round(c.x)),int(round(c.y))) for c in ev.clusters.get(d,[]))
                for p in seen: occ[d][p]+=1
            for t in ev.tracks:
                if(not t.success): continue
                rec={"c2":t.chi2ndof,"maxcls":t.maxcls,"trg":int(ev.trigger),
                     "cl":{d:(t.trkcls[d].CID,t.trkcls[d].x,t.trkcls[d].y) for d in t.detectors}}
                rec["final"]=(t.maxcls<=4 and 0.2<=t.chi2ndof<=0.7 and evaluate.in_btrfly(rec,B))
                trk.append(rec)
def nb(d,x,y):
    ix,iy=int(round(x)),int(round(y))
    return sum(occ[d][(ix+a,iy+b)] for a in (-1,0,1) for b in (-1,0,1))
pickle.dump({"occ":occ,"trk":trk,"ngood":ngood},open(f'dkstudy/feat/noisy_{var}_{run}.pkl','wb'))
print(f"run {run}: {ngood} good triggers, {len(trk)} fitted tracks, {sum(r['final'] for r in trk)} final")
for d in dets:
    tot=sum(occ[d].values()); top=occ[d].most_common(5)
    print(f"   {d}: {tot/ngood:6.2f} cluster-pixels/trigger   hottest pixels (x,y):triggers  "+"  ".join(f"({p[0]},{p[1]}):{n}" for p,n in top))
for lbl,sel in (("all fitted",lambda r:True),("final (chi2,maxcls,butterfly)",lambda r:r["final"])):
    T=[r for r in trk if sel(r)]
    for d in dets:
        f=[nb(d,c[1],c[2])/ngood for r in T for dd,c in r["cl"].items() if dd==d]
        f.sort()
        q=lambda p: f[min(len(f)-1,int(p*len(f)))]
        print(f"   [{lbl:28s}] {d}: fraction of triggers firing within +/-1 px of the track cluster: "
              f"median {q(.5):.4f}  q90 {q(.9):.4f}  q99 {q(.99):.4f}  max {f[-1]:.4f}   (N={len(f)})")
