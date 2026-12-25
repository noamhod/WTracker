### MC vs Run943: occupancy, track rate and the reconstructed phase space, plus the truth chain
### usage: python dkstudy/mc/compare_mc.py FEAT.pkl TREE.root
import sys,pickle,numpy as np
sys.path.append('dkstudy/mc'); sys.path.append('dkstudy'); sys.path.append('.')
import mceff,table,compare,evaluate
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
B943=table.butterfly(943,cfg)
W=dict(c2min=-1,c2max=1e30,maxcls=4,btrfly=False)
M=pickle.load(open(sys.argv[1],"rb")); TR=mceff.truth(sys.argv[2])
NM=["xD","yD","thx","thy","x0","y0","c2"]
def ps(T):
    A=np.array([[t["rD"][0],t["rD"][1],t["thx"]*1e3,t["thy"]*1e3,t["r0"][0],t["r0"][1],t["c2"]] for t in T])
    return np.median(A,0),0.5*(np.percentile(A,84,0)-np.percentile(A,16,0))
for nm,F in (("MC",M),("943",table.feats("HT1250",943))):
    T=compare.tracks(F,W,None); md,w=ps(T); bf=np.mean([evaluate.in_btrfly(t,B943) for t in T])
    nc=np.array([[e["ncls"][d] for d in sorted(e["ncls"])] for e in F["events"]]).mean(1)
    print(f"{nm:4s} ncls/plane mean {nc.mean():6.1f} p10/50/90 {np.percentile(nc,[10,50,90]).round(0)}  tracks/trig {len(T)/len(F['events']):6.2f}  butterfly keeps {bf:.3f}")
    print("     median "+"  ".join(f"{a}={b:7.2f}" for a,b in zip(NM,md))); print("     width  "+"  ".join(f"{a}={b:7.2f}" for a,b in zip(NM,w)))
nany,nL0,n5,h=mceff.acceptance(M,TR)
print(f"\nparticles with >=1 cluster {nany}, on ALPIDE_0 {nL0}, on all 5 planes {n5}  (planes fired: {h.tolist()})")
print(f"   acceptance 5/5 given ALPIDE_0: {100*n5/nL0:.1f}%")
for nm,c in (("ok fit, no cuts",dict(c2min=-1,c2max=1e30,maxcls=99,geo=False,tunnel=False,shared=False,btrfly=False)),
             ("+maxcls<=4, geo",dict(c2min=-1,c2max=1e30,maxcls=4,tunnel=False,shared=False,btrfly=False)),
             ("+tunnel, shared (= base, chi2 open)",W),
             ("base + chi2/dof 0.2-0.7",dict(W,c2min=0.2,c2max=0.7)),
             ("base + butterfly",dict(W,btrfly=True)),
             ("base + chi2/dof 0.2-0.7 + butterfly",dict(W,c2min=0.2,c2max=0.7,btrfly=True))):
    mceff.summarize(nm,mceff.stage(M,c,B943),TR,n5)
