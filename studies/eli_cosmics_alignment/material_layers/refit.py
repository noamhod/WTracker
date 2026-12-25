### RefitTrack_Fast of a script (run from its own project copy) with zero shifts, on every track of a pickle
import sys,os,runpy,glob,pickle,time,numpy as np
script,conf,pkl,nmax,out=sys.argv[1:6]; sys.argv=[script,"-conf",conf]+(["-beam","0"] if script.endswith("fitter.py") else ["-runname","x"])
sys.path.insert(0,os.getcwd()); g=runpy.run_path(script,run_name="x"); g["config"].init_config(conf,False); cfg=g["config"].Config().map
f=g["RefitTrack_Fast"]; f.__globals__["cfg"]=cfg; u=g["utils"]
if pkl.endswith("alltrks.pkl"): trks=[e["track"] for e in u.read_pickle_stream(open(pkl,"rb"))] 
else:
    trks=[t for e in u.read_pickle_stream(open(pkl,"rb")) for t in e.tracks]
trks=trks[:int(nmax)]; r=[];t0=time.time(); z=np.zeros(20); dm={d:i for i,d in enumerate(cfg["detectors"])}
for t in trks:
    c=np.array([[t.trkcls[d].xTnoGmm,t.trkcls[d].yTnoGmm,t.trkcls[d].zTnoGmm,u.clserr_x(t.trkcls[d]),u.clserr_y(t.trkcls[d])] for d in t.detectors])
    a=(t.detectors,c,z,z,z,[],dm)+((f.__globals__["track_layers"](t),) if "track_layers" in f.__globals__ else ())
    c2,nd,nll,ok=f(*a); r.append((c2,nd,nll,t.chisq))
r=np.array(r); np.save(out,r); q=np.abs(r[:,0]/r[:,3]-1)
print(f"{os.path.basename(os.getcwd())} {os.path.basename(script)} layers={cfg.get('fit_material_layers')} tracks={len(r)} {1e3*(time.time()-t0)/len(r):.1f} ms/track | refit chi2 vs the reco's: median rel diff {np.median(q):.1e}, 99% {np.percentile(q,99):.1e}")
