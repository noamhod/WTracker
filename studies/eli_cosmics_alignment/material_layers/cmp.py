import sys,os,glob,pickle,numpy as np
S="/private/tmp/claude-501/s/118996329043/scratchpad/impl/"; sys.path.insert(0,S+"proj"); os.chdir(S+"proj")
from tracker_lib import objects,config,utils
def load(q,d):
    T={}
    for f in sorted(glob.glob(S+f"{q}/data/{d}/runs/run_*/tree_Run*_[0-9]*.pkl")):
        if "alltrks" in f: continue
        with open(f,"rb") as h:
            for e in utils.read_pickle_stream(h):
                for t in e.tracks: T[(e.trigger if hasattr(e,"trigger") else e.trg,tuple(t.detectors),tuple(round(t.trkcls[x].xmm,5) for x in t.detectors))]=t
    return T
for d in sys.argv[1:]:
    a,b=load("proj",d),load("proj_old",d); k=[x for x in a if x in b]
    dc=np.array([a[x].chi2ndof-b[x].chi2ndof for x in k]); dp=np.array([np.abs(np.array(a[x].params[:4])-np.array(b[x].params[:4])).max() for x in k])
    ca,cb=np.array([a[x].chi2ndof for x in a]),np.array([b[x].chi2ndof for x in b])
    print(f"{d}: tracks new {len(a)} old {len(b)} common {len(k)} | max |dchi2ndof| {np.abs(dc).max():.3g} max |dparam| {dp.max():.3g} | chi2ndof median new {np.median(ca):.3f} old {np.median(cb):.3f} | <3: new {np.sum(ca<3)} old {np.sum(cb<3)}")
