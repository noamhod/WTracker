import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
import sys,os,glob,pickle,time,numpy as np, importlib.machinery, importlib.util
P=LEGACY_ROOT; sys.path.insert(0,P); sys.path.insert(0,P+"/scripts"); os.chdir(P)
S="/private/tmp/claude-501/s/118996329043/scratchpad/impl/"; mode=sys.argv[1]
from tracker_lib import config,utils; config.init_config(S+mode+".txt",False); cfg=config.Config().map
from tracker_lib import mle_fit,fast_alignment,objects
def old(n):
    f=f"{P}/tracker_lib/{n}.py_BEFORE_MATLAYERS_10122026"; sp=importlib.util.spec_from_loader(n+"_old",importlib.machinery.SourceFileLoader(n+"_old",f)); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
mo=old("mle_fit"); fo=old("fast_alignment"); fo.mle_fit=mo
tr=[e["track"] for e in pickle.load(open(glob.glob("alignment/eli_cosmics_Dec2025_synced/HT100*iter6/*_nocuts_alltrks.pkl")[0],"rb"))]
assert len(tr)>1000
print("tracks",len(tr)); sub=tr[::int(sys.argv[2])]
def fit(m,t):
    c=[t.trkcls[d] for d in t.detectors]; p=np.array([[q.xTmm,q.yTmm,q.zTmm] for q in c]).T; e=np.array([[utils.clserr_x(q),utils.clserr_y(q),cfg["ezCls"]] for q in c]).T
    return m.fit_3d_mle(p,e,m.clusters_xX0(c))
det=[d for d in cfg["detectors"] if d not in ("ALPIDE_4","ALPIDE_9")]; dm={d:i for i,d in enumerate(det)}; rng=np.random.default_rng(0); N=len(det)
par=[rng.normal(0,.01,N),rng.normal(0,.01,N),rng.normal(0,1e-3,N),rng.normal(0,.05,N)]
sys.argv=["x","-conf",S+mode+".txt"]
def data(t,lay): 
    c=[t.trkcls[d] for d in t.detectors]; a=np.array([[q.xTnoGmm,q.yTnoGmm,q.zTnoGmm,utils.clserr_x(q),utils.clserr_y(q),mo.plane_xX0(q.y)] for q in c]); return (list(t.detectors),a,mle_fit.MSLayers(c) if lay else None)
if mode=="off":
    d1=d2=0; st=0
    for t in sub:
        a,b=fit(mo,t),fit(mle_fit,t); d1=max(d1,abs(a[2]-b[2]),abs(a[1]-b[1]),np.abs(a[6]-b[6]).max()); st=max(st,abs(b[2]/t.chisq-1))
        la,lb=mo.loo_track(t),mle_fit.loo_track(t); d2=max(d2,max(np.abs(np.array(la[k])-np.array(lb[k])).max() for k in la))
    print("off: fit (chi2,nll,params) old-new",d1,"| leave-one-out old-new",d2,"| new vs stored chi2 (relative)",st)
    A=[data(t,False) for t in tr]; o=fo.TrackBatch([x[:2] for x in A],dm).refit(*par); n=fast_alignment.TrackBatch(A,dm).refit(*par); print("off: fast alignment old-new",[float(np.abs(np.array(a)-np.array(b)).max()) for a,b in zip(o,n)])
else:
    t0=time.time(); L=[mle_fit.MSLayers([t.trkcls[d] for d in t.detectors]) for t in tr]; print("on: %.0f us per track to build the layers, mean number of layers %.1f"%(1e6*(time.time()-t0)/len(tr),np.mean([len(l.z) for l in L])))
    np.save(S+"C_on.npy",np.array([np.concatenate([np.ravel(m) for m in mle_fit.scattering_structure(np.array([t.trkcls[d].zTnoGmm for d in t.detectors]),l)]) for t,l in zip(tr,L)],dtype=object),allow_pickle=True)
    A=[data(t,True) for t in tr]; B=fast_alignment.TrackBatch(A,dm); t0=time.time(); r=B.refit(*par); print("fast alignment, one evaluation %.2fs"%(time.time()-t0))
    import copy
    P_={d:[p[dm[d]] for p in par] if d in dm else [0.]*4 for d in cfg["detectors"]}; m=[]
    for i in range(0,len(tr),37):
        D,a,l=A[i]; a=a.copy(); l=copy.copy(l); z0=a[0,2]
        l.z=l.z+np.array([P_[d][3] if d else 0. for d in l.det])-P_[D[0]][3]          ### layers move with their chips
        for q,d in enumerate(D): dx,dy,dt,dz=P_[d]; x,y=a[q,0],a[q,1]; a[q,0]=x*np.cos(dt)-y*np.sin(dt)+dx; a[q,1]=x*np.sin(dt)+y*np.cos(dt)+dy; a[q,2]+=dz
        p,_,_,nl,c,nd,ok=mle_fit.fit_line_3d_mle(a[:,0],a[:,1],a[:,2],a[:,3],a[:,4],0*a[:,0],fixtheta2=True,runsimplex=True,xX0=l); m.append((c/r[0][i]-1,nl-r[2][i]))
    print("on: per-track fit vs fast alignment, %d tracks: max relative chi2 %.1e, max |d(-2lnL)| %.1e"%(len(m),*np.abs(m).max(0)))
