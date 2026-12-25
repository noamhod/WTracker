import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
import sys,os,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
from tracker_lib import config, mle_fit
H=os.path.dirname(os.path.abspath(__file__)); config.init_config(H+"/conf.txt",False); cfg=config.Config().map
d=np.load(H+"/nocuts.npz"); h,t=d["hits"],d["trks"]; hc={n:i for i,n in enumerate(d["hitcols"])}
n=t[:,3].astype(int); CHI=t[:,4]; RUN=t[:,1].astype(int); off=np.r_[0,np.cumsum(n)]
T=[h[a:b] for a,b in zip(off[:-1],off[1:])]; NT=len(T)
T=[k[np.argsort(k[:,hc["z"]],kind="stable")] for k in T]
STV=[k[:,2].astype(int) for k in T]; TY=np.array([2 if len(set(s))==2 else s[0] for s in STV])
th2=float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"])))
W=[mle_fit.scattering_weights([mle_fit.plane_xX0(r) for r in k[:,hc["py"]]]) for k in T]
CEN=np.array([cfg["rdetectors"][q][:2] for q in cfg["detectors"]],float); CEN[5:]+=[0.793968,0.028609]
def Cg(z,w):
    A=np.tril(z[:,None]-z[None,:],-1)*np.sqrt(w)[None,:]; return A@A.T
C=[Cg(k[:,hc["z"]],w) for k,w in zip(T,W)]
def lsq(X,Vi,v): return np.linalg.solve(X.T@Vi@X,X.T@Vi@v)
def chi2(k,C_,th,ex,ey):
    z=k[:,hc["z"]]; X=np.c_[np.ones(len(z)),z-z[0]]; s=0; out=[]
    for v,e in ((k[:,hc["x"]],ex),(k[:,hc["y"]],ey)):
        Vi=np.linalg.inv(np.diag(e**2)+th*C_); r=v-X@lsq(X,Vi,v); out.append(r@Vi@r)
    return out
def rw(v): v=np.asarray(v); return 1.4826*np.median(np.abs(v-np.median(v)))
