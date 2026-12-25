### is the bend real: the quadratic coefficients per chip from independent data (x only, y only, slope signs, single-stave only, cross only, run groups)
from poly import *
import poly
tm,PRE=setup(2); out=np.load(H+"/cv2.npy"); good=out<5; iq=[3+tm.index(q) for q in ((2,0),(0,2),(1,1))]
Z=np.zeros((1,1))
def only(ax): return [(c,Jx,Jy,Mx*(ax=="x"),My*(ax=="y"),x,y) for c,Jx,Jy,Mx,My,x,y in PRE]
sx=np.array([np.polyfit(k[:,hc["z"]],k[:,hc["x"]],1)[0] for k in T]); sy=np.array([np.polyfit(k[:,hc["z"]],k[:,hc["y"]],1)[0] for k in T])
S={"all":(PRE,good),"x only":(only("x"),good),"y only":(only("y"),good),"my>0":(PRE,good&(sy>0)),"my<0":(PRE,good&(sy<0)),"mx>0":(PRE,good&(sx>0)),"mx<0":(PRE,good&(sx<0)),
   "single only":(PRE,good&(TY<2)),"cross only":(PRE,good&(TY==2)),"run53-56":(PRE,good&(RUN<57)),"run57-59":(PRE,good&(RUN>=57))}
R={}
for nm,(Q,s) in S.items():
    P_,E_,_=fit(Q,s,tm); R[nm]=(1e3*P_[:,iq],1e3*E_[:,iq]); a,e=R[nm]
    print(f"{nm:12s} N {s.sum():5d}  uu "+" ".join(f"{v:+4.0f}" for v in a[:,0])+"  vv "+" ".join(f"{v:+4.0f}" for v in a[:,1])+"  uv "+" ".join(f"{v:+4.0f}" for v in a[:,2])+f"   typ err {np.median(e[:,0]):.0f} {np.median(e[:,1]):.0f} {np.median(e[:,2]):.0f}",flush=True)
def cmp(a,b):
    for j,q in enumerate(("uu","vv","uv")):
        x,y=R[a][0][:,j],R[b][0][:,j]; s=np.hypot(R[a][1][:,j],R[b][1][:,j]); print(f"   {a} vs {b}, {q}: corr {np.corrcoef(x,y)[0,1]:+.2f}, rms diff {np.std(x-y):.0f} um, chi2/10 {np.mean(((x-y)/s)**2):.1f}")
for a,b in (("x only","y only"),("my>0","my<0"),("mx>0","mx<0"),("single only","cross only"),("run53-56","run57-59")): cmp(a,b)
print("slopes rms x,y: single",sx[TY<2].std(),sy[TY<2].std()," cross",sx[TY==2].std(),sy[TY==2].std())
