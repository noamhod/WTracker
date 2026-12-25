### the user's recipe (chi2/dof<3, leave-one-out) with the layers of the CODE (C_on.npy), hits as they are
import sys; sys.argv=["x","none"]
import opt; from opt import *
CC=np.load("/private/tmp/claude-501/s/118996329043/scratchpad/impl/C_on.npy",allow_pickle=True); new=[CC[i].reshape(2,n[i],n[i]) for i in range(NT)]; old=[np.stack([c,c]) for c in C]
def run2(XY,err,th):
    c=np.zeros(NT); R=np.zeros((off[-1],4))
    for i,k in enumerate(T):
        s_=slice(off[i],off[i+1]); z=k[:,hc["z"]]; X=np.c_[np.ones(len(z)),z-z[0]]
        for a in (0,1):
            e=err(k,a); Vi=np.linalg.inv(np.diag(e**2)+th*USE[i][a]); M=Vi-Vi@X@np.linalg.solve(X.T@Vi@X,X.T@Vi); v=XY[s_][:,a]; Mv=M@v; c[i]+=v@Mv; D=np.diag(M); R[s_,a]=Mv/D; R[s_,2+a]=Mv/np.sqrt(D)
    return c/(2*n-4),R
opt.run=run2; e5=const(.005,.005); USE=old; rep("NOW",rawXY,cur,th2); rep("5 um, map as now, p1100",rawXY,e5,th2); USE=new
for p in (1800,2100,2400,2700,3000): rep(f"5 um, all layers, p{p}",rawXY,e5,th2*(1100/p)**2,p==2400)
rep("proper err, all layers, p2400",rawXY,cur,th2*(1100/2400)**2)
