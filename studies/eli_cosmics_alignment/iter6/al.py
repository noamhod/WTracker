### is misalignment left? linearised global fit of all 10 chips with all tracks (single+cross), more and more freedom per chip, cross-validated
from com import *
NAM=["dx","dy","rot","dz","tu","tv","cuu","cvv","cuv"]; NP=9
PRI=np.array([.1,.1,5e-3,.1,2e-2,2e-2,2e-3,1e-3,1e-3]) ### wide gaussian priors, only to fix the weak modes
def jac(k,mx,my):
    ch=k[:,1].astype(int); u=k[:,hc["x"]]-CEN[ch,0]; v=k[:,hc["y"]]-CEN[ch,1]; o=np.ones(len(k)); q=0*o
    zt=np.c_[o,u,v,u*u,v*v,u*v]
    return ch,np.c_[o,q,-v,-mx*zt],np.c_[q,o,u,-my*zt]
PRE=[]
for k,c in zip(T,C):
    z=k[:,hc["z"]]; X=np.c_[np.ones(len(z)),z-z[0]]; r=[]
    L=[]
    for v,e in ((k[:,hc["x"]],k[:,hc["ex"]]),(k[:,hc["y"]],k[:,hc["ey"]])):
        Vi=np.linalg.inv(np.diag(e**2)+th2*c); p=lsq(X,Vi,v); L.append((Vi-Vi@X@np.linalg.solve(X.T@Vi@X,X.T@Vi),v,p[1]))
    ch,Jx,Jy=jac(k,L[0][2],L[1][2]); PRE.append((ch,Jx,Jy,L[0][0],L[1][0],L[0][1],L[1][1]))
def fit(sel,use):
    m=len(use); A=np.diag(np.tile(1/PRI[use]**2,10)); b=np.zeros(10*m)
    for i in np.where(sel)[0]:
        ch,Jx,Jy,Mx,My,x,y=PRE[i]; ix=(ch[:,None]*m+np.arange(m)).ravel()
        for J,M,v in ((Jx,Mx,x),(Jy,My,y)):
            G=np.zeros((len(ch),10*m)); 
            for r in range(len(ch)): G[r,ch[r]*m:(ch[r]+1)*m]=J[r,use]
            A+=G.T@M@G; b-=G.T@M@v
    Ci=np.linalg.inv(A); p=Ci@b; P=np.zeros((10,NP)); E=np.zeros((10,NP)); P[:,use]=p.reshape(10,m); E[:,use]=np.sqrt(np.diag(Ci)).reshape(10,m); return P,E
def chis(P):
    o=np.zeros(NT)
    for i,(ch,Jx,Jy,Mx,My,x,y) in enumerate(PRE):
        a=x+(Jx*P[ch]).sum(1); b=y+(Jy*P[ch]).sum(1); o[i]=a@Mx@a+b@My@b
    return o/(2*n-4)
def show(c,s=""):
    return s+" | ".join(f"{nm}: med {np.median(c[q]):.3f} <1 {100*np.mean(c[q]<1):.1f}% <3 {100*np.mean(c[q]<3):.1f}%" for nm,q in (("s0",TY==0),("s1",TY==1),("cross5",(TY==2)&(n==5)),("cross6+",(TY==2)&(n>5))))
if __name__=="__main__":
    c0=chis(np.zeros((10,NP))); print("check vs stored",np.max(np.abs(c0-CHI)/CHI)); print(show(c0,"now           "))
    ev=np.arange(NT)%2==0
    for cut in (3,10):
        for nm,use in (("dx,dy,rot,dz",[0,1,2,3]),("+tilts",[0,1,2,3,4,5]),("+bending",list(range(9)))):
            out=np.zeros(NT)
            for a in (ev,~ev): P_,_=fit(a&(c0<cut),use); out[~a]=chis(P_)[~a]
            print(show(out,f"chi2<{cut:2d} {nm:13s}"),flush=True)
    P_,E_=fit(c0<3,list(range(9)))
    print("full fit, chi2<3: um, um, mrad, um, mrad, mrad, then bending as um at the chip edge (u=7mm, v=15mm, corner)")
    S_=np.array([1e3,1e3,1e3,1e3,1e3,1e3,1e3*49,1e3*225,1e3*105])
    print("chip "+" ".join(f"{q:>13s}" for q in NAM))
    for i in range(10): print(f"{i:4d} "+" ".join(f"{a:+6.1f}+-{b:4.1f}" for a,b in zip(P_[i]*S_,E_[i]*S_)))
    np.save(H+"/P9.npy",P_)
