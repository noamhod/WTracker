### chip surface z(u,v) as a polynomial of growing order, per chip. cross-validated over halves; same fit with a wrong (mirrored) surface as a control
from com import *
U,V=7.,15.
def terms(o): return [(a,b) for s in range(o+1) for a in range(s,-1,-1) for b in [s-a]]
def setup(order,kind="z"):
    tm=terms(order); PRE=[]
    for k,c,w in zip(T,C,W):
        z=k[:,hc["z"]]; X=np.c_[np.ones(len(z)),z-z[0]]; L=[]
        for v,e in ((k[:,hc["x"]],k[:,hc["ex"]]),(k[:,hc["y"]],k[:,hc["ey"]])):
            Vi=np.linalg.inv(np.diag(e**2)+th2*c); p=lsq(X,Vi,v); L.append((Vi-Vi@X@np.linalg.solve(X.T@Vi@X,X.T@Vi),v,p[1]))
        ch=k[:,1].astype(int); u=(k[:,hc["x"]]-CEN[ch,0])/U; v=(k[:,hc["y"]]-CEN[ch,1])/V; o=np.ones(len(k)); q=0*o
        zt=np.stack([u**a*v**b for a,b in tm],1)
        if kind=="z": Jx=np.c_[o,q,-V*v*1e-3,-L[0][2]*zt]; Jy=np.c_[q,o,U*u*1e-3,-L[1][2]*zt]
        else: Jx=np.c_[o,q,-V*v*1e-3,-abs(L[0][2])*zt]; Jy=np.c_[q,o,U*u*1e-3,-abs(L[1][2])*zt]   ### control: a shift that does not change sign with the slope is not a z surface
        PRE.append((ch,Jx,Jy,L[0][0],L[1][0],L[0][1],L[1][1]))
    return tm,PRE
def pri(tm): return np.r_[.1,.1,5.,[.1]*len(tm)]
def fit(PRE,sel,tm):
    m=3+len(tm); A=np.diag(np.tile(1/pri(tm)**2,10)); b=np.zeros(10*m)
    for i in np.where(sel)[0]:
        ch,Jx,Jy,Mx,My,x,y=PRE[i]; ix=(ch[:,None]*m+np.arange(m))
        for J,M,v in ((Jx,Mx,x),(Jy,My,y)):
            MJ=np.einsum("ij,ja->iaj",M,J) ### i, a, j
            K=np.einsum("ic,ij,jd->icjd",J,M,J)
            for r in range(len(ch)):
                for s in range(len(ch)): A[np.ix_(ix[r],ix[s])]+=K[r,:,s,:]
                b[ix[r]]-=J[r]*(M[r]@v)
    Ci=np.linalg.inv(A); return (Ci@b).reshape(10,m),np.sqrt(np.diag(Ci)).reshape(10,m),Ci
def chis(PRE,P):
    o=np.zeros(NT)
    for i,(ch,Jx,Jy,Mx,My,x,y) in enumerate(PRE):
        a=x+(Jx*P[ch]).sum(1); b=y+(Jy*P[ch]).sum(1); o[i]=a@Mx@a+b@My@b
    return o/(2*n-4)
def show(c,s=""):
    return s+" | ".join(f"{nm}: med {np.median(c[q]):.3f} <3 {100*np.mean(c[q]<3):.1f}%" for nm,q in (("s0",TY==0),("s1",TY==1),("cross5",(TY==2)&(n==5)),("cross6+",(TY==2)&(n>5)),("all",TY>=0)))
if __name__=="__main__":
    ev=np.arange(NT)%2==0; c0=CHI; print(show(c0,"now                  "))
    for kind,orders in (("z",(0,1,2,3,4,5)),("ctrl",(2,4))):
        for o in orders:
            tm,PRE=setup(o,kind); sel=c0<5
            for it in range(3): ### refine the selection with the corrected chi2
                out=np.zeros(NT); 
                for a in (ev,~ev): P_,_,_=fit(PRE,a&sel,tm); out[~a]=chis(PRE,P_)[~a]
                sel=out<5
            print(show(out,f"{kind} order {o} ({3+len(tm):2d}/chip) "),flush=True)
            if kind=="z": np.save(H+f"/cv{o}.npy",out); P_,E_,_=fit(PRE,sel,tm); np.savez(H+f"/P{o}.npz",P=P_,E=E_,tm=np.array(tm))
