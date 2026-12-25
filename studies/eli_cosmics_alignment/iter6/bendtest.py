### attack the bend: rival models, a shared 2-number bend, flat-chip simulation, and a fit-free look. constant 5 um errors (user's floor), theta2 as in config
from com import *
E5=.005; U,V=7.,15.
A=np.concatenate(T); CH=A[:,1].astype(int); off=np.r_[0,np.cumsum(n)]; hit=np.repeat(np.arange(NT),n); ST=(CH>4).astype(int); SG=np.where(ST==0,1.,-1.)
u=(A[:,3]-CEN[CH,0])/U; v=(A[:,4]-CEN[CH,1])/V
ML=[]; B_=[]
for i,k in enumerate(T):
    z=k[:,5]; X=np.c_[np.ones(len(z)),z-z[0]]; Vi=np.linalg.inv(E5**2*np.eye(len(z))+th2*C[i]); G=np.linalg.solve(X.T@Vi@X,X.T@Vi); ML.append(Vi-Vi@X@G); B_.append(G[1])
def slopes(XY): return np.concatenate([np.outer(np.ones(n[i]),B_[i]@XY[off[i]:off[i+1]]) for i in range(NT)])
def cols(name,m):
    ### list of (jx, jy, param index within the block, block size, prior)
    o=np.ones(len(A)); q=0*o; mx,my=m[:,0],m[:,1]; zs=lambda f: (-mx*f,-my*f)
    if name=="flat": L=[(o,q,.1),(q,o,.1),(-V*v*1e-3,U*u*1e-3,5.),(*zs(o),.1),(*zs(u),.1),(*zs(v),.1)]
    if name=="bow":  L=[(*zs(u*u),.1),(*zs(v*v),.1)]
    if name=="bowv": L=[(*zs(v*v),.1)]
    if name=="quad": L=[(*zs(u*u),.1),(*zs(v*v),.1),(*zs(u*v),.1)]
    if name=="pitch":L=[(u,q,1e-3*U),(q,v,1e-3*V)]
    if name=="inplane": L=[(f,q,.1) for f in (u*u,u*v,v*v)]+[(q,f,.1) for f in (u*u,u*v,v*v)]
    if name=="angle": L=[(mx*(mx**2+my**2),my*(mx**2+my**2),.2)]
    if name=="shared": return [(-mx*SG*f,-my*SG*f,np.full(len(A),j),2,.1) for j,f in enumerate((u*u,v*v))]
    if name=="sharednoflip": return [(-mx*f,-my*f,np.full(len(A),j),2,.1) for j,f in enumerate((u*u,v*v))]
    return [(a,b,CH*len(L)+j,10*len(L),p) for j,(a,b,p) in enumerate(L)]
def design(names,m):
    L=[];o=0;P=[]
    for nm in names:
        c=cols(nm,m); s=c[0][3]
        for a,b,ix,_,p in c: L.append((a,b,ix+o)); 
        pr=np.zeros(s); 
        for a,b,ix,_,p in c: pr[np.unique(ix)]=p
        P.append(pr); o+=s
    IX=np.stack([c[2] for c in L],1); return np.stack([c[0] for c in L],1),np.stack([c[1] for c in L],1),IX,np.concatenate(P)
def fit(XY,D,sel):
    Jx,Jy,IX,pr=D; N=len(pr); H_=np.diag(1/pr**2); b=np.zeros(N)
    for i in np.where(sel)[0]:
        s=slice(off[i],off[i+1]); M=ML[i]; ix=IX[s]; un,inv=np.unique(ix,return_inverse=True); inv=inv.reshape(ix.shape)
        for J,a in ((Jx[s],0),(Jy[s],1)):
            G=np.zeros((ix.shape[0],len(un))); np.add.at(G,(np.arange(ix.shape[0])[:,None],inv),J); MG=M@G; H_[np.ix_(un,un)]+=G.T@MG; b[un]-=MG.T@XY[s][:,a]
    Ci=np.linalg.inv(H_); return Ci@b,np.sqrt(np.diag(Ci))
def corr(XY,D,p): Jx,Jy,IX,_=D; return XY+np.c_[(Jx*p[IX]).sum(1),(Jy*p[IX]).sum(1)]
def chi(XY): return np.array([np.einsum("ia,ij,ja->",XY[off[i]:off[i+1]],ML[i],XY[off[i]:off[i+1]]) for i in range(NT)])/(2*n-4)
def cv(XY,names,nit=2):
    D=design(names,slopes(XY)); c=chi(XY); ev=np.arange(NT)%2==0
    for _ in range(nit):
        sel=c<5; out=XY.copy()
        for a in (ev,~ev): p,_e=fit(XY,D,a&sel); out=np.where((~a)[hit][:,None],corr(XY,D,p),out)
        c=chi(out)
    return out,c,D,sel
XY0=A[:,[3,4]]
if __name__=="__main__":
    def pr(nm,c): print(f"{nm:44s} cross5 med {np.median(c[(TY==2)&(n==5)]):.3f} cross6+ {np.median(c[(TY==2)&(n>5)]):.3f} single {np.median(c[TY<2]):.3f} | <3: cross {100*np.mean(c[TY==2]<3):.1f}% single {100*np.mean(c[TY<2]<3):.1f}%",flush=True)
    pr("as is (5 um)",chi(XY0))
    for nm,x in (("flat chips, all rigid freedom (6/chip)",[]),("+ pixel-pitch scale (2/chip)",["pitch"]),("+ in-plane distortion (6/chip)",["inplane"]),("+ angle-dependent shift (1/chip)",["angle"]),("+ all three rivals (9/chip)",["pitch","inplane","angle"]),
                 ("+ bow shared by all chips (2 numbers)",["shared"]),("+ same, but WITHOUT the flip of stave 1",["sharednoflip"]),("+ bow per chip (2/chip)",["bow"]),("+ bow and twist per chip (3/chip)",["quad"]),("+ rivals + shared bow",["pitch","inplane","angle","shared"])):
        out,c,D,sel=cv(XY0,["flat"]+x); pr(nm,c)
        if nm.startswith("flat"): np.save(H+"/flatXY.npy",out)
        if "shared" in x or "sharednoflip" in x: p,e=fit(XY0,D,c<5); print("      end-to-centre sag: short side %.0f+-%.0f um, long side %.0f+-%.0f um"%(1e3*p[-2],1e3*e[-2],1e3*p[-1],1e3*e[-1]))
