from step2_common import *
### is the extra spread of inclined tracks (it grows with |ty|) a fixed property of the place where the track crosses the chip (the chip
### surface is not where it is assumed: tilts, a shape) or random from hit to hit? fit per chip dx, dy, rotation and a map of z in cells
### (nu x nv over the chip) with HALF of the tracks (chi2/dof<5), then look at the OTHER half: a fixed shape improves it, a random one cannot.
### mode "cells NU NV": z constant in NU x NV cells; mode "poly D": z = polynomial of degree D in u,v (scaled to +-1 over the chip)
MODE=sys.argv[1]; NC=10
if MODE=="cells": NU,NV=int(sys.argv[2]),int(sys.argv[3]); TERMS=None; NZ=NU*NV
else: DEG=int(sys.argv[2]); TERMS=[(a,b) for d in range(DEG+1) for a in range(d,-1,-1) for b in [d-a]]; NZ=len(TERMS); NU=NV=0
NP=3+NZ
T=load(FIN["all"]); w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
G=[]
for t in T:
    ds,X,L=hits(t); CC,M=weights(X,L); G.append((np.array([int(q[7:]) for q in ds]),X,L,M,np.polyfit(X[:,2],X[:,0],1)[0],np.polyfit(X[:,2],X[:,1],1)[0],int(len({stave(q) for q in ds})==2),chi2dof(X,M)))
if os.environ.get("ZSIM"):
    ### closure: replace every hit by a perfectly aligned, FLAT detector: the fitted line + 5 um + the scattering of a sea-level muon spectrum
    p_=np.geomspace(.01,200,4000); l_=np.log10(p_); mu_=.00253*1e4*p_**-(.2455+1.288*l_-.2555*l_**2+.0209*l_**3)*(p_>.15); bm_=p_/np.sqrt(p_**2+.10566**2)
    cd_=np.cumsum(mu_*np.gradient(p_)); cd_/=cd_[-1]; rng=np.random.default_rng(int(os.environ["ZSIM"])); b0_=2.4/np.sqrt(2.4**2+.10566**2); H=[]
    for g in G:
        c,X,L,M,tx,ty,cr,_=g; CC,_m=weights(X,L); f=(2.4*b0_/(p_*bm_))[min(np.searchsorted(cd_,rng.random()),len(p_)-1)]; Y=X.copy(); n=len(X)
        for k,t_ in ((0,tx),(1,ty)): Y[:,k]=np.polyval(np.polyfit(X[:,2],X[:,k],1),X[:,2])+np.linalg.cholesky(np.eye(n)*SIG**2+TH2*f**2*CC[k])@rng.normal(size=n)
        H.append((c,Y,L,M,tx,ty,cr,chi2dof(Y,M)))
    G=H; print("SIMULATED flat, perfectly aligned detector")
XX=np.vstack([g[1] for g in G]); CH=np.concatenate([g[0] for g in G])
LO=np.array([XX[CH==k,:2].min(0) for k in range(NC)]); HI=np.array([XX[CH==k,:2].max(0) for k in range(NC)]); C0=(LO+HI)/2; Z0=np.array([XX[CH==k,2].mean() for k in range(NC)])
def design(g):
    c,X,L,M,tx,ty=g[:6]; n=len(c); u=X[:,0]-C0[c,0]; v=X[:,1]-C0[c,1]
    Dx=np.zeros((n,NP*NC)); Dy=np.zeros((n,NP*NC))
    for i in range(n):
        o=NP*c[i]; Dx[i,o:o+3]=[1,0,-v[i]]; Dy[i,o:o+3]=[0,1,u[i]]; b=zbasis(c[i],X[i,0],X[i,1]); Dx[i,o+3:o+3+NZ]=-tx*b; Dy[i,o+3:o+3+NZ]=-ty*b
    return Dx,Dy
def zbasis(k,x,y):
    if TERMS is None:
        b=np.zeros(NZ); iu=min(max(int((x-LO[k,0])/(HI[k,0]-LO[k,0])*NU),0),NU-1); iv=min(max(int((y-LO[k,1])/(HI[k,1]-LO[k,1])*NV),0),NV-1); b[iu*NV+iv]=1; return b
    a=2*(x-C0[k,0])/(HI[k,0]-LO[k,0]); e=2*(y-C0[k,1])/(HI[k,1]-LO[k,1]); return np.array([a**i*e**j for i,j in TERMS])
DES=[design(g) for g in G]
### cell centres, to express the weak modes
if TERMS is None: cu=np.array([[LO[k,0]+(HI[k,0]-LO[k,0])*(a+.5)/NU-C0[k,0] for a in range(NU) for b in range(NV)] for k in range(NC)]); cv=np.array([[LO[k,1]+(HI[k,1]-LO[k,1])*(b+.5)/NV-C0[k,1] for a in range(NU) for b in range(NV)] for k in range(NC)])
else: cu=cv=None
def weak():
    ### priors (width s) on: shear x, shear y, stretch of all chips; the reference chip ALPIDE_4: dx, dy, rotation, mean z, its tilts
    rows=[]; ze=Z0-Z0.mean()
    for j in (0,1):
        g=np.zeros(NP*NC); g[j::NP]=ze/(ze@ze); rows.append(g)
    g=np.zeros(NP*NC)
    for k in range(NC): g[NP*k+3:NP*k+3+NZ]=ze[k]/(ze@ze)*(np.ones(NZ)/NZ if TERMS is None else np.eye(NZ)[0])
    rows.append(g)
    o=NP*4
    for j in range(3): g=np.zeros(NP*NC); g[o+j]=1; rows.append(g)
    FX=[np.ones(NZ)/NZ,cu[4]/(cu[4]@cu[4]) if NU>1 else None,cv[4]/(cv[4]@cv[4]) if NV>1 else None] if TERMS is None else [np.eye(NZ)[i] for i in range(min(3,NZ))]
    for f in FX:
        if f is None: continue
        g=np.zeros(NP*NC); g[o+3:o+3+NZ]=f; rows.append(g)
    R=np.array(rows); return R.T@R/1e-5**2
PR=weak()
def accumulate(idx):
    N=np.zeros((NP*NC,NP*NC)); b=np.zeros(NP*NC)
    for i in idx:
        g=G[i]; Dx,Dy=DES[i]; X,M=g[1],g[3]; N+=Dx.T@M[0]@Dx+Dy.T@M[1]@Dy; b+=Dx.T@M[0]@X[:,0]+Dy.T@M[1]@X[:,1]
    return N,b
def look(idx,p,nm):
    o=[];c2=[]
    for i in idx:
        g=G[i]; Dx,Dy=DES[i]; c,X,L,M,tx,ty,cr,_=g; Y=X.copy(); Y[:,0]+=Dx@p; Y[:,1]+=Dy@p; n=len(Y); c2.append((cr,chi2dof(Y,M)))
        rx,ry,vx,vy=mle_fit.loo_residuals(Y[:,0],Y[:,1],Y[:,2],[SIG]*n,[SIG]*n,L,TH2)
        for k in range(n): o.append((cr,int(k in (0,n-1)),rx[k],ry[k],ty,c2[-1][1]))
    o=np.array(o); c2=np.array(c2); s=[]
    for cr in (0,1):
        q=o[(o[:,0]==cr)&(o[:,5]<5)]; s.append(f"{'cross' if cr else 'single'}: median chi2/dof {np.median(c2[c2[:,0]==cr,1]):.2f}; y width inner/outer {w(q[q[:,1]==0,3])*1e3:.2f}/{w(q[q[:,1]==1,3])*1e3:.2f}, at |ty|>0.3 {w(q[(q[:,1]==0)&(abs(q[:,4])>.3),3])*1e3:.2f}/{w(q[(q[:,1]==1)&(abs(q[:,4])>.3),3])*1e3:.2f}; x {w(q[q[:,1]==0,2])*1e3:.2f}/{w(q[q[:,1]==1,2])*1e3:.2f}")
    print(f"  {nm:34s} "+" | ".join(s),flush=True)
good=np.array([g[7]<5 for g in G]); ev=np.where(good&(np.arange(len(G))%2==0))[0]; od=np.where(np.arange(len(G))%2==1)[0]
print(f"z map {sys.argv[1:]} per chip, {NP*NC} parameters; fit on {len(ev)} tracks (even, chi2/dof<5), look at the {len(od)} odd tracks (no cut)")
N,b=accumulate(ev); p=-np.linalg.solve(N+PR,b); err=np.sqrt(np.diag(np.linalg.inv(N+PR)))
look(od,np.zeros(NP*NC),"odd tracks, as they are"); look(od,p,"odd tracks, map of the even ones")
N2,b2=accumulate(np.where(good&(np.arange(len(G))%2==1))[0]); p2=-np.linalg.solve(N2+PR,b2)
Z1=np.array([p[NP*k+3:NP*k+3+NZ] for k in range(NC)]); Z2=np.array([p2[NP*k+3:NP*k+3+NZ] for k in range(NC)]); E1=np.array([err[NP*k+3:NP*k+3+NZ] for k in range(NC)])
### remove each chip's plane (mean and tilts) to look at the shape alone
def shape(Zk,k):
    if TERMS is not None: return Zk[3:]
    A_=np.column_stack([np.ones(NZ)]+([cu[k]] if NU>1 else [])+([cv[k]] if NV>1 else [])); return Zk-A_@np.linalg.lstsq(A_,Zk,rcond=None)[0]
S1=np.array([shape(Z1[k],k) for k in range(NC)]); S2=np.array([shape(Z2[k],k) for k in range(NC)])
print("z maps of the two halves: correlation of all cells %.2f; of the shapes (plane of each chip removed) %.2f; rms of the shapes %.1f / %.1f um, typical cell error %.1f um"%(np.corrcoef(Z1.ravel(),Z2.ravel())[0,1],np.corrcoef(S1.ravel(),S2.ravel())[0,1],S1.std()*1e3,S2.std()*1e3,np.median(E1)*1e3))
for k in range(NC): print(f"ALPIDE_{k} z map (even half, um; rows = x cells, columns = y cells):",np.round(Z1[k].reshape(NU,NV)*1e3,0).astype(int).tolist() if TERMS is None else dict(zip([f"u{i}v{j}" for i,j in TERMS],np.round(Z1[k]*1e3,1).tolist())))
pickle.dump({"mode":sys.argv[1:],"TERMS":TERMS,"NU":NU,"NV":NV,"LO":LO,"HI":HI,"C0":C0,"p_even":p,"p_odd":p2,"err":err},open(S+f"/zmap_{'_'.join(sys.argv[1:])}{'_sim' if os.environ.get('ZSIM') else ''}.pkl","wb"))

if os.environ.get("ZXY"):
    ### the same fit with the x measurements alone and with the y measurements alone (all tracks with chi2/dof<5): two independent views of z
    def acc(ax):
        N=np.zeros((NP*NC,NP*NC)); b=np.zeros(NP*NC)
        for i in np.where(good)[0]:
            g=G[i]; D=DES[i][ax]; X,M=g[1],g[3]; N+=D.T@M[ax]@D; b+=D.T@M[ax]@X[:,ax]
        return N,b
    out=[]
    for ax in (0,1):
        N,b=acc(ax); Nr=N+PR+np.eye(NP*NC)*1e-6*np.trace(N)/(NP*NC); q=-np.linalg.solve(Nr,b); e=np.sqrt(np.diag(np.linalg.inv(Nr))); out.append((q,e))
    idx=[i for i,t in enumerate(TERMS) if sum(t)>=2]
    for k in range(NC):
        print(f"ALPIDE_{k} shape terms [um at the chip edge] from x alone | from y alone:","  ".join(f"{'u%dv%d'%TERMS[i]} {out[0][0][NP*k+3+i]*1e3:+6.1f}+-{out[0][1][NP*k+3+i]*1e3:4.1f} | {out[1][0][NP*k+3+i]*1e3:+6.1f}+-{out[1][1][NP*k+3+i]*1e3:4.1f}" for i in idx))
    a=np.array([[out[0][0][NP*k+3+i] for i in idx] for k in range(NC)]).ravel(); bq=np.array([[out[1][0][NP*k+3+i] for i in idx] for k in range(NC)]).ravel()
    print("correlation of the shape terms, x alone vs y alone: %.2f"%np.corrcoef(a,bq)[0,1])
