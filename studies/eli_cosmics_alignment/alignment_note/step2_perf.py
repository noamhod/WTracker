from step2_common import *
from spectrum import Spectrum,track_cos,theta_scale
### chi2/dof, leave-one-out residuals and pulls of the final tracks (end of step 2), for 5 populations, and what a simulation of the
### same track geometries expects: momentum spectrum of sea-level muons, the material of the fit, true cluster error 4/5/6 um.
### the fit always assumes 5 um and the scattering of PFIT (2.2 GeV since 15 Dec), as the reco
### 13 Dec: momenta at the detector under the 2 m concrete ceiling, at the angle of each track (spectrum.py); before: open-sky vertical spectrum
T=load(FIN["all"]); N=len(T)
SPC=Spectrum(); COS=[]
trk=[]; hit=[]; G=[]
for it,t in enumerate(T):
    ds,X,L=hits(t); COS.append(track_cos(X)); CC,M=weights(X,L); n=len(X); st=[stave(q) for q in ds]; c2=chi2dof(X,M)
    trk.append((n,int(len(set(st))==2),st[0],c2)); G.append((X[:,2],L,CC,M))
    rx,ry,vx,vy=mle_fit.loo_residuals(X[:,0],X[:,1],X[:,2],[SIG]*n,[SIG]*n,L,TH2)
    tx,ty=np.polyfit(X[:,2],X[:,0],1)[0],np.polyfit(X[:,2],X[:,1],1)[0]
    for i,q in enumerate(ds): hit.append((it,int(q[7:]),int(i in (0,n-1)),rx[i],ry[i],rx[i]/np.sqrt(SIG**2+vx[i]),ry[i]/np.sqrt(SIG**2+vy[i]),X[i,0],X[i,1],X[i,2],tx,ty))
trk=np.array(trk); hit=np.array(hit); print(N,"tracks",len(hit),"hits",flush=True)
def sim(sig,f,seed):
    r=np.random.default_rng(seed); s=theta_scale(SPC.draw(r,COS),PFIT); ot=[]; oh=[]
    for it,((z,L,CC,M),q) in enumerate(zip(G,s)):
        n=len(z); h=[np.linalg.cholesky(np.eye(n)*sig**2+TH2*(f*q)**2*C)@r.normal(size=n) for C in CC]
        ot.append((h[0]@M[0]@h[0]+h[1]@M[1]@h[1])/(2*n-4)); rx,ry,vx,vy=mle_fit.loo_residuals(h[0],h[1],z,[SIG]*n,[SIG]*n,L,TH2)
        oh.append(np.column_stack([rx,ry,rx/np.sqrt(SIG**2+vx),ry/np.sqrt(SIG**2+vy)]))
    return np.array(ot),np.vstack(oh)
SIM={}
for sig in (.004,.0045,.005,.0055,.006):
    for f in ((1.,1.5) if sig==.005 else (1.,)):
        c=[];h=[]
        for rep in range(3): a,b=sim(sig,f,100*rep+int(sig*1e4)+int(10*f)); c.append(a); h.append(b)
        SIM[(sig,f)]=(np.array(c),np.array(h)); print("simulated",sig,f,flush=True)
np.savez(S+"/perf_step2.npz",trk=trk,hit=hit,**{f"simc_{int(k[0]*1e4)}_{int(k[1]*10)}":v[0] for k,v in SIM.items()},**{f"simh_{int(k[0]*1e4)}_{int(k[1]*10)}":v[1] for k,v in SIM.items()})
