from step1_common import *
### a tilt common to the five chips of a stave: does step 1 see it? -2lnL change for +-2.5 mrad, hits of the iteration-4 samples, V fixed
th2=float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"])))
for st in (0,1):
    T=[data(t) for t in load(IN[(4,st)])]; yc=27.4 if st==0 else 0.; G=[]
    for d,c,L in T:
        CC=mle_fit.scattering_structure(c[:,2],L); G.append((c[:,:3],[np.linalg.inv(np.eye(5)*25e-6+th2*q) for q in CC]))
    def chi(ax,a,one=None):
        s=0
        for c,V in G:
            z=c[:,2]+a*((c[:,0]) if ax=="y" else (c[:,1]-yc))*(1. if one is None else (np.arange(5)==one)); X=np.column_stack([np.ones(5),z-z[0]])
            for k in (0,1): v=c[:,k]; W=V[k]; s+=v@W@v-(X.T@W@v)@np.linalg.solve(X.T@W@X,X.T@W@v)
        return s
    f0=chi("y",0.)
    for ax in ("x","y"): print("stave",st,"tilt about",ax,"2.5 mrad: all chips",[round(chi(ax,s*2.5e-3)-f0,3) for s in (1,-1)],"middle chip only",[round(chi(ax,s*2.5e-3,2)-f0,1) for s in (1,-1)],"best common tilt",end=" ")or print()
