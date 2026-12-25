from step1_common import *
from types import SimpleNamespace as NS
from scipy.stats import gaussian_kde
from spectrum import Spectrum,track_cos,theta_scale
### 13 Dec: simulated momenta at the detector under the 2 m concrete ceiling, at the angle of each track (spectrum.py)
### the single-stave tracks of the last reco of step 1 (HT100, at least 9 pairs, no chi2 cut) with the constants of every iteration: chi2; and with the final ones the leave-one-out residuals and pulls,
### and what a simulation with the momentum spectrum of sea-level muons expects for the same track geometries. 5 um errors, all the material, 2.4 GeV
### 15 Dec: the single-stave tracks of the final reco of the 2.2 GeV round (after all three steps), hits recomputed with every set of constants
D=load(FINS); PFIT=cfg["fit_theta2_pMeV"]/1e3; th2=float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"])))   ### exact pattern: *iter3_nocuts* also matches the step-2 reco iter4_iter3
st=np.array([cfg["det2stvchp"][t.detectors[0]][0] for t in D]); E=np.full(5,.005)
mode=lambda c:(lambda x,s:x[gaussian_kde(np.r_[s,-s],bw_method=.10/np.r_[s,-s].std())(x).argmax()])(np.linspace(.02,2.5,400),c[c<6])
w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
C={}; geo=[]; R=[]; COS=[]
for k in (-1,0,1,2,3,4,"F"):
    set_constants(FINAL if k=="F" else ("1",k)); c2=[]
    for it,t in enumerate(D):
        ds=sorted(t.detectors,key=lambda q:cfg["rdetectors"][q][2]); c=[]
        for q in ds:
            kl=t.trkcls[q]; r=utils.undo_global_offsets(utils.transform_to_real_space([kl.xmm,kl.ymm,0.],q),q); c.append(NS(det=q,xTnoGmm=r[0],yTnoGmm=r[1],zTnoGmm=r[2]))
        x,y,z=np.array([[q.xTnoGmm,q.yTnoGmm,q.zTnoGmm] for q in c]).T; L=mle_fit.MSLayers(c); CC=mle_fit.scattering_structure(z,L); X=np.column_stack([np.ones(5),z-z[0]]); s=0; M=[]
        for v,Cx in ((x,CC[0]),(y,CC[1])): V=np.linalg.inv(np.diag(E**2)+th2*Cx); m=V-V@X@np.linalg.solve(X.T@V@X,X.T@V); s+=v@m@v; M.append(m)
        c2.append(s/6)
        if k=="F" and it<400: assert abs(s/6-t.chi2ndof)<2e-3*max(1,s/6),(s/6,t.chi2ndof)
        if k==4:
            geo.append((CC,M)); COS.append(track_cos(np.column_stack([x,y,z]))); rx,ry,vx,vy=mle_fit.loo_residuals(x,y,z,E,E,L,th2)
            for i,q in enumerate(ds): R.append((it,int(q[7:]),s/6,rx[i],ry[i],rx[i]/np.sqrt(E[0]**2+vx[i]),ry[i]/np.sqrt(E[0]**2+vy[i])))
    C[k]=np.array(c2); print("constants of iteration",k,"(F = final, after step 3)"," median chi2/dof stave 0 %.2f stave 1 %.2f | below 3: %.3f %.3f"%(*[np.median(C[k][st==s]) for s in (0,1)],*[np.mean(C[k][st==s]<3) for s in (0,1)]),flush=True)
set_constants(("1",4)); R=np.array(R); c=C[4]
for nm,m in (("stave 0",st==0),("stave 1",st==1),("both",st>=0)): print(f"{nm}: {m.sum()} tracks, peak {mode(c[m]):.2f} median {np.median(c[m]):.2f} mean {c[m].mean():.1f} >3 {100*np.mean(c[m]>3):.1f}% >10 {100*np.mean(c[m]>10):.1f}%")
for cut in (3,):
    r=R[R[:,2]<cut]; g=lambda k,ch,s=1:[round(w(r[r[:,1]==q,k])*s,2) for q in ch]
    for nm,ch in (("stave 0",range(5)),("stave 1",range(5,10))): print(nm,"LOO residual x",g(3,ch,1e3),"y",g(4,ch,1e3),"um | pull x",g(5,ch),"y",g(6,ch)); print("      median LOO residual um: x",[round(np.median(r[r[:,1]==q,3])*1e3,2) for q in ch],"y",[round(np.median(r[r[:,1]==q,4])*1e3,2) for q in ch])
### simulation
SPC=Spectrum(); rng=np.random.default_rng(7); print("median p %.2f GeV"%SPC.numbers(COS)["median"]); o=[]
for f in (1.,1.5):
    o=[]
    for rep in range(4):
        s=theta_scale(SPC.draw(rng,COS),PFIT)
        for (CC,M),q in zip(geo,s): o.append(sum((lambda v:v@M[a]@v)(np.linalg.cholesky(np.diag(E**2)+th2*(f*q)**2*CC[a])@rng.normal(size=5)) for a in (0,1))/6)
    o=np.array(o); print(f"simulation, scattering x{f}: peak {mode(o[:len(D)]):.2f} (4 samples: {[round(mode(a),2) for a in np.split(o,4)]}) median {np.median(o):.2f} >3 {100*np.mean(o>3):.1f}% >10 {100*np.mean(o>10):.1f}%",flush=True)
    if f==1.: np.savez(S+"/perf.npz",stave=st,R=R,sim=o,**{f"c{k}":v for k,v in C.items()})
