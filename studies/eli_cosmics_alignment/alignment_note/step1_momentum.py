from step1_common import *
from step1_refit import fit
import json
### step 1 with 1.1 GeV instead of 2.4 GeV in the fit: the single-stave tracks of the final reconstruction, the window of iteration 4
### (chi2/dof<2, computed with each momentum), the same cost, priors and starts as step 1. the fit gives the corrections on top of the
### final constants; the difference of the two fits is the effect of the momentum
### 13 Dec: also 2.2 and 2.0 GeV (median momentum at the detector under the concrete ceiling)
### 15 Dec: the final single-stave tracks of the 2.2 GeV round (FINS of step1_common); 2.2 GeV is now the one used, 2.4/2.0/1.1 the alternatives
set_constants(FINAL); TR=[data(t) for t in load(FINS)]; SIG=0.005
def c2(tr,th2):
    d,c,L=tr; z=c[:,2]; n=len(z); A_=np.column_stack([np.ones(n),z-z[0]]); s=0.
    for C,h in zip(mle_fit.scattering_structure(z,L),(c[:,0],c[:,1])):
        V=np.linalg.inv(np.eye(n)*SIG**2+th2*C); M=V-V@A_@np.linalg.solve(A_.T@V@A_,A_.T@V); s+=h@M@h
    return s/(2*n-4)
TH24=float(np.exp(mle_fit.highland_log_theta_sq(2400.)))
OUT={}
for pk,pm in (("2.2",2200.),("2.4",2400.),("2.0",2000.),("1.1",1100.)):
    cfg["fit_theta2_pMeV"]=pm; th2=float(np.exp(mle_fit.highland_log_theta_sq(pm)))
    assert abs(fast_alignment.TrackBatch(TR[:5],{}).theta2/th2-1)<1e-9
    C2=np.array([c2(tr,th2) for tr in TR])
    for st in (0,1):
        sel=[tr for tr,c in zip(TR,C2) if c<2 and all(d in CH[st] for d in tr[0])]
        al,z,pp,e,n,cov,_=fit(sel,st,starts=1); x,y,t,dz=pp.reshape(4,4)
        OUT[f"{pk}|{st}"]=dict(chips=al,n=len(sel),starts=int(n),dx=(x*1e3).tolist(),dy=(y*1e3).tolist(),rot=(t*1e3).tolist(),dz=(dz*1e3).tolist(),e=(e*1e3).tolist())
        print(f"p={pk} stave {st}: {len(sel)} tracks, {n}/2 starts agree; dx {np.round(x*1e3,2)} dy {np.round(y*1e3,2)} dz {np.round(dz*1e3,2)} um rot {np.round(t*1e3,3)} mrad",flush=True)
for st,pk in [(st,pk) for st in (0,1) for pk in ("2.4","2.0","1.1")]:
    a,b=OUT[f"2.2|{st}"],OUT[f"{pk}|{st}"]
    print(f"stave {st}: {pk} minus 2.2, largest |change| dx {max(abs(np.subtract(b['dx'],a['dx']))):.2f} dy {max(abs(np.subtract(b['dy'],a['dy']))):.2f} dz {max(abs(np.subtract(b['dz'],a['dz']))):.2f} um rot {max(abs(np.subtract(b['rot'],a['rot']))):.3f} mrad")
json.dump(OUT,open(S+"/numbers_momentum_step1.json","w"),indent=1)
