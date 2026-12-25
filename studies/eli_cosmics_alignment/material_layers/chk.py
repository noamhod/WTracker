### runs the fitter as it is, then: page chi2 vs the reco's, and the recovery of an injected move
import sys,os,runpy,numpy as np
sys.argv=["scripts/stave_alignment_fitter.py"]+sys.argv[1:]
sys.path.insert(0,os.getcwd()); g=runpy.run_path("scripts/stave_alignment_fitter.py",run_name="x")
d=[];dl=[]
for r in g["cross"]:
    st=g["mr_state"](r,np.zeros(6)); t=r["trk"]; d.append(st[4]/t.chi2ndof-1)
    ### the reco's line at the hits
    x0,mx,y0,my=t.params[:4]
    z=r["H"][:,2]+g["cfg"]["zGlobalOffset"]
    dl.append(max(np.abs((x0+mx*z-g["cfg"]["xGlobalOffset"])-st[1]).max(),np.abs((y0+my*z-g["cfg"]["yGlobalOffset"])-st[2]).max()))
print("CHK page chi2 vs reco chi2ndof: max rel diff %.2e"%np.abs(d).max(), " line vs reco line at the hits: max %.4f um"%(1e3*max(dl)))
q=np.array([0.030,-0.020,0.050,2e-4,-3e-4,5e-4]) ### inject: the hits moved by the INVERSE of q, so the fit should find q on top of p
from copy import deepcopy
R=g["config"].stave_rotation(*q[3:]); rr=[]
for r in g["cross"]:
    r2=dict(r); X=r["H"].copy(); m=r["mov"]; X[m]=(R.T@(X[m]-g["P"]-q[:3]).T).T+g["P"]; r2["H"]=X; rr.append(r2)
p2,_,_=g["fit"](rr,quiet=True); exp=g["compose"](q,g["p"]) 
print("CHK injected+found   ",np.round(exp*1e3,3)); print("CHK fitted           ",np.round(p2*1e3,3))
q=[np.abs(np.array(g["mr_state"](r,np.zeros(6))[5]).T-np.array([g["mle_fit"].loo_track(r["trk"])[d] for d in r["dets"]])).max() for r in g["cross"]]
print("CHK leave-one-out of the pages vs mle_fit.loo_track: max diff %.2e mm"%max(q))
