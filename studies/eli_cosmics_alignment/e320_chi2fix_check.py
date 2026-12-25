import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### old (stored) vs new chi2 on existing E320 alltrks pickles: same fit parameters, only the chi2 function changed
import sys, numpy as np
sys.path.insert(0,LEGACY_ROOT)
from tracker_lib import config, utils
conf,pkl=sys.argv[1],sys.argv[2]
config.init_config(conf,False); cfg=config.Config().map
from tracker_lib import mle_fit as M
def chi2_old(params,x,y,z,ex,ey):
    ux,uy,uz=params[1],params[3],1.0; mg=np.sqrt(ux**2+uy**2+1); ux/=mg; uy/=mg; uz/=mg
    dx=x-params[0]; dy=y-params[2]; dz=z
    return np.sum(((dy*uz-dz*uy)/ex)**2+((dz*ux-dx*uz)/ey)**2)
old=[];new=[];new0=[];st=[];sl=[]
with open(pkl,"rb") as h:
    for e in utils.read_pickle_stream(h):
        t=e["track"]; P=np.array(t.points); E=np.array(t.errors); x,y,z=P[:,0],P[:,1],P[:,2]; ex,ey=E[:,0],E[:,1]
        p=np.array(t.params); C=M.build_covariance_matrix_structure(z)
        old.append(chi2_old(p,x,y,z,ex,ey)/t.ndof); new.append(M.chi2_vectorized(p[:4],x,y,z,ex,ey,None,theta2=t.theta2,C_geom=C)/t.ndof)
        new0.append(M.chi2_vectorized(p[:4],x,y,z,ex,ey,None)/t.ndof); st.append(t.chi2ndof); sl.append(np.hypot(p[1],p[3]))
old,new,new0,st,sl=map(np.array,(old,new,new0,st,sl)); r=new/old
print(f"{pkl.split('/')[-3]}: {len(st)} tracks, p={cfg['fit_theta2_pMeV']} MeV, const err={cfg['use_const_clserr_for_algnmnt']} large={cfg['use_large_clserr_for_algnmnt']}; median |slope| {np.median(sl):.3f}")
print(f"  old formula reproduces stored: max rel dev {np.max(np.abs(old/st-1)):.1e}")
print(f"  new/old per track: median {np.median(r):.3f}, 5-95% {np.percentile(r,5):.3f}-{np.percentile(r,95):.3f}; swap-only part (theta2=0) median {np.median(new0/old):.3f} 5-95% {np.percentile(new0/old,5):.3f}-{np.percentile(new0/old,95):.3f}")
for lo,hi in ((35,50),):
    a=(old>=lo)&(old<=hi); b=(new0>=lo)&(new0<=hi)
    print(f"  window {lo}-{hi} (swap fix only, as now for E320): old {a.sum()} new {b.sum()} both {(a&b).sum()}")
print(f"  median chi2/dof old {np.median(old):.2f} new {np.median(new):.2f}")
