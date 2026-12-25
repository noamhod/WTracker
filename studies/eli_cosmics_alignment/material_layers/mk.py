import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### the user's tracks (no chi2 cut) refitted with the given config -> per-run alltrks pickles as the reco would write them
import sys,os,glob,pickle,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P); S="/private/tmp/claude-501/s/118996329043/scratchpad/impl/"; m=sys.argv[1]
from tracker_lib import config,utils,objects,mle_fit; config.init_config(S+f"e2e_{m}.txt",False); cfg=config.Config().map
d=pickle.load(open(glob.glob("alignment/eli_cosmics_Dec2025_synced/HT100*iter6/*_nocuts_alltrks.pkl")[0],"rb")); print(m,len(d),d[0].keys(),cfg["fit_material_layers"],cfg["fit_theta2_pMeV"],cfg["use_const_clserr_for_algnmnt"])
runs={}; dmax=0
for e in d:
    t=e["track"]; c=[t.trkcls[q] for q in t.detectors]; p=np.array([[q.xTmm,q.yTmm,q.zTmm] for q in c]).T; er=np.array([[utils.clserr_x(q),utils.clserr_y(q),cfg["ezCls"]] for q in c]).T
    th2,nll,c2,nd,dr,ce,pa,pe,pc,ok=mle_fit.fit_3d_mle(p,er,mle_fit.clusters_xX0(c)); dmax=max(dmax,abs(c2/t.chisq-1))
    t.chisq,t.ndof,t.chi2ndof,t.theta2,t.direction,t.centroid,t.params,t.paramerr,t.paramcov,t.success=c2,nd,c2/nd,th2,dr,ce,pa,pe,pc,ok
    runs.setdefault(int(e["run"]),[]).append(dict(e,eudaq_run_num=int(e["run"])))
print("largest relative chi2 change",dmax)
for r,v in runs.items():
    D=S+f"proj/data/eli_re_{m}/runs/run_{r:09d}"; os.makedirs(D,exist_ok=True); pickle.dump(v,open(D+f"/tree_Run{r}_alltrks.pkl","wb")); print(r,len(v),end=" | ")
print()
