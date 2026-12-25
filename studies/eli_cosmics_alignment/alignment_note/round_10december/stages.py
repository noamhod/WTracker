import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### the iter6 tracks refitted with no alignment, after step 1 and after both steps. writes stages.npz next to this script. run from anywhere
import sys,os,glob,pickle,numpy as np,collections,copy
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
from tracker_lib import config,utils,objects,mle_fit
config.init_config("conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt",False); cfg=config.Config().map
A="alignment/eli_cosmics_Dec2025_synced/"
d=pickle.load(open(glob.glob(A+"HT100_minpairs8_maxcls0_alwshrcls0_mlttrkpertnl1_prpclserr_singlestaves_iter3/*nocuts*.pkl")[0],"rb"))
n=collections.Counter(cfg["det2stvchp"][e["track"].detectors[0]][0] for e in d if e["track"].chi2ndof<2); print("iteration 3, chi2/dof<2 per stave:",n)
### the same iter6 tracks with three sets of constants
D=pickle.load(open(glob.glob(A+"HT100*allstaves_afterstavealignment_crossstavealignment_iter6/*nocuts*.pkl")[0],"rb"))
mis=copy.deepcopy(cfg["misalignment"]); mv=copy.deepcopy(cfg["stave_move"]); zero={k:{q:0. for q in v} for k,v in mis.items()}; off={k:dict(v,on=False) for k,v in mv.items()}
from types import SimpleNamespace as NS
out={}
for name,m,s in (("none",zero,off),("instave",mis,off),("both",mis,mv)):
    cfg["misalignment"]=m; cfg["stave_move"]=s; mle_fit._FRAMES["cfg"]=None
    th=np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"])); rows=[]
    for it,e in enumerate(D):
        t=e["track"]; dets=sorted(t.detectors,key=lambda q:cfg["rdetectors"][q][2]); c=[]
        for q in dets:
            k=t.trkcls[q]; r=utils.undo_global_offsets(utils.transform_to_real_space([k.xmm,k.ymm,0.],q),q)
            c.append(NS(det=q,xTnoGmm=r[0],yTnoGmm=r[1],zTnoGmm=r[2],k=k))
        if(name=="both" and it<300): assert max(abs(c[i].xTnoGmm-t.trkcls[q].xTnoGmm)+abs(c[i].yTnoGmm-t.trkcls[q].yTnoGmm) for i,q in enumerate(dets))<1e-9
        z=np.array([q.zTnoGmm for q in c]); x=np.array([q.xTnoGmm for q in c]); y=np.array([q.yTnoGmm for q in c]); E=np.full(len(c),.005)
        L=mle_fit.MSLayers(c); Cx,Cy=mle_fit.scattering_structure(z,L); X=np.column_stack([np.ones(len(z)),z-z[0]]); ch=0
        for v,C in ((x,Cx),(y,Cy)):
            V=np.linalg.inv(np.diag(E**2)+th*C); b=np.linalg.solve(X.T@V@X,X.T@V@v); r=v-X@b; ch+=r@V@r
        rx,ry,vx,vy=mle_fit.loo_residuals(x,y,z,E,E,L,th); st={cfg["det2stvchp"][q][0] for q in dets}; ty=2 if len(st)==2 else st.pop()
        for i,q in enumerate(dets): rows.append([it,ty,int(q[7:]),len(z),ch/(2*len(z)-4),rx[i],ry[i],vx[i],vy[i]])
    out[name]=np.array(rows); print(name,len(D))
np.savez(os.path.dirname(os.path.abspath(sys.argv[0]))+"/stages.npz",**out)
