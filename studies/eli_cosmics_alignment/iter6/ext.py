import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### flatten the single-stave tracks of the current reco into arrays (config copied as is)
import sys,os,glob,pickle,shutil,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
H=os.path.dirname(os.path.abspath(__file__))
shutil.copy("conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt",H+"/conf.txt")
from tracker_lib import config, utils, objects
config.init_config(H+"/conf.txt",False); cfg=config.Config().map
D="alignment/eli_cosmics_Dec2025_synced/HT100_minpairs8_maxcls0_alwshrcls0_mlttrkpertnl1_prpclserr_allstaves_afterstavealignment_crossstavealignment_iter6/"
d=pickle.load(open(glob.glob(D+"*_"+sys.argv[1]+"_alltrks.pkl")[0],"rb")); OUT=sys.argv[1]+".npz"
rows=[];trk=[]
for i,e in enumerate(d):
    t=e["track"]; dets=sorted(t.detectors,key=lambda q:t.trkcls[q].zTnoGmm); p=t.params
    trk.append([i,e["run"],e["itrk"],len(dets),t.chi2ndof,t.ndof,p[0],p[1],p[2],p[3],t.maxcls,t.theta2])
    for q in dets:
        c=t.trkcls[q]
        rows.append([i,int(q.split("_")[1]),cfg["det2stvchp"][q][0],c.xTnoGmm,c.yTnoGmm,c.zTnoGmm,c.dxTnoGmm,c.dyTnoGmm,c.nx,c.ny,c.n,c.x,c.y])
np.savez(H+"/"+OUT,hits=np.array(rows,float),trks=np.array(trk,float),hitcols=["itrk","chip","stave","x","y","z","ex","ey","nx","ny","n","px","py"],trkcols=["itrk","run","irun","nhit","chi2ndof","ndof","x0","mx","y0","my","maxcls","theta2"])
print(len(trk),len(rows)); print(trk[0]); print(rows[:5])
