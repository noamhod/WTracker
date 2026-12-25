import sys,os,glob,pickle,re,numpy as np
from types import SimpleNamespace as NS
### 15 Dec: the 2.2 GeV round. the final constants (iteration 4 of all three steps; config_2200MeV_final.txt via common_2200.py) and the
### no-cut plot runs of the fitter on the final reco (plotruns_2200/). before: config_step2_iteration4.txt and the user's iter4_iter4 runs of the 2.4 GeV round
from common_2200 import *
FIN={"all":PLOT+"HT100_minpairs9_allstaves/*final_nocuts_alltrks.pkl","single":PLOT+"HT100_minpairs9_singlestaves/*final_nocuts_singlestave_alltrks.pkl","cross":PLOT+"HT100_minpairs9_crossstaves/*final_nocuts_crossstave_alltrks.pkl"}
PFIT=cfg["fit_theta2_pMeV"]/1e3   ### GeV, the momentum of the fit (2.2)
TH2=float(np.exp(mle_fit.highland_log_theta_sq(cfg["fit_theta2_pMeV"]))); SIG=0.005
stave=lambda q: cfg["det2stvchp"][q][0]
def hits(t):
    ### the hits of a track, ordered in z, in the aligned frame of the reco (TnoG), and the material between them
    ds=sorted(t.detectors,key=lambda q:t.trkcls[q].zTnoGmm); c=[t.trkcls[q] for q in ds]
    X=np.array([[k.xTnoGmm,k.yTnoGmm,k.zTnoGmm] for k in c]); return ds,X,mle_fit.MSLayers(c)
def weights(X,L,sig=SIG,th2=TH2):
    ### M = V^-1 - V^-1 A (A'V^-1 A)^-1 A'V^-1 for x and y: chi2 = h'Mh after the best line
    CC=mle_fit.scattering_structure(X[:,2],L); n=len(X); A_=np.column_stack([np.ones(n),X[:,2]-X[0,2]]); M=[]
    for C in CC:
        V=np.linalg.inv(np.eye(n)*sig**2+th2*C); M.append(V-V@A_@np.linalg.solve(A_.T@V@A_,A_.T@V))
    return CC,M
def chi2dof(X,M): return (X[:,0]@M[0]@X[:,0]+X[:,1]@M[1]@X[:,1])/(2*len(X)-4)
