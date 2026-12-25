### BDT on PER-RUN-CALIBRATED kinematic inputs, trained on 943 (signal) vs 940 (dark):
###   the run's own 4D Mahalanobis d2, the residuals from its own curved x/y loci, z(thx), z(thy).
### each signal run is calibrated on itself, Run940 on Run943 (same magnets). prints the out-of-fold
### separation and the fraction of every signal run kept at the threshold that keeps 80% of 943.
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt,knn,locus,table,compare
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
base=dict(c2min=0.2,c2max=0.7,maxcls=4)
T={r:compare.tracks(table.feats("HT1250",r),base,table.butterfly(r,cfg)) for r in [940]+table.SIG}
K={r:bdt.matrix(T[r],bdt.KIN) for r in T}
cal={}
for r in table.SIG:
    A=K[r]; c,Si=knn.robust_cov(A)
    Py=locus.calib_profile(A,3,1,np.arange(20,48,0.5)); Px=locus.calib_profile(A,2,0,np.arange(-12,4,0.25))
    m=np.median(A,axis=0); w=0.5*(np.percentile(A,84,axis=0)-np.percentile(A,16,axis=0))
    cal[r]=(c,Si,Py,Px,m,w)
cal[940]=cal[943]
def feats(r):
    A=K[r]; c,Si,Py,Px,m,w=cal[r]
    d2=np.einsum('ij,jk,ik->i',A-c,Si,A-c)
    return np.column_stack([d2,locus.resid(A,2,0,Px),locus.resid(A,3,1,Py),(A[:,2]-m[2])/w[2],(A[:,3]-m[3])/w[3]])
F={r:feats(r) for r in K}
rng=np.random.default_rng(3); sub=rng.choice(len(F[943]),30000,replace=False)
Xs=F[943][sub]; Xd=F[940]
ss,sd=bdt.oof(Xs,Xd)
print("out-of-fold 943/940: dark/signal @90/80/70%% = %s   AUC %.3f"%("  ".join("%.3f"%(d/x) for x,d in bdt.at_eff(ss,sd,(0.9,0.8,0.7))),bdt.auc(ss,sd)))
w=np.r_[np.ones(len(Xs)),np.full(len(Xd),len(Xs)/len(Xd))]
mdl=bdt.model().fit(np.vstack([Xs,Xd]),np.r_[np.zeros(len(Xs)),np.ones(len(Xd))],sample_weight=w)
thr=np.quantile(mdl.predict_proba(F[943])[:,1],0.80)
print("kept at the 943-80% threshold: "+"  ".join("%d:%5.1f%%"%(r,100*(mdl.predict_proba(F[r])[:,1]<=thr).mean()) for r in table.SIG))
