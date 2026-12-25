### BDT trained WITHOUT the butterfly; the butterfly is applied afterwards.
### Run943 = signal, Run940 = dark. all calibrations (ellipse, curved loci, medians and widths) on
### Run943's no-butterfly sample, applied unchanged to Run940 (same dipole and XCOR).
import sys,os,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt,knn,locus,table,compare,evaluate
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
from sklearn.inspection import permutation_importance
from sklearn.model_selection import StratifiedKFold
DETS=bdt.DETS
### DKCHI2=wide drops the chi2/dof window entirely (maxcls stays); outputs get a _wide suffix
WIDE=os.environ.get("DKCHI2","window")=="wide"; MSFX="_wide" if(WIDE) else ""
base=dict(c2min=-1,c2max=1e30,maxcls=4,btrfly=False) if(WIDE) else dict(c2min=0.2,c2max=0.7,maxcls=4,btrfly=False)
T={r:compare.tracks(table.feats("HT1250",r),base,None) for r in (943,940)}
BF={r:np.array([evaluate.in_btrfly(t,table.butterfly(r,cfg)) for t in T[r]]) for r in T}
def raw(Tr):
    ### xD yD thx thy x0 y0, then per-plane cluster n nx ny, then chi2/dof
    k=np.array([[t["rD"][0],t["rD"][1],t["thx"]*1e3,t["thy"]*1e3,t["r0"][0],t["r0"][1]] for t in Tr])
    cl=np.array([[t["cl"][d][q] for d in DETS for q in (3,4,5)] for t in Tr],float)
    x2=np.array([t["c2"] for t in Tr])
    return k,cl,x2
R={r:raw(T[r]) for r in T}
A=R[943][0]
c,Si=knn.robust_cov(A[:,:4])
Py=locus.calib_profile(A,3,1,np.arange(20,48,0.5)); Px=locus.calib_profile(A,2,0,np.arange(-12,4,0.25))
m=np.median(A,axis=0); w=0.5*(np.percentile(A,84,axis=0)-np.percentile(A,16,axis=0))
NAMES_K=["d2","u_x","u_y","z_thx","z_thy"]; NAMES_P=["z_x0","z_y0"]
NAMES_C=[f"{q}_{d[-1]}" for d in DETS for q in ("n","nx","ny")]
NAMES_S=[f"{q}_{d[-1]}" for d in DETS for q in ("nx","ny")]
SHAPE=[i for i,n in enumerate(NAMES_C) if not n.startswith("n_")]   ### nx,ny columns only
def feats(r): return feats_from(*R[r])
### the same features for ANY raw arrays (e.g. MC), always with Run943's calibration
def feats_from(k,cl,x2):
    d2=np.einsum('ij,jk,ik->i',k[:,:4]-c,Si,k[:,:4]-c)
    K=np.column_stack([d2,locus.resid(k,2,0,Px),locus.resid(k,3,1,Py),(k[:,2]-m[2])/w[2],(k[:,3]-m[3])/w[3]])
    P=np.column_stack([(k[:,4]-m[4])/w[4],(k[:,5]-m[5])/w[5]])
    return K,P,cl,x2[:,None]
F={r:feats(r) for r in T}
rng=np.random.default_rng(3); sub=rng.choice(len(T[943]),40000,replace=False)
VAR={"V1 engineered kinematics":(lambda K,P,C,X:K,NAMES_K),
     "V2 V1 + z(x0), z(y0)":(lambda K,P,C,X:np.column_stack([K,P]),NAMES_K+NAMES_P),
     "V3 V2 + cluster n,nx,ny":(lambda K,P,C,X:np.column_stack([K,P,C]),NAMES_K+NAMES_P+NAMES_C),
     "V4 cluster n,nx,ny only":(lambda K,P,C,X:C,NAMES_C),
     "V5 V2 + chi2/dof + nx,ny":(lambda K,P,C,X:np.column_stack([K,P,X,C[:,SHAPE]]),NAMES_K+NAMES_P+["chi2dof"]+NAMES_S),
     "V6 chi2/dof + nx,ny only":(lambda K,P,C,X:np.column_stack([X,C[:,SHAPE]]),["chi2dof"]+NAMES_S)}
if __name__=="__main__":
    print("chi2/dof window:",(base["c2min"],base["c2max"]))
    print("no butterfly: signal %d (subsample 40000), dark %d"%(len(T[943]),len(T[940])))
    print("butterfly on this sample keeps signal %.1f%%, dark %.1f%%"%(100*BF[943].mean(),100*BF[940].mean()))
    EFF=(0.95,0.90,0.80,0.70,0.60,0.50)
    out={}
    for nm,(f,names) in VAR.items():
        Xs=f(*[x[sub] for x in F[943]]); Xd=f(*F[940])
        ss,sd=bdt.oof(Xs,Xd); out[nm]=(ss,sd)
        print("%-28s AUC %.3f   d/s @ "%(nm,bdt.auc(ss,sd))+"  ".join("%d%%:%.3f"%(100*e,d/e) for e,d in bdt.at_eff(ss,sd,EFF)))
    np.savez(f"dkstudy/bdt_nobf{MSFX}_scores.npz",**{k.split()[0]+"_s":v[0] for k,v in out.items()},**{k.split()[0]+"_d":v[1] for k,v in out.items()},
             sub=sub,bf_s=BF[943][sub],bf_d=BF[940])
    ### permutation importance for V5, averaged over the 5 held-out folds
    f,names=VAR["V5 V2 + chi2/dof + nx,ny"]
    Xs=f(*[x[sub] for x in F[943]]); Xd=f(*F[940])
    X=np.vstack([Xs,Xd]); y=np.r_[np.zeros(len(Xs)),np.ones(len(Xd))]; wt=np.where(y==1,len(Xs)/len(Xd),1.0)
    imp=np.zeros(X.shape[1])
    for tr,te in StratifiedKFold(5,shuffle=True,random_state=0).split(X,y):
        mdl=bdt.model().fit(X[tr],y[tr],sample_weight=wt[tr])
        pi=permutation_importance(mdl,X[te],y[te],scoring="roc_auc",n_repeats=5,random_state=0,sample_weight=wt[te])
        imp+=pi.importances_mean/5
    print("\nV5 permutation importance (drop in held-out AUC when a feature is shuffled):")
    for i in np.argsort(-imp): print("   %-8s %+.4f"%(names[i],imp[i]))
