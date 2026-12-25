### gradient-boosted trees, cross-validated, for ANY track-level separation of signal (943) and
### dark (940). event-level quantities (cluster multiplicity etc.) are deliberately excluded: the
### labels are RUN labels, and those would just separate the runs.
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import table,compare
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import StratifiedKFold
DETS=["ALPIDE_0","ALPIDE_1","ALPIDE_2","ALPIDE_3","ALPIDE_4"]
KIN=["xD","yD","thx","thy"]
EXT=(["chi2","maxcls","ncls_mean","nint"]+[f"n_{d[-1]}" for d in DETS]+[f"nx_{d[-1]}" for d in DETS]+
     [f"ny_{d[-1]}" for d in DETS]+[f"dx_{d[-1]}" for d in DETS]+[f"dy_{d[-1]}" for d in DETS])
def row(t):
    cl=t["cl"]
    r={"xD":t["rD"][0],"yD":t["rD"][1],"thx":t["thx"]*1e3,"thy":t["thy"]*1e3,"chi2":t["c2"],
       "maxcls":t["maxcls"],"ncls_mean":np.mean([cl[d][3] for d in DETS]),"nint":t["nint"]}
    for d in DETS:
        k=d[-1]; r[f"n_{k}"]=cl[d][3]; r[f"nx_{k}"]=cl[d][4]; r[f"ny_{k}"]=cl[d][5]
        r[f"dx_{k}"]=cl[d][9]*1e3; r[f"dy_{k}"]=cl[d][10]*1e3
    return r
def matrix(T,cols): 
    R=[row(t) for t in T]; return np.array([[r[c] for c in cols] for r in R])
def model():
    return HistGradientBoostingClassifier(max_iter=400,learning_rate=0.05,max_leaf_nodes=15,
           min_samples_leaf=25,l2_regularization=1.0,early_stopping=True,validation_fraction=0.15,
           n_iter_no_change=30,random_state=0)
def oof(Xs,Xd,seed=0):
    X=np.vstack([Xs,Xd]); y=np.r_[np.zeros(len(Xs)),np.ones(len(Xd))]
    w=np.where(y==1,len(Xs)/len(Xd),1.0)          ### balance the classes
    p=np.zeros(len(y))
    for tr,te in StratifiedKFold(5,shuffle=True,random_state=seed).split(X,y):
        m=model().fit(X[tr],y[tr],sample_weight=w[tr]); p[te]=m.predict_proba(X[te])[:,1]
    return p[:len(Xs)],p[len(Xs):]
def at_eff(ss,sd,effs): return [(e,(sd<=np.quantile(ss,e)).mean()) for e in effs]
def auc(ss,sd):
    from sklearn.metrics import roc_auc_score
    return roc_auc_score(np.r_[np.zeros(len(ss)),np.ones(len(sd))],np.r_[ss,sd])
