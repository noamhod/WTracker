### small neural network vs the BDT, same samples, same 5 folds, same class balancing.
### two input sets: the engineered V5 features, and the RAW track parameters (can the net learn
### the ellipse and the curved loci by itself?). run with DKCHI2=wide for the open chi2/dof window.
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import bdt_nobf as N, bdt
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import QuantileTransformer
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import StratifiedKFold
sub=N.sub
def v5(r,idx=None):
    K,P,C,X=N.F[r]
    f=np.column_stack([K,P,X,C[:,N.SHAPE]])
    return f if(idx is None) else f[idx]
def raw(r,idx=None):
    k,cl,x2=N.R[r]
    f=np.column_stack([k,x2,cl[:,N.SHAPE]])
    return f if(idx is None) else f[idx]
def mlp(seed):
    ### gaussianise every input first: d2 and chi2 have long tails that a net handles badly
    return make_pipeline(QuantileTransformer(output_distribution="normal",n_quantiles=1000,random_state=seed),
                         MLPClassifier(hidden_layer_sizes=(64,64,32),alpha=1e-3,learning_rate_init=1e-3,batch_size=256,
                                       max_iter=300,early_stopping=True,validation_fraction=0.15,n_iter_no_change=20,random_state=seed))
def oof_nn(Xs,Xd,seed=0,nens=3):
    X=np.vstack([Xs,Xd]); y=np.r_[np.zeros(len(Xs)),np.ones(len(Xd))]
    w=np.where(y==1,len(Xs)/len(Xd),1.0); p=np.zeros(len(y))
    for tr,te in StratifiedKFold(5,shuffle=True,random_state=seed).split(X,y):
        ### a small ensemble of seeds, averaged, so one unlucky initialisation does not decide
        for e in range(nens):
            m=mlp(e).fit(X[tr],y[tr],mlpclassifier__sample_weight=w[tr]); p[te]+=m.predict_proba(X[te])[:,1]/nens
    return p[:len(Xs)],p[len(Xs):]
if __name__=="__main__":
    EFF=(0.90,0.80,0.70,0.60,0.50)
    print("chi2/dof window:",(N.base["c2min"],N.base["c2max"]),"  signal",len(sub),"dark",len(N.T[940]))
    out={}
    for nm,f in (("V5 engineered",v5),("raw track params",raw)):
        Xs,Xd=f(943,sub),f(940)
        for alg in ("BDT","NN"):
            ss,sd=bdt.oof(Xs,Xd) if(alg=="BDT") else oof_nn(Xs,Xd)
            out[f"{alg} {nm}"]=(ss,sd)
            print("%-26s AUC %.3f   d/s @ "%(f"{alg} {nm}",bdt.auc(ss,sd))+"  ".join("%d%%:%.3f"%(100*e,d/e) for e,d in bdt.at_eff(ss,sd,EFF)),flush=True)
    np.savez(f"dkstudy/nn{N.MSFX}_scores.npz",**{k.replace(" ","_")+"_s":v[0] for k,v in out.items()},**{k.replace(" ","_")+"_d":v[1] for k,v in out.items()})
