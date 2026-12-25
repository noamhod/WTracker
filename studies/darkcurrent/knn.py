### shape-free test for ANY separating structure: a k-nearest-neighbour score with k-fold cross
### validation, on the same tracks as a gaussian 4D ellipse. if kNN does not beat the ellipse,
### there is no hidden structure left in these variables.
import numpy as np
def robust_cov(V,niter=5,keep=13.28,shrink=0.9709):
    c=np.median(V,axis=0); S=np.cov(V.T)
    for _ in range(niter):
        D=V-c; d2=np.einsum('ij,jk,ik->i',D,np.linalg.inv(S),D); core=V[d2<keep]
        c=core.mean(axis=0); S=np.cov(core.T)/shrink
    return c,np.linalg.inv(S)
def knn_scores(Xs,Xd,k=40,nfold=5,seed=1):
    ### scale with the SIGNAL's robust widths so distances are comparable across variables
    sc=0.5*(np.percentile(Xs,84,axis=0)-np.percentile(Xs,16,axis=0))
    Xs=Xs/sc; Xd=Xd/sc
    rng=np.random.default_rng(seed)
    fs=rng.integers(0,nfold,len(Xs)); fd=rng.integers(0,nfold,len(Xd))
    ss=np.zeros(len(Xs)); sd=np.zeros(len(Xd))
    for f in range(nfold):
        Ts,Td=Xs[fs!=f],Xd[fd!=f]
        Tr=np.vstack([Ts,Td]); lab=np.r_[np.zeros(len(Ts)),np.ones(len(Td))]
        ### class-balanced: a dark neighbour counts as len(Ts)/len(Td) signal neighbours
        wd=len(Ts)/len(Td)
        for X,out,sel in ((Xs,ss,fs==f),(Xd,sd,fd==f)):
            Q=X[sel]
            for i0 in range(0,len(Q),500):
                q=Q[i0:i0+500]
                d=((q[:,None,:]-Tr[None,:,:])**2).sum(-1)
                nn=np.argpartition(d,k,axis=1)[:,:k]
                l=lab[nn]; nd=l.sum(1)*wd; ns=(1-l).sum(1)
                idx=np.where(sel)[0][i0:i0+500]
                out[idx]=nd/(nd+ns)          ### higher = more dark-like
    return ss,sd
def at_eff(ss,sd,effs):
    ### dark retention when keeping the fraction eff of signal with the LOWEST scores
    return [(e,(sd<=np.quantile(ss,e)).mean()) for e in effs]
