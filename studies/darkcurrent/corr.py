### correlations between x_dipole, y_dipole, thx, thy, chi2/dof for signal (943) vs dark (940)
import sys,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
import table,compare
from tracker_lib import config
config.Config('dkstudy/conf/HT1250_940.txt'); cfg=config.Config().map
NAMES = ["xD","yD","thx","thy","chi2"]
def arr(T):
    return np.array([[t["rD"][0],t["rD"][1],t["thx"]*1e3,t["thy"]*1e3,t["c2"]] for t in T])
def sample(run,btrfly):
    c = dict(c2min=0.2,c2max=0.7,maxcls=4,btrfly=btrfly)
    return arr(compare.tracks(table.feats("HT1250",run),c,table.butterfly(run,cfg) if btrfly else None))
def spearman(A):
    R = np.argsort(np.argsort(A,axis=0),axis=0).astype(float)
    return np.corrcoef(R.T)
### robust pearson: drop the outer 2% in every variable first, so a few tails do not set the number
def robust(A):
    lo,hi = np.percentile(A,2,axis=0),np.percentile(A,98,axis=0)
    k = np.all((A>=lo)&(A<=hi),axis=1)
    return np.corrcoef(A[k].T),k.sum()
if __name__=="__main__":
    for bf in (True,False):
        S = sample(943,bf); D = sample(940,bf)
        print("="*100); print("%s butterfly:  signal N=%d   dark N=%d"%("WITH" if bf else "WITHOUT",len(S),len(D)))
        for nm,f in (("spearman (rank)",spearman),("robust pearson (2-98%)",lambda A:robust(A)[0])):
            cs,cd = f(S),f(D)
            print("--- %s:   signal  |  dark  |  dark-signal"%nm)
            for i in range(5):
                for j in range(i+1,5):
                    flag = "   <==" if abs(cd[i,j]-cs[i,j])>0.15 else ""
                    print("   %-4s-%-4s   %+6.3f  | %+6.3f |  %+6.3f%s"%(NAMES[i],NAMES[j],cs[i,j],cd[i,j],cd[i,j]-cs[i,j],flag))
