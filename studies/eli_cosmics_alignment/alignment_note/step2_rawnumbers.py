### the numbers of Section 7 (the alignment plots) of the note, from hitrows.npz (step2_hitrows.py), tracks with chi2/dof<CUT as the plots:
### per chip, straight-line fits of the residual versus the position of the track at the chip (hits with |residual|<50 um), the mean residual,
### and for the cross-stave tracks on chips 4 and 5 the correlation of x and m_x (why dy-vs-m_x repeats dy-vs-x). the blue slopes of the
### slope pages are printed by step2_rawplots.py
import os,json,numpy as np
S=os.path.dirname(os.path.abspath(__file__)); CUT=3.
R={k:v[v[:,9]<CUT] for k,v in np.load(S+"/hitrows.npz").items()}
C={"chip":0,"mx":1,"my":2,"dx":3,"dy":4,"x":7,"y":8}
def line(u,v):
    ### least-squares slope and its error (from the scatter about the line)
    A=np.vstack([np.ones_like(u),u]).T; p,res,_,_=np.linalg.lstsq(A,v,rcond=None); r=v-A@p; cov=np.linalg.inv(A.T@A)*np.sum(r**2)/(len(v)-2); return p[1],np.sqrt(cov[1,1])
NUM={}
for pop,a in R.items():
    print(f"{pop}: {len(np.unique(a[:,10]))} tracks, {len(a)} hits (chi2/dof<{CUT:g})"); NUM[pop]={}
    for res in ("dx","dy"):
        for pos in ("x","y"):
            out=[]
            for k in range(10):
                s=a[(a[:,0]==k)&(np.abs(a[:,C[res]])<0.05)]; sl,e=line(s[:,C[pos]],s[:,C[res]]); out.append((sl*1e3,e*1e3)); NUM[pop][f"{res}_vs_{pos}_ALPIDE_{k}"]=[sl*1e3,e*1e3]
            print(f"  {res} vs {pos} [um/mm]: "+"  ".join(f"{k}:{m:+.2f}+-{e:.2f}" for k,(m,e) in enumerate(out)))
        mean=[]
        for k in range(10):
            s=a[(a[:,0]==k)&(np.abs(a[:,C[res]])<0.05)][:,C[res]]; mean.append((s.mean()*1e3,s.std()/np.sqrt(len(s))*1e3)); NUM[pop][f"mean_{res}_ALPIDE_{k}"]=list(mean[-1])
        print(f"  mean {res} [um]: "+"  ".join(f"{k}:{m:+.2f}+-{e:.2f}" for k,(m,e) in enumerate(mean)))
    if pop=="cross":
        for k in (4,5):
            s=a[a[:,0]==k]; c=np.corrcoef(s[:,C["x"]],s[:,C["mx"]])[0,1]; sl,_=line(s[:,C["mx"]],s[:,C["x"]]); print(f"  ALPIDE_{k}: corr(x,m_x) {c:.2f}, x per unit m_x {sl:.1f} mm")
            NUM[pop][f"corr_x_mx_ALPIDE_{k}"]=[c,sl]
json.dump(NUM,open(S+"/numbers_rawplots.json","w"),indent=1)
