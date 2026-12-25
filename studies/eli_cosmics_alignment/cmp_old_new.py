### are the tracks of the new reco (chi2 fix + theta2 at 1.1 GeV) the same as before? match by (run, trig, cluster set)
import sys, numpy as np
def keys(f):
    d=np.load(f); H=d["hits"]; T=d["trks"]; hc={n:i for i,n in enumerate(d["hitcols"])}; tc={n:i for i,n in enumerate(d["trkcols"])}
    it=H[:,0].astype(int); o=np.argsort(it,kind="stable"); H=H[o]; it=it[o]; st=np.r_[0,np.nonzero(np.diff(it))[0]+1]; en=np.r_[st[1:],len(it)]
    out={}
    for s,e in zip(st,en):
        t=T[it[s]]; h=H[s:e]; k=(int(t[tc["run"]]),int(t[tc["trig"]]),frozenset((int(a),int(b)) for a,b in zip(h[:,hc["chip"]],h[:,hc["cid"]])))
        out[k]=(h[np.argsort(h[:,hc["z"]])][:,[hc["x"],hc["y"],hc["z"]]],t[[tc["mx"],tc["my"]]])
    return out
for old,new in zip(sys.argv[1::2],sys.argv[2::2]):
    A=keys(old); B=keys(new); com=set(A)&set(B)
    dpos=max(np.abs(A[k][0]-B[k][0]).max() for k in com); dsl=np.array([np.abs(A[k][1]-B[k][1]).max() for k in com])
    print(f"{new.split('/')[-1]}: old {len(A)} new {len(B)} identical cluster sets {len(com)} | max hit-position difference {dpos:.1e} mm | slope change median {np.median(dsl):.1e} 99% {np.percentile(dsl,99):.1e}")
