import numpy as np,sys
from scipy.stats import gaussian_kde
D=np.load("perf_step2.npz"); trk=D["trk"]; hit=D["hit"]; it=hit[:,0].astype(int)
mode=lambda c:(lambda x,s:x[gaussian_kde(np.r_[s,-s],bw_method=.10/np.r_[s,-s].std())(x).argmax()])(np.linspace(.02,2.5,400),c[c<6])
w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
POP={"all":np.ones(len(trk),bool),"single-stave":trk[:,1]==0,"stave 0":(trk[:,1]==0)&(trk[:,2]==0),"stave 1":(trk[:,1]==0)&(trk[:,2]==1),"cross-stave":trk[:,1]==1}
sc=lambda s,f:D[f"simc_{s}_{f}"]; sh=lambda s,f:D[f"simh_{s}_{f}"]
print("chi2/dof: data | simulation 5um x1 | 5um scattering x1.5 | 4um | 6um")
for nm,m in POP.items():
    def st(c): return f"{mode(c):.2f} {np.median(c):.2f} {100*np.mean(c>3):4.1f}% {100*np.mean(c>5):4.1f}% {100*np.mean(c>10):4.1f}%"
    print(f"{nm:13s} N={m.sum():5d} | {st(trk[m,3])} | {st(sc(50,10)[:,m].ravel())} | {st(sc(50,15)[:,m].ravel())} | {st(sc(40,10)[:,m].ravel())} | {st(sc(60,10)[:,m].ravel())}")
SIGS=[40,45,50,55,60]
for cut in (5,3):
    print(f"\n=== chi2/dof < {cut}: widths (half of the 16-84% interval). residuals in um, pulls. data | sim 5um. last column: true error that matches the data pull, from sims 4-6 um")
    for nm,m in POP.items():
        okd=m[it]&(trk[it,3]<cut)
        for oc,on in ((0,"inner"),(1,"outer")):
            hd=okd&(hit[:,2]==oc)
            if hd.sum()<50: continue
            row=[]; est=[]
            for k,ax in ((3,"x"),(4,"y")):
                d_r=w(hit[hd,k])*1e3; d_p=w(hit[hd,k+2])
                sims={}
                for s in SIGS:
                    c=sc(s,10); h=sh(s,10); r=[];pp=[]
                    for rep in range(3):
                        ok=m[it]&(c[rep][it]<cut)&(hit[:,2]==oc); r.append(w(h[rep][ok,k-3])*1e3); pp.append(w(h[rep][ok,k-1]))
                    sims[s]=(np.mean(r),np.mean(pp))
                ps=np.array([sims[s][1] for s in SIGS]); e=np.interp(d_p,ps,np.array(SIGS)/10)
                row.append(f"{ax}: res {d_r:5.2f} | {sims[50][0]:5.2f}  pull {d_p:.3f} | {sims[50][1]:.3f}  -> {e:.2f} um"); est.append(e)
            print(f"{nm:13s} {on:5s} n={hd.sum():6d}  "+"   ".join(row))
