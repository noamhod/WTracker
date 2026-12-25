### (1) 6-dof alignment with explicit gauge constraints (9 weak modes per stave fixed to zero), cross-validated
### (2) after it: unbiased x-pull width vs the track's chi2_y (and y vs chi2_x): a momentum (multiple scattering) proxy
import sys, numpy as np
exec(open("/private/tmp/claude-501/s/118996329043/scratchpad/res/ana3.py").read().split("for stave,chips in")[0])
def fit_stave_c(trs,chips):
    idx={c:i for i,c in enumerate(chips)}; n=NP*len(chips); A=np.zeros((n,n)); b=np.zeros(n)
    for _,h in trs:
        z=h[:,hc["z"]]; wx=1/h[:,hc["ex"]]**2; wy=1/h[:,hc["ey"]]**2
        _,mx=lsq(z,h[:,hc["x"]],wx); _,my=lsq(z,h[:,hc["y"]],wy)
        for ax,w,vc in ((0,wx,"x"),(1,wy,"y")):
            X=np.c_[np.ones(len(z)),z]; Wd=np.diag(w); M=Wd@(np.eye(len(z))-X@np.linalg.solve(X.T@Wd@X,X.T@Wd))
            J=np.zeros((len(z),n))
            for k,hh in enumerate(h):
                ch,Jx,Jy=jac(hh,mx,my); J[k,NP*idx[ch]:NP*idx[ch]+NP]=(Jx if ax==0 else Jy)
            A+=J.T@M@J; b+=-J.T@M@h[:,hc[vc]]
    ### gauge: per parameter k in (dx,dy,rot,dz,tiltx,tilty) the sum over chips is 0; for dx,dy,dz also the z-weighted sum
    zc={0:0,1:20,2:40,3:60,4:80,5:87.2,6:67.2,7:47.2,8:27.2,9:7.2}; zz=np.array([zc[c] for c in chips]); zz=zz-zz.mean()
    C=[]
    for k in range(NP):
        r=np.zeros(n); r[k::NP]=1; C.append(r)
        if(k in (0,1,3)): r=np.zeros(n); r[k::NP]=zz; C.append(r)
    C=np.array(C); _,_,Vt=np.linalg.svd(C); N=Vt[len(C):].T
    p=N@np.linalg.solve(N.T@A@N,N.T@b); cov=N@np.linalg.inv(N.T@A@N)@N.T
    return p,np.sqrt(np.diag(cov))
def pulls2(trs):
    rows=[]
    for s,h in trs:
        z=h[:,hc["z"]]; n=len(h); c2={}
        for ax,vc,ec in ((0,"x","ex"),(1,"y","ey")):
            v=h[:,hc[vc]]; w=1/h[:,hc[ec]]**2; a,b=lsq(z,v,w); c2[ax]=((v-a-b*z)**2*w).sum()
        for ax,vc,ec,wc in ((0,"x","ex","ny"),(1,"y","ey","nx")):
            v=h[:,hc[vc]]; e=h[:,hc[ec]]; w=1/e**2
            for i in range(n):
                m=np.arange(n)!=i; a,b=lsq(z[m],v[m],w[m])
                S=w[m].sum();Sz=(w[m]*z[m]).sum();Szz=(w[m]*z[m]**2).sum();D=S*Szz-Sz**2
                vt=(Szz-2*z[i]*Sz+z[i]**2*S)/D
                rows.append([int(h[i,hc["chip"]]),ax,(v[i]-(a+b*z[i]))/np.sqrt(e[i]**2+vt),c2[1-ax],h[i,hc[wc]],e[i]])
    return np.array(rows)
PNs=["dx[um]","dy[um]","rot[mrad]","dz[um]","tilt_x[mrad]","tilt_y[mrad]"]
allrows=[]
for stave,chips in ((0,[0,1,2,3,4]),(1,[5,6,7,8,9])):
    trs=[t for t in tracks if t[0]==stave]; even=trs[0::2]; odd=trs[1::2]
    p,pe=fit_stave_c(trs,chips); pev,_=fit_stave_c(even,chips); pod,_=fit_stave_c(odd,chips)
    print(f"\n##### stave {stave} ({len(trs)} tracks), gauge-fixed 6-dof fit: value +- stat (even / odd halves)")
    for i,ch in enumerate(chips):
        print(f"  chip {ch}: "+"  ".join(f"{PNs[k]}={1e3*p[NP*i+k]:+6.2f}+-{1e3*pe[NP*i+k]:.2f} ({1e3*pev[NP*i+k]:+.1f}/{1e3*pod[NP*i+k]:+.1f})" for k in range(NP)))
    allrows.append(pulls2(apply(odd,chips,pev)+apply(even,chips,pod)))
R=np.vstack(allrows)
outer=np.isin(R[:,0],[0,4,5,9]); second=np.isin(R[:,0],[1,3,6,8]); mid=np.isin(R[:,0],[2,7])
print("\n=== after the cross-validated 6-dof alignment: unbiased pull robust sigma vs the OTHER projection's chi2 (3 dof) ===")
edges=[0,0.58,1.21,2.37,4.11,6.25,1e9]   ### chi2(3dof) quantiles 10,25,50,75,90%
labs=["<10%","10-25%","25-50%","50-75%","75-90%",">90%"]
print(f"{'other chi2 bin':>14s} "+" ".join(f"{l:>9s}" for l in ["outer","2nd/4th","middle","ALL"])+"   N")
for lo,hi,l in zip(edges[:-1],edges[1:],labs):
    m=(R[:,3]>=lo)&(R[:,3]<hi)
    print(f"{l:>14s} "+" ".join(f"{rs(R[m&g,2]):9.3f}" for g in (outer,second,mid,np.ones(len(R),bool)))+f"  {m.sum():6d}")
print("\n=== pull vs cluster width, only tracks whose other-projection chi2 is in its lowest 25% ===")
lowc=R[:,3]<1.21
for ax in (0,1):
    for w in (1,2,3):
        m=lowc&(R[:,1]==ax)&(R[:,4]==w)
        print(f"  {'xy'[ax]} width {w}: N={m.sum():5d} <e>={1e3*np.mean(R[m,5]):.2f} um  pull sigma all-chips {rs(R[m,2]):.3f}  outer {rs(R[m&outer,2]):.3f}  2nd/4th {rs(R[m&second,2]):.3f}  middle {rs(R[m&mid,2]):.3f}")
np.save("/private/tmp/claude-501/s/118996329043/scratchpad/res/ht500_pulls_after6dof.npy",R)
