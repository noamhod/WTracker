### toy: real geometry/errors of single-stave 5-hit tracks, true resolution c*e (per axis, per width class), MS kicks theta0=K/p at each plane,
### p from a sea-level vertical muon spectrum (Reyna 2006 shape) above pmin; compare chi2 shape + per-position unbiased pull widths with data
import sys, numpy as np
from scipy import stats
RES="/private/tmp/claude-501/s/118996329043/scratchpad/res/"
exec(open(RES+"ana4.py").read().split("PNs=")[0])
trs=[h for s,h in tracks if len(h)==5]
Z=np.array([h[:,hc["z"]] for h in trs]); EX=np.array([h[:,hc["ex"]] for h in trs]); EY=np.array([h[:,hc["ey"]] for h in trs])
WX=np.array([h[:,hc["ny"]] for h in trs]); WY=np.array([h[:,hc["nx"]] for h in trs])
o=np.argsort(Z,axis=1); Z=np.take_along_axis(Z,o,1); EX=np.take_along_axis(EX,o,1); EY=np.take_along_axis(EY,o,1); WX=np.take_along_axis(WX,o,1); WY=np.take_along_axis(WY,o,1)
print(f"{len(trs)} tracks; width-1 fraction x {np.mean(WX==1):.2f} y {np.mean(WY==1):.2f}")
def fitstats(Vx,Vy,E1,E2,Z):
    out={}
    for ax,V,E in ((0,Vx,E1),(1,Vy,E2)):
        W=1/E**2; S=W.sum(1); Sz=(W*Z).sum(1); Szz=(W*Z*Z).sum(1); D=S*Szz-Sz**2
        b=(S*(W*Z*V).sum(1)-Sz*(W*V).sum(1))/D; a=((W*V).sum(1)-b*Sz)/S
        r=V-(a[:,None]+b[:,None]*Z); h=W*(Szz[:,None]-2*Z*Sz[:,None]+Z*Z*S[:,None])/D[:,None]
        out[ax]=((r**2*W).sum(1), r/(E*np.sqrt(1-h)))   ### chi2, unbiased pulls per position
    return out
def rs(x): return 1.4826*np.median(np.abs(x-np.median(x)))
Q=[0.10,0.25,0.50,0.75,0.90,0.99]
def summary(o):
    cx,px=o[0]; cy,py=o[1]; c=cx+cy; qe6=stats.chi2.ppf(Q,6)/6; qe3=stats.chi2.ppf(Q,3)/3
    s={"q6":np.quantile(c/6,Q)/qe6,"f3":np.mean(c/6>3),"sp":stats.spearmanr(cx,cy)[0]}
    lx=cy<=np.percentile(cy,25); ly=cx<=np.percentile(cx,25)
    s["qx|lowy"]=np.quantile(cx[lx]/3,Q)/qe3; s["qy|lowx"]=np.quantile(cy[ly]/3,Q)/qe3
    s["pwx"]=np.array([rs(px[:,j]) for j in range(5)]); s["pwy"]=np.array([rs(py[:,j]) for j in range(5)])
    s["pwx|lowy"]=np.array([rs(px[lx,j]) for j in range(5)]); s["pwy|lowx"]=np.array([rs(py[ly,j]) for j in range(5)])
    return s
### data, after the cross-validated alignment (same tracks, aligned positions)
VX=[];VY=[]
for stave,chips in ((0,[0,1,2,3,4]),(1,[5,6,7,8,9])):
    tt=[t for t in tracks if t[0]==stave and len(t[1])==5]; ev=tt[0::2]; od=tt[1::2]
    pev,_=fit_stave_c(ev,chips); pod,_=fit_stave_c(od,chips)
    for _,h in apply(od,chips,pev)+apply(ev,chips,pod):
        oo=np.argsort(h[:,hc["z"]]); VX.append(h[oo,hc["x"]]); VY.append(h[oo,hc["y"]])
### the aligned list is in a different track order: rebuild Z/E/W in that order
ordtr=[]
for stave,chips in ((0,[0,1,2,3,4]),(1,[5,6,7,8,9])):
    tt=[t for t in tracks if t[0]==stave and len(t[1])==5]; ordtr+=[h for _,h in tt[1::2]]+[h for _,h in tt[0::2]]
def arr(col): 
    A=np.array([h[:,hc[col]] for h in ordtr]); oo=np.argsort(np.array([h[:,hc["z"]] for h in ordtr]),axis=1); return np.take_along_axis(A,oo,1)
Z=arr("z"); EX=arr("ex"); EY=arr("ey"); WX=arr("ny"); WY=arr("nx")
DAT=summary(fitstats(np.array(VX),np.array(VY),EX,EY,Z))
### spectrum: Reyna vertical intensity shape, p in GeV
pg=np.logspace(np.log10(0.05),3,4000); L=np.log10(pg); I=pg**-(0.2455+1.288*L-0.2555*L**2+0.0209*L**3)
def sample_p(n,pmin,rng):
    m=pg>=pmin; cdf=np.cumsum(I[m]*np.gradient(pg[m])); cdf/=cdf[-1]; return np.interp(rng.random(n),cdf,pg[m])
def toy(K,pmin,c,nrep=4,seed=3):
    rng=np.random.default_rng(seed); n=len(Z)
    Zr=np.tile(Z,(nrep,1)); Er={0:np.tile(EX,(nrep,1)),1:np.tile(EY,(nrep,1))}; Wr={0:np.tile(WX,(nrep,1)),1:np.tile(WY,(nrep,1))}
    p=sample_p(n*nrep,pmin,rng); th0=1e-3*K/p   ### rad
    V={}
    for ax in (0,1):
        sig=Er[ax]*np.where(Wr[ax]==1,c[ax][0],c[ax][1])
        kick=rng.normal(size=Zr.shape)*th0[:,None]; v=rng.normal(size=Zr.shape)*sig
        for j in range(5):
            for i in range(j): v[:,j]+=kick[:,i]*(Zr[:,j]-Zr[:,i])
        V[ax]=v
    return summary(fitstats(V[0],V[1],Er[0],Er[1],Zr))
def show(tag,s):
    f=lambda a:" ".join(f"{x:.2f}" for x in a)
    print(f"{tag:34s} q6[{f(s['q6'])}] >3:{s['f3']:.3f} sp:{s['sp']:.2f} | qx|lowy[{f(s['qx|lowy'][:4])}] qy|lowx[{f(s['qy|lowx'][:4])}] | pull x[{f(s['pwx'])}] y[{f(s['pwy'])}] | x|lowy[{f(s['pwx|lowy'])}] y|lowx[{f(s['pwy|lowx'])}]")
show("DATA (after align)",DAT)
cs=eval(sys.argv[2]) if len(sys.argv)>2 else {0:(0.84,0.84),1:(0.79,0.79)}
for pmin in (0.2,0.5,1.0):
    for K in (0,0.6,1.1,1.6,2.2,3.0):
        show(f"toy pmin={pmin} K={K} c={cs[0]},{cs[1]}",toy(K,pmin,cs))
