### alignment questions on the HT20/mp3 single-stave 5-hit tracks (unsculpted sample), all fits cross-validated (even/odd):
###  (1) can residual local misalignment make the chi2 tail?  staged per-chip models, per-run alignment, a refit on the tail only,
###      tail fraction vs slope / position / run
###  (2) does the scattering weight of the alignment fit (theta2 at 1.1 GeV) change the constants?
###  (3) how dz and the out-of-plane tilts show up, and what fitting them buys
### args: msfix_ht20.npz msfix_match.pkl OUTDIR
import sys, pickle, numpy as np
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
f20,fmatch,OUT=sys.argv[1:4]
d=np.load(f20); hc={n:i for i,n in enumerate(d["hitcols"])}
M=pickle.load(open(fmatch,"rb")); A=[t for t in M["A"] if t["n"]==5 and t["stv"]==1]
TR=[t["h"][np.argsort(t["h"][:,hc["z"]])] for t in A]; RUN=np.array([t["run"] for t in A]); FOUND=np.array([t["cat"]=="same" for t in A])
STV=np.array([int(h[0,hc["stave"]]) for h in TR]); CHIPS={0:[0,1,2,3,4],1:[5,6,7,8,9]}
ZC={0:0,1:20,2:40,3:60,4:80,5:87.2,6:67.2,7:47.2,8:27.2,9:7.2}
CEN={0:(0,27.4),1:(0,27.4),2:(0,27.4),3:(0,27.4),4:(0,27.4),5:(0.05,0),6:(0.05,0),7:(0.05,0),8:(0.05,0),9:(0.05,0)}
NP=6; PN=["dx","dy","rot","dz","tilt_u","tilt_v"]; SC=np.array([1e3,1e3,1e3,1e3,1e3,1e3])   ### um, um, mrad, um, mrad, mrad
xX0=0.05/93.7; KSI=13.6*np.sqrt(xX0)*(1+0.038*np.log(xX0)); th2_of=lambda K,p:(1e-3*K/p)**2
L_NEW,L_DAT=th2_of(KSI,1.1),th2_of(1.87,1.1)
def lsq(z,v,w):
    S=w.sum();Sz=(w*z).sum();Szz=(w*z*z).sum();D=S*Szz-Sz**2
    b=(S*(w*z*v).sum()-Sz*(w*v).sum())/D; a=((w*v).sum()-b*Sz)/S; return a,b
def jac(hh,mx,my):
    ### corrected = measured + J p; u,v = position on the chip relative to its centre; tilt_u: z shift = tilt_u*u, tilt_v: z shift = tilt_v*v
    ch=int(hh[hc["chip"]]); xc,yc=CEN[ch]; u=hh[hc["x"]]-xc; v=hh[hc["y"]]-yc
    return ch,np.array([1,0,-v,-mx,-mx*u,-mx*v]),np.array([0,1,u,-my,-my*u,-my*v])
def Cg(z):
    n=len(z); C=np.zeros((n,n))
    for k in range(n): v=(z-z[k])*(np.arange(n)>k); C+=np.outer(v,v)
    return C
def fit_align(trs,chips,use,th2=0.,axes=(0,1)):
    ### linearised per-chip alignment, weights V^-1 (I - projection) with V = diag(e^2)+th2*C; gauge as before (9 weak modes for 6 dof)
    idx={c:i for i,c in enumerate(chips)}; k=len(use); n=k*len(chips); Am=np.zeros((n,n)); b=np.zeros(n)
    for h in trs:
        z=h[:,hc["z"]]; X=np.c_[np.ones(len(z)),z]; Cm=Cg(z)
        _,mx=lsq(z,h[:,hc["x"]],1/h[:,hc["ex"]]**2); _,my=lsq(z,h[:,hc["y"]],1/h[:,hc["ey"]]**2)
        Js=[jac(hh,mx,my) for hh in h]
        for ax in axes:
            e=h[:,hc["ex" if ax==0 else "ey"]]; Vi=np.linalg.inv(np.diag(e**2)+th2*Cm); Mm=Vi-Vi@X@np.linalg.solve(X.T@Vi@X,X.T@Vi)
            J=np.zeros((len(z),n))
            for r,(ch,Jx,Jy) in enumerate(Js): J[r,k*idx[ch]:k*idx[ch]+k]=(Jx if ax==0 else Jy)[use]
            Am+=J.T@Mm@J; b+=-J.T@Mm@h[:,hc["x" if ax==0 else "y"]]
    zz=np.array([ZC[c] for c in chips],float); zz-=zz.mean(); C=[]
    for j,q in enumerate(use):
        r=np.zeros(n); r[j::k]=1; C.append(r)
        if(q in (0,1,3)): r=np.zeros(n); r[j::k]=zz; C.append(r)
    _,_,Vt=np.linalg.svd(np.array(C)); N=Vt[len(C):].T
    p=N@np.linalg.solve(N.T@Am@N,N.T@b); e=np.sqrt(np.diag(N@np.linalg.inv(N.T@Am@N)@N.T))
    P=np.zeros((len(chips),NP)); E=np.zeros((len(chips),NP))
    for j,q in enumerate(use): P[:,q]=p[j::k]; E[:,q]=e[j::k]
    return P,E
def apply(trs,chips,P):
    idx={c:i for i,c in enumerate(chips)}; out=[]
    for h in trs:
        h=h.copy(); z=h[:,hc["z"]]
        _,mx=lsq(z,h[:,hc["x"]],1/h[:,hc["ex"]]**2); _,my=lsq(z,h[:,hc["y"]],1/h[:,hc["ey"]]**2)
        for r in range(len(h)):
            ch,Jx,Jy=jac(h[r],mx,my); h[r,hc["x"]]+=Jx@P[idx[ch]]; h[r,hc["y"]]+=Jy@P[idx[ch]]
        out.append(h)
    return out
def gls(Y,Er,Zs,th2):
    n=Zs.shape[1]; Cm=np.array([Cg(z) for z in Zs])
    V=Er[:,:,None]**2*np.eye(n)[None]+th2*Cm; X=np.stack([np.ones_like(Zs),Zs],-1); Vi=np.linalg.inv(V); Fi=np.linalg.inv(np.einsum('nji,njk,nkl->nil',X,Vi,X))
    par=np.einsum('nij,nkj,nkl,nl->ni',Fi,X,Vi,Y); r=Y-np.einsum('nij,nj->ni',X,par)
    Cr=V-np.einsum('nij,njk,nlk->nil',X,Fi,X); return np.einsum('ni,nij,nj->n',r,Vi,r), r/np.sqrt(np.einsum('nii->ni',Cr)), par[:,1]
def rs(x): return 1.4826*np.median(np.abs(x-np.median(x)))
def evaluate(trs,th2=L_NEW):
    Z=np.array([h[:,hc["z"]] for h in trs]); cx,px,mx=gls(np.array([h[:,hc["x"]] for h in trs]),np.array([h[:,hc["ex"]] for h in trs]),Z,th2)
    cy,py,my=gls(np.array([h[:,hc["y"]] for h in trs]),np.array([h[:,hc["ey"]] for h in trs]),Z,th2); return (cx+cy)/6,px,py,mx,my
def cv_align(sel,use,th2=0.,fitsel=None):
    ### fit on even tracks, apply to odd and vice versa (per stave); fitsel restricts the tracks used in the FIT only
    out=[None]*len(TR); Ps={}
    for s,chips in CHIPS.items():
        ii=np.nonzero(sel&(STV==s))[0]; ev,od=ii[0::2],ii[1::2]
        for fit_i,app_i,tag in ((ev,od,"e"),(od,ev,"o")):
            fi=fit_i if fitsel is None else fit_i[fitsel[fit_i]]
            P,E=fit_align([TR[i] for i in fi],chips,use,th2); Ps[(s,tag)]=(P,E)
            for i,h in zip(app_i,apply([TR[i] for i in app_i],chips,P)): out[i]=h
    return out,Ps
def line(nm,trs,sel):
    c,px,py,_,_=evaluate([trs[i] for i in np.nonzero(sel)[0]]); f=FOUND[sel]
    print(f"  {nm:52s} all: >3 {np.mean(c>3):.3f} median {np.median(c):.2f} pulls {rs(px.ravel()):.2f}/{rs(py.ravel()):.2f} | "
          f"HT500-found: >3 {np.mean(c[f]>3):.3f} median {np.median(c[f]):.2f} pulls {rs(px[f].ravel()):.2f}/{rs(py[f].ravel()):.2f}",flush=True)
    return c
ALL=np.ones(len(TR),bool)
print(f"HT20/mp3 single-stave 5-hit tracks: {len(TR)} (stave0 {np.sum(STV==0)}, stave1 {np.sum(STV==1)}); lens for the evaluation: theta0 {1e3*np.sqrt(L_NEW):.3f} mrad")
print("\n(1) staged per-chip alignment models, cross-validated, evaluated with the current fit setting:")
line("no alignment",TR,ALL)
V={}
for nm,use,th2 in (("in-plane dx,dy,rot (reco model), errors-only weights",[0,1,2],0.),
                   ("in-plane, theta2 at 1.1 GeV weights (reco now)",[0,1,2],L_NEW),
                   ("in-plane, data-implied theta2 weights",[0,1,2],L_DAT),
                   ("in-plane + dz, errors-only",[0,1,2,3],0.),
                   ("in-plane + tilts (no dz), errors-only",[0,1,2,4,5],0.),
                   ("all 6, errors-only",[0,1,2,3,4,5],0.),
                   ("all 6, theta2 at 1.1 GeV weights",[0,1,2,3,4,5],L_NEW),
                   ("all 6, data-implied theta2 weights",[0,1,2,3,4,5],L_DAT)):
    trs,Ps=cv_align(ALL,use,th2); V[nm]=(trs,Ps); line(nm,trs,ALL)
c6=evaluate(V["all 6, errors-only"][0])[0]; c0=evaluate(TR)[0]; SEL3=c0<3
print(f"  -- alignment sample as in the config (chi2dofalgnrange 0.001-3 on the unaligned track): {SEL3.sum()} of {len(TR)} tracks")
for nm,use,th2 in (("in-plane, chi2<3 sample, errors-only weights",[0,1,2],0.),("in-plane, chi2<3 sample, 1.1 GeV weights",[0,1,2],L_NEW),
                   ("in-plane + dz, chi2<3 sample, 1.1 GeV weights",[0,1,2,3],L_NEW),("all 6, chi2<3 sample, 1.1 GeV weights",[0,1,2,3,4,5],L_NEW),
                   ("in-plane, HT500-found sample, 1.1 GeV weights",[0,1,2],L_NEW),("in-plane + dz, HT500-found sample, 1.1 GeV weights",[0,1,2,3],L_NEW)):
    fs=SEL3 if "chi2<3" in nm else FOUND
    trs,Ps=cv_align(ALL,use,th2,fitsel=fs); V[nm]=(trs,Ps); line(nm,trs,ALL)
trs,Ps=cv_align(ALL,[0,1,2,3,4,5],0.,fitsel=FOUND); V["fit on HT500-found only"]=(trs,Ps); line("all 6, fitted on the HT500-found tracks only",trs,ALL)
trs,Ps=cv_align(ALL,[0,1,2,3,4,5],0.,fitsel=c6<1); V["fit on chi2<1 only"]=(trs,Ps); line("all 6, fitted on tracks with chi2/ndof<1 only",trs,ALL)
### per-run alignment (time dependence)
out=[None]*len(TR)
for r in np.unique(RUN):
    trs,_=cv_align(RUN==r,[0,1,2,3],L_NEW,fitsel=FOUND)
    for i in np.nonzero(RUN==r)[0]: out[i]=trs[i]
line("in-plane + dz, HT500-found, fitted separately for every run",out,ALL)
### the tail on its own: does a refit on the tail tracks alone remove their chi2?
base=V["all 6, errors-only"][0]; tail=c6>3
TRsave=TR; TR=base; trs,_=cv_align(tail,[0,1,2,3,4,5],0.); TR=TRsave
ct=evaluate([trs[i] for i in np.nonzero(tail)[0]])[0]
print(f"  tail tracks (chi2/ndof>3 after all-6): N={tail.sum()}, median chi2/ndof {np.median(c6[tail]):.2f} -> {np.median(ct):.2f} after a 6-dof refit on the tail alone "
      f"(cross-validated); still >3: {np.mean(ct>3):.3f}")
### (2) constants: weighting variants vs the errors-only reference, in units of the empirical (even/odd) error
print("\n(2) alignment constants: even/odd half difference = empirical error; shifts between weighting variants")
def full(Ps): return {s:(Ps[(s,"e")][0]+Ps[(s,"o")][0])/2 for s in CHIPS}
def emp(Ps): return {s:np.abs(Ps[(s,"e")][0]-Ps[(s,"o")][0])/2 for s in CHIPS}
ref=V["all 6, errors-only"][1]; R0=full(ref); EE=emp(ref)
print("  empirical error per half-sample average (RMS over chips): "+"  ".join(f"{PN[q]} {SC[q]*np.sqrt(np.mean(np.r_[EE[0][:,q],EE[1][:,q]]**2)):.2f}" for q in range(NP)))
print("  formal error (one half):                               "+"  ".join(f"{PN[q]} {SC[q]*np.sqrt(np.mean(np.r_[ref[(0,'e')][1][:,q],ref[(1,'e')][1][:,q]]**2)):.2f}" for q in range(NP)))
for nm in ("all 6, theta2 at 1.1 GeV weights","all 6, data-implied theta2 weights","fit on HT500-found only","fit on chi2<1 only"):
    R=full(V[nm][1]); dlt=np.r_[R[0]-R0[0],R[1]-R0[1]]
    print(f"  {nm:40s} max |shift| vs errors-only: "+"  ".join(f"{PN[q]} {SC[q]*np.abs(dlt[:,q]).max():.2f}" for q in range(NP)))
Ri=full(V["in-plane dx,dy,rot (reco model), errors-only weights"][1]); Rn=full(V["in-plane, theta2 at 1.1 GeV weights (reco now)"][1]); dl=np.r_[Rn[0]-Ri[0],Rn[1]-Ri[1]]
Ei=emp(V["in-plane dx,dy,rot (reco model), errors-only weights"][1])
print("  in-plane model: 1.1 GeV weights vs errors-only, max |shift|: "+"  ".join(f"{PN[q]} {SC[q]*np.abs(dl[:,q]).max():.2f}" for q in range(3))
      +" | empirical error "+"  ".join(f"{PN[q]} {SC[q]*np.sqrt(np.mean(np.r_[Ei[0][:,q],Ei[1][:,q]]**2)):.2f}" for q in range(3)))
for tag in ("in-plane + dz, HT500-found sample, 1.1 GeV weights","in-plane, chi2<3 sample, 1.1 GeV weights"):
    Pc=V[tag][1]; Ec=emp(Pc); print(f"  {tag}: empirical error (RMS over chips) "+"  ".join(f"{PN[q]} {SC[q]*np.sqrt(np.mean(np.r_[Ec[0][:,q],Ec[1][:,q]]**2)):.2f}" for q in range(4)))
Pc=V["in-plane + dz, HT500-found sample, 1.1 GeV weights"][1]; Rc=full(Pc)
print("  dz from the HT500-found tracks (1.1 GeV weights) [um]: "+" | ".join(f"stave {s}: "+" ".join(f"chip{c} {1e3*Rc[s][i,3]:+.0f}" for i,c in enumerate(CHIPS[s])) for s in CHIPS))
print("  in-plane constants of that fit: max |dx| %.2f um, max |dy| %.2f um, max |rot| %.2f mrad"%tuple(SC[q]*max(np.abs(Rc[0][:,q]).max(),np.abs(Rc[1][:,q]).max()) for q in range(3)))
print("\n(3) all-6 constants, all tracks, errors-only (average of the two halves), single even/odd half difference in brackets:")
for s,chips in CHIPS.items():
    for ci,c in enumerate(chips):
        print(f"  stave {s} chip {c} (z={ZC[c]:5.1f}): "+"  ".join(f"{PN[q]} {SC[q]*R0[s][ci,q]:+7.2f}({SC[q]*EE[s][ci,q]:.2f})" for q in range(NP)))
### dz measured from x alone and from y alone
print("  dz from the x residuals alone vs the y residuals alone [um], HT500-found tracks (in-plane dx/rot or dy/rot + dz):")
for s,chips in CHIPS.items():
    trs=[TR[i] for i in np.nonzero((STV==s)&FOUND)[0]]
    Px,Ex=fit_align(trs,chips,[0,2,3],0.,axes=(0,)); Py,Ey=fit_align(trs,chips,[1,2,3],0.,axes=(1,))
    print(f"    stave {s}: x "+" ".join(f"{1e3*a:+6.1f}" for a in Px[:,3])+"  | y "+" ".join(f"{1e3*a:+6.1f}" for a in Py[:,3]))
### tail fraction vs slope, position, run (after all-6)
_,_,_,mx,my=evaluate(base); xm=np.array([h[2,hc["x"]] for h in base]); ym=np.array([h[2,hc["y"]] for h in base])
def prof(nm,v,edges):
    print(f"  tail fraction vs {nm}: "+" ".join(f"[{a:g},{b:g}) {np.mean(c6[(v>=a)&(v<b)]>3):.2f}(n={((v>=a)&(v<b)).sum()})" for a,b in zip(edges[:-1],edges[1:])))
print("\n(4) where the tail is (after all-6, current fit setting):")
prof("|m_x|",np.abs(mx),[0,0.025,0.05,0.075,0.1,0.2]); prof("|m_y|",np.abs(my),[0,0.05,0.1,0.15,0.2,0.4])
for s in CHIPS:
    ss=STV==s; qx=np.quantile(xm[ss],[0,1/3,2/3,1]); qx[-1]+=1; qy=np.quantile(ym[ss],[0,1/3,2/3,1]); qy[-1]+=1
    print(f"  stave {s}: x terciles "+" ".join(f"{np.mean(c6[ss&(xm>=a)&(xm<b)]>3):.2f}" for a,b in zip(qx[:-1],qx[1:]))
          +" | y terciles "+" ".join(f"{np.mean(c6[ss&(ym>=a)&(ym<b)]>3):.2f}" for a,b in zip(qy[:-1],qy[1:])))
WY=np.array([h[:,hc["nx"]] for h in base])
print(f"  share of y clusters wider than 1 pixel vs |m_y|: "+" ".join(f"{np.mean(WY[(np.abs(my)>=a)&(np.abs(my)<b)]>=2):.2f}" for a,b in zip([0,0.05,0.1,0.15,0.2],[0.05,0.1,0.15,0.2,0.4])))
flat=(np.abs(mx)<0.05)&(np.abs(my)<0.05); steep=(np.abs(mx)>=0.1)|(np.abs(my)>=0.2)
print(f"  near-perpendicular tracks (|m_x|,|m_y|<0.05, residual of any z error < 0.05*dz): tail {np.mean(c6[flat]>3):.2f} (n={flat.sum()}), median {np.median(c6[flat]):.2f}; steep: tail {np.mean(c6[steep]>3):.2f} (n={steep.sum()})")
Ph=V["fit on HT500-found only"][1]; Eh=emp(Ph); Rh=full(Ph)
print("  all-6 fitted on HT500-found: empirical error (RMS over chips) "+"  ".join(f"{PN[q]} {SC[q]*np.sqrt(np.mean(np.r_[Eh[0][:,q],Eh[1][:,q]]**2)):.2f}" for q in range(NP)))
print("  its tilts [mrad]: tilt_u "+" ".join(f"{1e3*v:+.1f}" for v in np.r_[Rh[0][:,4],Rh[1][:,4]])+" | tilt_v "+" ".join(f"{1e3*v:+.1f}" for v in np.r_[Rh[0][:,5],Rh[1][:,5]]))
print("  its dz [um]: "+" ".join(f"{1e3*v:+.0f}" for v in np.r_[Rh[0][:,3],Rh[1][:,3]]))
Pd=V["in-plane + dz, HT500-found sample, 1.1 GeV weights"]; trs=Pd[0]
Z=np.array([h[:,hc["z"]] for h in trs]); rr={}
for ax,vc,ec in ((0,"x","ex"),(1,"y","ey")):
    Y=np.array([h[:,hc[vc]] for h in trs]); E_=np.array([h[:,hc[ec]] for h in trs]); _,_,_=0,0,0
    W=1/E_**2; S=W.sum(1); Sz=(W*Z).sum(1); Szz=(W*Z*Z).sum(1); D=S*Szz-Sz**2; b=(S*(W*Z*Y).sum(1)-Sz*(W*Y).sum(1))/D; a=((W*Y).sum(1)-b*Sz)/S; rr[ax]=Y-(a[:,None]+b[:,None]*Z)
dev=[]
for r in np.unique(RUN):
    for s in CHIPS:
        for j in range(5):
            for ax in (0,1):
                v=rr[ax][(RUN==r)&(STV==s),j]; med=np.median(v); err=1.2533*rs(v)/np.sqrt(len(v)); dev.append((r,s,j,ax,1e3*med,1e3*err))
dev=np.array(dev); pul=dev[:,4]/dev[:,5]
print(f"\n  drift check (after the global HT500-found alignment): median biased residual per run, chip and axis: {len(dev)} values, "
      f"largest |median| {np.abs(dev[:,4]).max():.2f} um, RMS of median/error {np.sqrt(np.mean(pul**2)):.2f} (1 = no drift), |median/error|>3: {np.sum(np.abs(pul)>3)}")
print("  tail fraction per run: "+" ".join(f"{r}: {np.mean(c6[RUN==r]>3):.2f}" for r in np.unique(RUN)))
### figure: dz seen directly. residual after the in-plane+dz fit with the dz part NOT applied, vs the track slope, per chip;
### line = the same profile of the residual that the fitted dz predicts (dz shifts the hit by -m*dz, the line fit absorbs part)
fig,axs=plt.subplots(2,5,figsize=(15,5.6),sharey=True); trsall=[]
for s,chips in CHIPS.items():
    ii=np.nonzero(STV==s)[0]; trs=[TR[i] for i in ii]; P,_=fit_align([TR[i] for i in ii if FOUND[i]],chips,[0,1,2,3],L_NEW); P0=P.copy(); P0[:,3]=0
    al=apply(trs,chips,P0); Z=np.array([h[:,hc["z"]] for h in al])
    for ax_i,(vc,ec,mcol) in enumerate((("x","ex",0),("y","ey",1))):
        Y=np.array([h[:,hc[vc]] for h in al]); W=1/np.array([h[:,hc[ec]] for h in al])**2
        S=W.sum(1); Sz=(W*Z).sum(1); Szz=(W*Z*Z).sum(1); D=S*Szz-Sz**2
        def resid(Yv):
            b=(S*(W*Z*Yv).sum(1)-Sz*(W*Yv).sum(1))/D; a=((W*Yv).sum(1)-b*Sz)/S; return Yv-(a[:,None]+b[:,None]*Z),b
        r,m=resid(Y)   ### the uncorrected hit is x_true + m*dz
        rp,_=resid(m[:,None]*np.array([[P[chips.index(int(c)),3] for c in h[:,hc["chip"]]] for h in al]))
        edges=np.quantile(m,np.linspace(0,1,11)); mc=0.5*(edges[1:]+edges[:-1])
        for j in range(5):
            a=axs[s,j]; ch=int(al[0][j,hc["chip"]])
            pr=[np.mean(r[(m>=lo)&(m<hi),j])*1e3 for lo,hi in zip(edges[:-1],edges[1:])]; pe=[np.std(r[(m>=lo)&(m<hi),j])*1e3/np.sqrt(((m>=lo)&(m<hi)).sum()) for lo,hi in zip(edges[:-1],edges[1:])]
            pp=[np.mean(rp[(m>=lo)&(m<hi),j])*1e3 for lo,hi in zip(edges[:-1],edges[1:])]
            col="C0" if ax_i==0 else "C3"
            a.errorbar(mc,pr,pe,fmt="o" if ax_i==0 else "s",ms=3.5,color=col,label=f"{vc} residual vs $m_{vc}$")
            a.plot(mc,pp,"-",color=col,lw=1.2)
            if(ax_i==1): a.set_title(f"stave {s}, chip {ch}: dz = {1e3*P[chips.index(ch),3]:+.0f} $\\mu$m",fontsize=9); a.axhline(0,color="k",lw=0.5); a.grid(alpha=0.3)
            if(s==1): a.set_xlabel("track slope")
for a in axs[:,0]: a.set_ylabel("mean biased residual [$\\mu$m]")
axs[0,0].legend(fontsize=7.5,loc="lower left"); fig.text(0.5,0.005,"all single-stave 5-hit tracks; points: data after the in-plane alignment (dx, dy, rotation), dz not applied; lines: what the dz fitted on the HT500-found tracks predicts",ha="center",fontsize=9)
fig.tight_layout(rect=(0,0.03,1,1)); fig.savefig(OUT+"/fig_dz_vs_slope.pdf"); fig.savefig(OUT+"/fig_dz_vs_slope.png",dpi=110)
print("\nwrote",OUT+"/fig_dz_vs_slope.pdf")
