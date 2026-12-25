### figures for the note (HT500/mp9 cosmics, single-stave 5-hit tracks)
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
RES="/private/tmp/claude-501/s/118996329043/scratchpad/res/"; OUT=sys.argv[2]
exec(open(RES+"ana6.py").read().split("def show(")[0])
pmin,K,cx1,cx2,cy1,cy2=np.load(RES+"msfit_best.npy")
def toy_raw(K,pmin,c,nrep=4,seed=11):
    rng=np.random.default_rng(seed); n=len(Z)
    Zr=np.tile(Z,(nrep,1)); Er={0:np.tile(EX,(nrep,1)),1:np.tile(EY,(nrep,1))}; Wr={0:np.tile(WX,(nrep,1)),1:np.tile(WY,(nrep,1))}
    p=sample_p(n*nrep,pmin,rng); th0=1e-3*K/p; V={}
    for ax in (0,1):
        sig=Er[ax]*np.where(Wr[ax]==1,c[ax][0],c[ax][1]); kick=rng.normal(size=Zr.shape)*th0[:,None]; v=rng.normal(size=Zr.shape)*sig
        for j in range(5):
            for i in range(j): v[:,j]+=kick[:,i]*(Zr[:,j]-Zr[:,i])
        V[ax]=v
    return fitstats(V[0],V[1],Er[0],Er[1],Zr)
best=toy_raw(K,pmin,{0:(cx1,cx2),1:(cy1,cy2)}); noms=toy_raw(0,pmin,{0:(cx1,cx2),1:(cy1,cy2)}); nomodel=toy_raw(0,pmin,{0:(1,1),1:(1,1)})
dat=fitstats(np.array(VX),np.array(VY),EX,EY,Z)
C=np.load(RES+"ht500_chi2.npz"); A=C["A"]; m5=(A[:,0]==5)&(A[:,1]==1); before=(A[m5,3]+A[m5,4])/6; stored=A[m5,2]
plt.rcParams.update({"font.size":11,"axes.labelsize":12,"legend.fontsize":9})
c6=lambda o:(o[0][0]+o[1][0])/6
### fig 1: chi2/ndof shape
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
for a,(hi,nb,logy) in zip(ax,((4,40,False),(15,60,True))):
    bins=np.linspace(0,hi,nb+1); w=bins[1]-bins[0]; xc=0.5*(bins[1:]+bins[:-1]); N=len(before)
    hd,_=np.histogram(c6(dat),bins); a.errorbar(xc,hd,yerr=np.sqrt(hd),fmt="o",ms=3.5,color="k",label="data, after the 6-dof alignment")
    hb,_=np.histogram(before,bins); a.step(xc,hb,where="mid",color="0.55",lw=1.2,label="data, before the alignment")
    g=np.linspace(1e-3,hi,400); a.plot(g,N*w*6*stats.chi2.pdf(6*g,6),"b-",lw=1.6,label=r"$\chi^2_6/6$ (errors as assigned)")
    for o,col,l in ((noms,"tab:orange","toy: resolution $c\\,\\sigma_{\\rm assigned}$, no MS"),(best,"tab:red","toy: $c\\,\\sigma_{\\rm assigned}$ + MS (best fit)")):
        ht,_=np.histogram(c6(o),bins); a.step(xc,ht*N/len(c6(o)),where="mid",color=col,lw=1.6,label=l)
    a.set_xlabel(r"$\chi^2/N_{\rm dof}$ (correct definition, $N_{\rm dof}=6$)"); a.set_ylabel(f"tracks / {w:.2f}")
    if(logy): a.set_yscale("log"); a.set_ylim(0.5,None)
    a.axvline(2/3,color="b",ls=":",lw=1)
ax[0].legend(loc="upper right"); fig.tight_layout(); fig.savefig(OUT+"/fig_chi2_shape.pdf"); plt.close(fig)
### fig 2: quantile ratios
Q=np.array([0.05,0.10,0.25,0.5,0.75,0.9,0.95,0.99])
def qr(c,k): return np.quantile(c/k,Q)/(stats.chi2.ppf(Q,k)/k)
fig,ax=plt.subplots(figsize=(6.2,4.4))
cx,cy=dat[0][0],dat[1][0]; lx=cy<=np.percentile(cy,25); ly=cx<=np.percentile(cx,25)
ax.plot(Q,qr(before*6,6),"s-",color="0.55",label=r"$\chi^2$, before alignment")
ax.plot(Q,qr(cx+cy,6),"o-",color="k",label=r"$\chi^2$, after alignment")
ax.plot(Q,qr(cx[lx],3),"^-",color="tab:blue",label=r"$\chi^2_x$ | $\chi^2_y$ in lowest 25%")
ax.plot(Q,qr(cy[ly],3),"v-",color="tab:green",label=r"$\chi^2_y$ | $\chi^2_x$ in lowest 25%")
bx,by=best[0][0],best[1][0]; blx=by<=np.percentile(by,25); bly=bx<=np.percentile(bx,25)
ax.plot(Q,qr(bx+by,6),"--",color="k",lw=1); ax.plot(Q,qr(bx[blx],3),"--",color="tab:blue",lw=1); ax.plot(Q,qr(by[bly],3),"--",color="tab:green",lw=1)
ax.plot([],[],"--",color="0.3",lw=1,label="toy, best fit (MS + $c$)")
ax.axhline(1,color="0.6",lw=0.8); ax.set_yscale("log"); ax.set_xlabel("quantile"); ax.set_ylabel("observed / expected quantile")
ax.set_yticks([0.5,0.7,1,2,3,5]); ax.set_yticklabels(["0.5","0.7","1","2","3","5"]); ax.legend(loc="upper left"); fig.tight_layout(); fig.savefig(OUT+"/fig_qratio.pdf"); plt.close(fig)
### fig 3: unbiased pull width per plane position
fig,ax=plt.subplots(1,2,figsize=(11,4.0),sharey=True); pos=np.arange(1,6)
for k,(a,lab) in enumerate(zip(ax,"xy")):
    oc=dat[1-k][0]; lo=oc<=np.percentile(oc,25)
    a.plot(pos,[rs(dat[k][1][:,j]) for j in range(5)],"o-k",label="data, all")
    a.plot(pos,[rs(dat[k][1][lo,j]) for j in range(5)],"s-",color="tab:blue",label=f"data, $\\chi^2_{'yx'[k]}$ in lowest 25%")
    bo=best[1-k][0]; blo=bo<=np.percentile(bo,25)
    a.plot(pos,[rs(best[k][1][:,j]) for j in range(5)],"--k",label="toy best fit, all")
    a.plot(pos,[rs(best[k][1][blo,j]) for j in range(5)],"--",color="tab:blue",label="toy best fit, low other $\\chi^2$")
    a.plot(pos,[rs(noms[k][1][:,j]) for j in range(5)],":",color="tab:orange",lw=2,label="toy $c\\,\\sigma$, no MS")
    a.axhline(1,color="0.6",lw=0.8); a.set_xticks(pos); a.set_xlabel("plane position along the track (z order)"); a.set_title(f"unbiased pull, {lab}")
ax[0].set_ylabel("robust width (1.4826 MAD)"); ax[0].legend(loc="upper center",fontsize=8.5); fig.tight_layout(); fig.savefig(OUT+"/fig_pull_position.pdf"); plt.close(fig)
### fig 4: biased vs unbiased pulls (data, before alignment, from ana1)
O=np.load(RES+"ht500_mp9_res.npz"); m=(O["nh"]==5)&(~O["cross"])
fig,ax=plt.subplots(1,2,figsize=(11,4.0))
for k,(a,lab) in enumerate(zip(ax,"xy")):
    mm=m&(O["ax"]==k); bins=np.linspace(-5,5,81)
    b=O["r"][mm]/O["e"][mm]; u=O["ru"][mm]/O["eu"][mm]
    a.hist(b,bins,histtype="step",color="tab:red",lw=1.5,label=f"biased $r/\\sigma$: width {rs(b):.2f}")
    a.hist(u,bins,histtype="step",color="k",lw=1.5,label=f"unbiased $r_u/\\sigma_u$: width {rs(u):.2f}")
    g=np.linspace(-5,5,300); a.plot(g,len(u)*(bins[1]-bins[0])*stats.norm.pdf(g),"b:",label="unit Gaussian")
    a.set_xlabel(f"pull in {lab}"); a.set_title(f"$\\langle\\sqrt{{1-h}}\\rangle$ = {np.mean(np.sqrt(1-O['h'][mm])):.2f} (leverage)"); a.legend(fontsize=8.5)
fig.tight_layout(); fig.savefig(OUT+"/fig_pulls_biased_unbiased.pdf"); plt.close(fig)
### numbers for the text
print("best:",pmin,K,cx1,cx2,cy1,cy2)
for nm,o in (("data",dat),("best",best),("noms",noms),("nomodel",nomodel)):
    c=c6(o); print(f"{nm:8s} HSM {hsm_(c) if 'hsm_' in dir() else 0:.3f} median {np.median(c):.3f} mean {c.mean():.2f} >3 {np.mean(c>3):.3f}")
