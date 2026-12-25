from step2_common import *
import json,time
from scipy.stats import chi2 as CHI2, kstest
from scipy.optimize import brentq
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
### 13 Dec, for the simulation section of the note and the momentum figure:
### (1) the spectrum at the detector (spectrum.py; before 13 Dec: Eq. (4) above 0.15 GeV), and the fraction of simulated muons whose track passes chi2/dof<3 (fit at 2.4 GeV), vs p
### (2) closure test with an independent generator: every muon is propagated in 3D from its first hit, with a random kink at every layer of
###     the fit's list (Highland, two perpendicular directions), straight in between; the hits get 5 um Gaussian errors. the fit is the reco's
###     (5 um, 2.4 GeV). with p fixed at 2.4 GeV the chi2/dof must follow the chi2 distribution and the pulls N(0,1). the generator does not use
###     the covariance matrix of the fit (scattering_structure), only the list of layers (MSLayers).
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,GR,B,O,A_,LG="#191919","#666666","#257de0","#f47230","#00b894","#e3e3e3"; OUT=P+"/notes/eli_cosmics_pulls_chi2/"
MMU=.10566; t0=time.time()
from spectrum import Spectrum,theta_scale,PG
### 13 Dec: momenta at the detector under the 2 m concrete ceiling, at the angle of each track (spectrum.py); figure (a) also shows the open sky
SPC=Spectrum(); SP0=Spectrum(0.)
w68=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
T=load(FIN["all"]); N=len(T); G=[]
for t in T:
    ds,X,L=hits(t); CC,M=weights(X,L); st=[stave(c) for c in ds]; z=X[:,2]; dz=z-z.mean()
    G.append(dict(X=X,L=L,CC=CC,M=M,n=len(X),cross=len(set(st))==2,ch=np.array([int(c[7:]) for c in ds]),m=((dz*X[:,0]).sum()/(dz**2).sum(),(dz*X[:,1]).sum()/(dz**2).sum())))
COS=np.array([1/np.sqrt(1+g["m"][0]**2+g["m"][1]**2) for g in G]); cross=np.array([g["cross"] for g in G]); ndof=np.array([2*g["n"]-4 for g in G]); print(N,"tracks",cross.sum(),"cross",flush=True)
def propagate(g,pp,r):
    ### true crossing points (x,y) at the hits of track g for one muon of momentum pp [GeV]
    z=g["X"][:,2]-g["X"][0,2]; L=g["L"]; o=np.argsort(L.z,kind="stable"); zl,t=L.z[o],L.xX0[o]
    th=.0136/(pp*pp/np.sqrt(pp**2+MMU**2))*np.sqrt(t)*(1+.038*np.log(L.xX0.sum()))
    u=np.array([g["m"][0],g["m"][1],1.]); u/=np.linalg.norm(u); pos=np.zeros(2); zc=0.; out=np.zeros((len(z),2)); j=0
    for i,zi in enumerate(z):
        while j<len(zl) and zl[j]<zi:   ### the layers before this hit; a layer at the hit itself acts after it
            pos+=u[:2]/u[2]*(zl[j]-zc); zc=zl[j]
            a=np.cross(u,[1.,0,0]); a/=np.linalg.norm(a); b=np.cross(u,a); u=u+th[j]*(r.normal()*a+r.normal()*b); u/=np.linalg.norm(u); j+=1
        pos+=u[:2]/u[2]*(zi-zc); zc=zi; out[i]=pos
    return out
def explicit(pfix,rep,seed,loo=True):
    r=np.random.default_rng(seed); c2=[]; H=[]
    for k in range(rep):
        P_=np.full(N,pfix) if pfix else SPC.draw(r,COS)
        for it,(g,pp) in enumerate(zip(G,P_)):
            h=propagate(g,pp,r)+r.normal(scale=SIG,size=(g["n"],2)); x,y=h[:,0],h[:,1]; n=g["n"]
            c2.append((x@g["M"][0]@x+y@g["M"][1]@y)/(2*n-4))
            if loo:
                rx,ry,vx,vy=mle_fit.loo_residuals(x,y,g["X"][:,2],[SIG]*n,[SIG]*n,g["L"],TH2); e=np.isin(g["ch"],[0,4,5,9])
                H.append(np.column_stack([np.full(n,it),g["ch"],e,np.full(n,g["cross"]),rx,ry,rx/np.sqrt(SIG**2+vx),ry/np.sqrt(SIG**2+vy)]))
    return np.array(c2).reshape(rep,N),(np.vstack(H) if loo else None)
def covariance(rep,seed):
    ### the generator of the note's simulation (step2_perf.py): hits from V = sigma^2 + theta^2(p) C, momentum stored
    r=np.random.default_rng(seed); c2=np.zeros((rep,N)); PP=np.zeros((rep,N))
    for k in range(rep):
        PP[k]=SPC.draw(r,COS); s=theta_scale(PP[k],PFIT)
        for it,(g,f) in enumerate(zip(G,s)):
            n=g["n"]; h=[np.linalg.cholesky(np.eye(n)*SIG**2+TH2*f**2*C)@r.normal(size=n) for C in g["CC"]]
            c2[k,it]=(h[0]@g["M"][0]@h[0]+h[1]@g["M"][1]@h[1])/(2*n-4)
    return c2,PP
cA,hA=explicit(PFIT,12,1)   ### 15 Dec: closure at the fit's momentum, 2.2 GeV; print("closure done %.0fs"%(time.time()-t0),flush=True)
cB,hB=explicit(None,2,2); print("explicit spectrum done %.0fs"%(time.time()-t0),flush=True)
cC,pC=covariance(10,3); print("covariance generator done %.0fs"%(time.time()-t0),flush=True)
perf=np.load(S+"/perf_step2.npz"); hit=perf["hit"]; simc=perf["simc_50_10"]; simh=perf["simh_50_10"]; trk=perf["trk"]
### numbers
J={"N":N,"ncross":int(cross.sum())}
### exact median of chi2/ndof for a mixture of tracks: mean over tracks of the cdf = 1/2
xmed=lambda nd:brentq(lambda x:np.mean(CHI2.cdf(x*nd,nd))-.5,.3,2.)
def chi2nums(c,m):
    v=c[:,m].ravel(); return dict(median=float(np.median(v)),f3=float(np.mean(v>3)),f5=float(np.mean(v>5)),mean=float(v.mean()))
for nm,m in (("single",~cross),("cross",cross)):
    nd=np.tile(ndof[m],cA.shape[0]); v=cA[:,m].ravel()
    ### expected under the chi2 distribution: P(chi2/ndof<x) averaged over the tracks' ndof
    J[nm]={"closure":chi2nums(cA,m),"closure_ks_p":float(kstest(CHI2.cdf(v*nd,nd),"uniform").pvalue),
           "expected_median":float(xmed(ndof[m])),
           "expected_f3":float(np.mean(CHI2.sf(3*ndof[m],ndof[m]))),"expected_f5":float(np.mean(CHI2.sf(5*ndof[m],ndof[m]))),
           "explicit_spectrum":chi2nums(cB,m),"covariance_spectrum":chi2nums(cC,m),"note_simulation":chi2nums(simc,trk[:,1]==int(nm=="cross"))}
def pullnums(H,cr):
    o={}
    for cn,cm in (("middle",H[:,2]==0),("end",H[:,2]==1)):
        s=H[(H[:,3]==cr)&cm]; o[cn]=dict(hits=int(len(s)),res_x=1e3*w68(s[:,4]),res_y=1e3*w68(s[:,5]),pull_x=w68(s[:,6]),pull_y=w68(s[:,7]),pull_std_x=float(s[:,6].std()),pull_std_y=float(s[:,7].std()),pull_mean_x=float(s[:,6].mean()),pull_mean_y=float(s[:,7].mean()))
    per=[(int(k),round(w68(H[(H[:,3]==cr)&(H[:,1]==k),6]),3),round(w68(H[(H[:,3]==cr)&(H[:,1]==k),7]),3)) for k in range(10)]
    o["perchip_pull_width"]=per; return o
for nm,cr in (("single",0),("cross",1)):
    J[nm]["pulls_closure"]=pullnums(hA,cr); J[nm]["pulls_explicit_spectrum"]=pullnums(hB,cr)
    ### the note's simulation (covariance generator, step2_perf.py), same classes: hit columns it, chip, ..., sim rx ry px py
    hc=trk[hit[:,0].astype(int),1]==cr; e=np.isin(hit[:,1],[0,4,5,9]); o={}
    for cn,cm in (("middle",~e),("end",e)):
        s=simh[:,hc&cm,:].reshape(-1,4); o[cn]=dict(res_x=1e3*w68(s[:,0]),res_y=1e3*w68(s[:,1]),pull_x=w68(s[:,2]),pull_y=w68(s[:,3]))
    J[nm]["pulls_note_simulation"]=o
### momentum filter
pf=pC.ravel(); kc=(cC<3).ravel(); crr=np.tile(cross,cC.shape[0])
J["filter"]={nm:[float(np.mean(kc[m&(pf>=a)&(pf<b)])) for a,b in ((0,.5),(.5,1),(1,PFIT),(PFIT,1e9))] for nm,m in (("all",crr|~crr),("single",~crr),("cross",crr))}
J["filter_median_p_kept"]=float(np.median(pf[kc])); J["median_p_all"]=float(np.median(pf))
J["spectrum"]=SPC.numbers(COS); J["spectrum_open_sky"]=SP0.numbers(COS)
json.dump(J,open(S+"/numbers_simulation.json","w"),indent=1,default=float)
print(json.dumps(J,indent=1,default=lambda v:round(float(v),4))[:6000])

### figure: momentum spectrum and the momentum filter of the chi2 cut
fig,ax=plt.subplots(1,2,figsize=(7.1,2.6),gridspec_kw=dict(left=.075,right=.985,bottom=.17,top=.88,wspace=.25))
a=ax[0]; y0=PG*SP0.mixture(COS); yy=PG*SPC.mixture(COS)
a.plot(PG,y0,color=GR,lw=1.2,ls=(0,(4,2)),label="open sky")
a.plot(PG,yy,color=B,lw=1.6,label="under 2 m of concrete (used)")
for k,lb,ha,dx in (("q10","10%","right",.9),("median","median","center",1.),("q90","90%","left",1.12)):
    v=J["spectrum"][k]; yv=np.interp(v,PG,yy); a.plot([v,v],[0,yv],color=INK,lw=.9,ls=(0,(3,2)))
    a.text(v*dx,(.385 if k=="median" else yv+.025),f"{lb}\n{v:.2f} GeV",ha=ha,va="bottom",fontsize=6.8,color=INK)
a.set_xscale("log"); a.set_xlim(.03,150); a.set_ylim(0,.62); a.set_xlabel("muon momentum p [GeV]"); a.set_ylabel("fraction of muons per unit of ln p")
a.legend(frameon=False,fontsize=6.8,loc="upper left"); a.set_title("(a) momentum at the detector",loc="left",fontsize=8.5,weight="bold")
a=ax[1]; be=np.geomspace(.03,100,36); bc=np.sqrt(be[1:]*be[:-1])
for nm,mm,col in (("single-stave tracks",~crr,B),("cross-stave tracks",crr,O)):
    i=np.digitize(pf[mm],be)-1; ok=(i>=0)&(i<len(bc)); fr=np.bincount(i[ok],kc[mm][ok],len(bc))/np.maximum(np.bincount(i[ok],minlength=len(bc)),1)
    a.plot(bc,fr,"o-",ms=3,lw=1.2,color=col,label=nm)
a.axvline(PFIT,color=GR,lw=.9,ls=(0,(3,2))); a.text(PFIT*1.15,.42,f"{PFIT:.1f} GeV,\nassumed\nin the fit",fontsize=6.8,color=GR,ha="left",va="top")
a.set_xscale("log"); a.set_xlim(.03,150); a.set_ylim(0,1.04); a.set_xlabel("muon momentum p [GeV]"); a.set_ylabel(r"fraction with $\chi^2/N_{\rm dof}<3$")
a.grid(axis="y",color=LG,lw=.6); a.set_axisbelow(True); a.legend(frameon=False,loc="center right",fontsize=7)
a.set_title("(b) simulation: kept by the cut",loc="left",fontsize=8.5,weight="bold")
fig.savefig(OUT+"fig_momentum.pdf"); fig.savefig(OUT+"fig_momentum.png",dpi=200)

### figure: closure test
fig,ax=plt.subplots(1,3,figsize=(7.1,2.6),gridspec_kw=dict(left=.075,right=.99,bottom=.17,top=.88,wspace=.3))
bn=np.linspace(0,4,61); xs=np.linspace(.001,4,400)
for a,(nm,mm,ttl) in zip(ax[:2],(("single",~cross,"(a) single-stave, $N_{\\rm dof}$ = 6"),("cross",cross,"(b) cross-stave, $N_{\\rm dof}$ = 6 to 16"))):
    nd=ndof[mm]; dens=np.mean([CHI2.pdf(xs*k,k)*k for k in nd[::max(1,len(nd)//2000)]],0)
    a.stairs(np.histogram(cA[:,mm].ravel(),bn,density=True)[0],bn,color=B,lw=1.5,label=f"p = {PFIT:.1f} GeV: median {np.median(cA[:,mm]):.2f}")
    a.stairs(np.histogram(cB[:,mm].ravel(),bn,density=True)[0],bn,color=O,lw=1.3,label=f"p at the detector: median {np.median(cB[:,mm]):.2f}")
    a.plot(xs,dens,color=INK,lw=1.,ls=(0,(4,2)),label=r"$\chi^2$ distribution: "+f"{xmed(nd):.2f}",zorder=3)
    a.set_xlim(0,4); a.set_ylim(0,1.3); a.set_xlabel(r"$\chi^2/N_{\rm dof}$"); a.set_title(ttl,loc="left",fontsize=8.5,weight="bold"); a.legend(frameon=False,fontsize=6.6,loc="upper right")
ax[0].set_ylabel("tracks (normalised)")
a=ax[2]; bp=np.linspace(-5,5,81); gx=np.linspace(-5,5,300)
for k,col,lb in ((6,B,"x"),(7,O,"y")):
    v=hA[:,k]; a.stairs(np.histogram(v,bp,density=True)[0],bp,color=col,lw=1.3,label=f"pull {lb}: width {w68(v):.3f}")
a.plot(gx,np.exp(-gx**2/2)/np.sqrt(2*np.pi),color=INK,lw=1.,ls=(0,(4,2)),label="Gaussian, width 1")
a.set_yscale("log"); a.set_ylim(1e-4,1); a.set_xlim(-5,5); a.set_xlabel("pull (all hits)"); a.legend(frameon=False,fontsize=6.6,loc="lower center")
a.set_title(f"(c) pulls, p = {PFIT:.1f} GeV",loc="left",fontsize=8.5,weight="bold")
fig.savefig(OUT+"fig_sim_closure.pdf"); fig.savefig(OUT+"fig_sim_closure.png",dpi=200)
print("done %.0fs"%(time.time()-t0))
