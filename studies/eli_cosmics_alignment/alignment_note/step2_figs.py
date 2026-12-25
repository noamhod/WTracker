from step2_common import *
import json
from scipy.stats import gaussian_kde
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
### figures and numbers of the note for the end of step 2: chi2/dof of the populations, residual width vs track slope, the profiles of the
### alignment plots (dy vs x, dy vs y of cross-stave tracks), each as the data are, with a tilt of every chip (test, 2-fold: every track is
### corrected with the tilts fitted on the OTHER half, step2_tilts.py; "tilts1": in step 1 with single-stave tracks, "tilts2": in step 2 with
### all tracks, on top of the rigid move of stave 1) and as a simulated perfect detector expects (step2_perf.py)
### 12 Dec: the tilt curves are no longer drawn in figures 1 and 2 (the tilts are not agreed for the note); figure 3 is not in the note
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,GR,B,O,A_,LG="#191919","#666666","#257de0","#f47230","#00b894","#e3e3e3"; OUT=P+"/notes/eli_cosmics_pulls_chi2/"
T=load(FIN["all"]); N=len(T); w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
mode=lambda c:(lambda x,s:x[gaussian_kde(np.r_[s,-s],bw_method=.10/np.r_[s,-s].std())(x).argmax()])(np.linspace(.02,2.5,400),c[c<6])
G=[]
for t in T:
    ds,X,L=hits(t); CC,M=weights(X,L); G.append((np.array([int(q[7:]) for q in ds]),X,L,M,np.polyfit(X[:,2],X[:,0],1)[0],np.polyfit(X[:,2],X[:,1],1)[0],int(len({stave(q) for q in ds})==2),stave(ds[0])))
TL=pickle.load(open(S+"/tilts_step.pkl","rb")); C0t=TL["C0"]
def corrected(i,Z):
    c,X,L,M,tx,ty=G[i][:6]
    if Z is None: return X
    p=Z["p_odd"] if i%2==0 else Z["p_even"]; Y=X.copy()
    for k in range(len(c)):
        q=p[6*c[k]:6*c[k]+6]; u=X[k,0]-C0t[c[k],0]; v=X[k,1]-C0t[c[k],1]; dz=q[3]+q[4]*v+q[5]*u
        Y[k,0]+=q[0]-q[2]*v-tx*dz; Y[k,1]+=q[1]+q[2]*u-ty*dz
    return Y
MOD={"as is":None,"tilts1":TL["B"],"tilts2":TL["E"]}
TR={};HI={}
for nm,Z in MOD.items():
    tr=[];hi=[]
    for i in range(N):
        c,X,L,M,tx,ty,cr,s0=G[i]; Y=corrected(i,Z); n=len(Y); tr.append((cr,s0,chi2dof(Y,M)))
        rx,ry,vx,vy=mle_fit.loo_residuals(Y[:,0],Y[:,1],Y[:,2],[SIG]*n,[SIG]*n,L,TH2)
        for k in range(n): hi.append((i,c[k],int(k in (0,n-1)),rx[k],ry[k],rx[k]/np.sqrt(SIG**2+vx[k]),ry[k]/np.sqrt(SIG**2+vy[k]),X[k,0],X[k,1],tx,ty))
    TR[nm]=np.array(tr); HI[nm]=np.array(hi); print("done",nm,flush=True)
D=np.load(S+"/perf_step2.npz"); simc=D["simc_50_10"]; simh=D["simh_50_10"]; simc15=D["simc_50_15"]; it=HI["as is"][:,0].astype(int)
assert np.allclose(D["hit"][:,3],HI["as is"][:,3])
tr0=TR["as is"]; POP={"all":np.ones(N,bool),"single-stave":tr0[:,0]==0,"stave 0":(tr0[:,0]==0)&(tr0[:,1]==0),"stave 1":(tr0[:,0]==0)&(tr0[:,1]==1),"cross-stave":tr0[:,0]==1}
NUM={}
for pn,m in POP.items():
    e={}
    for nm in MOD:
        c=TR[nm][m,2]; e[nm]=dict(n=int(m.sum()),peak=mode(c),median=float(np.median(c)),f3=float(np.mean(c>3)),f5=float(np.mean(c>5)),f10=float(np.mean(c>10)))
    for nm,cc in (("sim",simc),("sim15",simc15)):
        c=cc[:,m].ravel(); e[nm]=dict(peak=mode(c),median=float(np.median(c)),f3=float(np.mean(c>3)),f5=float(np.mean(c>5)),f10=float(np.mean(c>10)))
    for cut in (5,3):
        for oc in (0,1):
            for nm in ("as is","tilts1","tilts2"):
                h=HI[nm]; ok=m[it]&(TR[nm][it,2]<cut)&(h[:,2]==oc); e[f"{nm}_{cut}_{oc}"]=[w(h[ok,3])*1e3,w(h[ok,4])*1e3,w(h[ok,5]),w(h[ok,6]),int(ok.sum())]
            r=[]
            for rep in range(3):
                ok=m[it]&(simc[rep][it]<cut)&(HI["as is"][:,2]==oc); r.append([w(simh[rep][ok,0])*1e3,w(simh[rep][ok,1])*1e3,w(simh[rep][ok,2]),w(simh[rep][ok,3])])
            e[f"sim_{cut}_{oc}"]=np.mean(r,0).tolist()
    NUM[pn]=e
json.dump(NUM,open(S+"/numbers_step2.json","w"),indent=1)
### figure 1: chi2/dof
bn=np.logspace(-1.5,2.7,50); Hh=lambda v:np.histogram(np.clip(v,bn[0]*1.01,bn[-1]*.99),bins=bn)[0]
fig,ax=plt.subplots(1,3,figsize=(7.1,2.5),sharey=False,gridspec_kw=dict(left=.07,right=.99,bottom=.17,top=.87,wspace=.18))
for a,(pn,lab) in zip(ax,(("stave 0","(a) Stave 0 only"),("stave 1","(b) Stave 1 only"),("cross-stave","(c) Cross-stave"))):
    m=POP[pn]
    a.stairs(Hh(TR["as is"][m,2]),bn,color=B,lw=1.6,label=f"data: median {np.median(TR['as is'][m,2]):.2f}")
    a.stairs(Hh(simc[:,m].ravel())/3,bn,color=INK,lw=1.,ls=(0,(4,2)),label=f"simulation: {np.median(simc[:,m]):.2f}")
    a.set_xscale("log"); a.set_xlabel("χ²/dof"); a.set_title(f"{lab}, {m.sum()} tracks",loc="left",fontsize=8,weight="bold"); a.set_xlim(.03,500); a.set_xticks([.1,1,10,100],["0.1","1","10","100"])
    a.legend(frameon=False,fontsize=6.6,loc="upper right"); a.set_ylim(0,a.get_ylim()[1]*1.35)
ax[0].set_ylabel("tracks per bin")
fig.savefig(OUT+"fig_step2_chi2.pdf"); fig.savefig(OUT+"fig_step2_chi2.png",dpi=200)
### figure 2: width of the y residuals vs |ty|
edges=np.array([0,.1,.2,.3,.45,.7]); xc=(edges[:-1]+edges[1:])/2
fig,ax=plt.subplots(1,2,figsize=(7.1,2.6),sharey=True,gridspec_kw=dict(left=.075,right=.99,bottom=.165,top=.87,wspace=.06))
for a,(cr,lab) in zip(ax,((0,"(a) Single-stave tracks"),(1,"(b) Cross-stave tracks"))):
    for oc,ls,mk,on in ((0,"-","o","inner hits"),(1,"--","s","first and last hit")):
        for nm,col,lb in (("as is",B,"data"),):
            h=HI[nm]; ok=(TR[nm][it,0]==cr)&(TR[nm][it,2]<5)&(h[:,2]==oc); y=[]
            for lo,hi_ in zip(edges[:-1],edges[1:]):
                q=ok&(abs(h[:,10])>=lo)&(abs(h[:,10])<hi_); y.append(w(h[q,4])*1e3 if q.sum()>40 else np.nan)
            a.plot(xc,y,mk+ls,color=col,ms=4,lw=1.3,label=f"{lb}, {on}")
        y=[]
        for lo,hi_ in zip(edges[:-1],edges[1:]):
            r=[]
            for rep in range(3):
                q=(tr0[it,0]==cr)&(simc[rep][it]<5)&(HI["as is"][:,2]==oc)&(abs(HI["as is"][:,10])>=lo)&(abs(HI["as is"][:,10])<hi_)
                if q.sum()>40: r.append(w(simh[rep][q,1])*1e3)
            y.append(np.mean(r) if r else np.nan)
        a.plot(xc,y,ls,color=INK,lw=1.,label=f"simulation, {on}")
    a.set_title(lab,loc="left",fontsize=8.5,weight="bold"); a.set_xlabel("|slope in y| of the track"); a.grid(axis="y",color=LG,lw=.6); a.set_axisbelow(True); a.set_ylim(0,32)
ax[0].set_ylabel("width of the y residuals [µm]"); ax[0].legend(frameon=False,fontsize=6.4,loc="upper left",ncol=1)
fig.savefig(OUT+"fig_step2_slope.pdf"); fig.savefig(OUT+"fig_step2_slope.png",dpi=200)
### figure 3: the profiles of the alignment plots, cross-stave tracks with chi2/dof<5
PAN=[(4,7,"x"),(5,7,"x"),(4,8,"y"),(5,8,"y"),(8,8,"y"),(9,8,"y")]
fig,ax=plt.subplots(2,3,figsize=(7.1,4.3),sharey=True,gridspec_kw=dict(left=.075,right=.99,bottom=.09,top=.93,wspace=.08,hspace=.42))
for a,(k,col,axn) in zip(ax.ravel(),PAN):
    base=(HI["as is"][:,1]==k); xs=HI["as is"][base,col]; lo,hi_=np.quantile(xs[tr0[it[base],0]==1],[.01,.99]); bins=np.linspace(lo,hi_,9); bc=(bins[1:]+bins[:-1])/2
    for nm,cc,lb in (("as is",B,"data"),("tilts1",A_,"data, chip tilts in step 1 (test)"),("tilts2",O,"data, chip tilts in step 2 (test)")):
        h=HI[nm]; ok=(h[:,1]==k)&(TR[nm][it,0]==1)&(TR[nm][it,2]<5)&(abs(h[:,4])<.05); m_=[];e_=[]
        for b0,b1 in zip(bins[:-1],bins[1:]):
            q=h[ok&(h[:,col]>=b0)&(h[:,col]<b1),4]*1e3; m_.append(q.mean()); e_.append(q.std()/np.sqrt(len(q)))
        a.errorbar(bc,m_,e_,fmt="o-",color=cc,ms=3,lw=1.2,capsize=0,label=lb)
    r=[]
    for rep in range(3):
        ok=(HI["as is"][:,1]==k)&(tr0[it,0]==1)&(simc[rep][it]<5)&(abs(simh[rep][:,1])<.05)
        r.append([simh[rep][ok&(HI["as is"][:,col]>=b0)&(HI["as is"][:,col]<b1),1].mean()*1e3 for b0,b1 in zip(bins[:-1],bins[1:])])
    a.plot(bc,np.mean(r,0),"--",color=INK,lw=1.,label="simulation, perfect detector")
    a.axhline(0,color=LG,lw=.8,zorder=0); a.set_title(f"ALPIDE_{k}: dy vs {axn}",loc="left",fontsize=8.5,weight="bold"); a.set_xlabel(f"{axn} of the hit [mm]")
for a in ax[:,0]: a.set_ylabel("mean y residual [µm]")
ax[0,0].legend(frameon=False,fontsize=6.5,loc="lower left"); ax[0,0].set_ylim(-20,20)
fig.savefig(OUT+"fig_step2_profiles.pdf"); fig.savefig(OUT+"fig_step2_profiles.png",dpi=200)
### the slopes, for the text
for nm in MOD:
    h=HI[nm]; ok=(TR[nm][it,0]==1)&(TR[nm][it,2]<5)&(abs(h[:,4])<.05)
    print(nm,"cross, slope dy vs x [um/mm]:",{k:round(np.polyfit(h[ok&(h[:,1]==k),7],h[ok&(h[:,1]==k),4],1)[0]*1e3,2) for k in range(10)})
    print(nm,"cross, slope dy vs y [um/mm]:",{k:round(np.polyfit(h[ok&(h[:,1]==k),8],h[ok&(h[:,1]==k),4],1)[0]*1e3,2) for k in range(10)})
