### step 1 of the round with constant 5 um errors and all the material: (1) change of the constants per iteration, (2) chi2/dof of the same tracks with the constants of three iterations and the simulation
from step1_common import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,GR,B,O,A_,LG="#191919","#666666","#257de0","#f47230","#00b894","#e3e3e3"; OUT=P+"/notes/eli_cosmics_pulls_chi2/"
M=np.array([[[sets[k][f"ALPIDE_{q}"][v] for v in ("dx","dy","dz","theta")] for q in range(10)] for k in range(-1,5)]); d=np.abs(np.diff(M,axis=0))
fig,ax=plt.subplots(1,2,figsize=(7.1,2.6),sharey=True,gridspec_kw=dict(left=.085,right=.985,bottom=.165,top=.87,wspace=.07))
for s,a in enumerate(ax):
    r=slice(5*s,5*s+5); it=np.arange(5)
    for v,c,m,n in ((d[:,r,:2].max((1,2))*1e3,B,"o","x, y"),(d[:,r,2].max(1)*1e3,O,"s","z"),(d[:,r,3].max(1)*15e3,A_,"^","rotation × 15 mm")):
        a.plot(it,v,m+"-",color=c,ms=5,lw=1.6,label=n); print("stave",s,n,v.round(2))
    a.set_title(f"({'ab'[s]}) Stave {s}",loc="left",fontsize=8.5,weight="bold"); a.set_yscale("log"); a.set_xlabel("iteration"); a.set_ylim(.05,200); a.set_xlim(-.3,4.3); a.set_xticks(it); a.grid(axis="y",color=LG,lw=.6); a.set_axisbelow(True); a.legend(frameon=False,fontsize=7.5,loc="upper right")
ax[0].set_ylabel("largest change of any chip [µm]"); ax[0].set_yticks([.1,1,10,100],["0.1","1","10","100"])
fig.savefig(OUT+"fig_convergence.pdf"); fig.savefig(OUT+"fig_convergence.png",dpi=200)
p=np.load(S+"/perf.npz"); st=p["stave"]; sim=p["sim"]; ss=np.tile(st,len(sim)//len(st)); bn=np.logspace(-1.5,3.3,56)
fig,ax=plt.subplots(1,2,figsize=(7.1,2.6),sharey=True,gridspec_kw=dict(left=.085,right=.985,bottom=.165,top=.87,wspace=.07)); H=lambda v:np.histogram(np.clip(v,bn[0]*1.01,bn[-1]*.99),bins=bn)[0]
for s,a in enumerate(ax):
    for k,c,n in (("c-1",GR,"no alignment"),("c0",O,"after iteration 0"),("c4",B,"after iteration 4")):
        v=p[k][st==s]; a.stairs(H(v),bn,color=c,lw=1.6,label=f"{n}: median {np.median(v):.2f}" if np.median(v)<10 else f"{n}: median {np.median(v):.0f}")
    a.stairs(H(sim[ss==s])*len(st)/len(sim),bn,color=INK,lw=1.,ls=(0,(4,2)),label="simulation, perfect alignment")
    a.set_xscale("log"); a.set_xlabel("χ²/dof"); a.set_title(f"({'ab'[s]}) Stave {s}, {np.sum(st==s)} tracks",loc="left",fontsize=8.5,weight="bold"); a.set_xlim(.03,2000); a.set_xticks([.1,1,10,100,1000],["0.1","1","10","100","1000"]); a.legend(frameon=False,fontsize=7.2,loc="upper left")
ax[0].set_ylabel("tracks per bin"); ax[0].set_ylim(0,ax[0].get_ylim()[1]*1.12)
fig.savefig(OUT+"fig_stages.pdf"); fig.savefig(OUT+"fig_stages.png",dpi=200)
