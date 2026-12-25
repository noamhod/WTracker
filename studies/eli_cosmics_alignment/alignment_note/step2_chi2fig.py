import numpy as np,os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
### 13 Dec: the chi2/dof figure of the note (fig_step2_chi2, made before by step2_figs.py figure 1, same style), from perf_step2.npz: data chi2 of
### the final tracks and the perfect-detector simulation (now with the momenta under the concrete ceiling). step2_figs.py also redraws the
### width-vs-slope figure at chi2<5, which step2_widths.py replaces at chi2<3, so it is not rerun.
S=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(S+"/../..")+"/"
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,B="#191919","#257de0"
D=np.load(S+"/perf_step2.npz"); trk=D["trk"]; simc=D["simc_50_10"]; c2=trk[:,3]
POP={"stave 0":(trk[:,1]==0)&(trk[:,2]==0),"stave 1":(trk[:,1]==0)&(trk[:,2]==1),"cross-stave":trk[:,1]==1}
bn=np.logspace(-1.5,2.7,50); Hh=lambda v:np.histogram(np.clip(v,bn[0]*1.01,bn[-1]*.99),bins=bn)[0]
fig,ax=plt.subplots(1,3,figsize=(7.1,2.5),sharey=False,gridspec_kw=dict(left=.07,right=.99,bottom=.17,top=.87,wspace=.18))
for a,(pn,lab) in zip(ax,(("stave 0","(a) Stave 0 only"),("stave 1","(b) Stave 1 only"),("cross-stave","(c) Cross-stave"))):
    m=POP[pn]
    a.stairs(Hh(c2[m]),bn,color=B,lw=1.6,label=f"data: median {np.median(c2[m]):.2f}")
    a.stairs(Hh(simc[:,m].ravel())/simc.shape[0],bn,color=INK,lw=1.,ls=(0,(4,2)),label=f"simulation: {np.median(simc[:,m]):.2f}")
    a.set_xscale("log"); a.set_xlabel("χ²/dof"); a.set_title(f"{lab}, {m.sum()} tracks",loc="left",fontsize=8,weight="bold"); a.set_xlim(.03,500); a.set_xticks([.1,1,10,100],["0.1","1","10","100"])
    a.legend(frameon=False,fontsize=6.6,loc="upper right"); a.set_ylim(0,a.get_ylim()[1]*1.35)
ax[0].set_ylabel("tracks per bin")
fig.savefig(OUT+"fig_step2_chi2.pdf"); fig.savefig(OUT+"fig_step2_chi2.png",dpi=200)
print("written",OUT+"fig_step2_chi2.pdf")
