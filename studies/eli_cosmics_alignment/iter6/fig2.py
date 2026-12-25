import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### numbers copied from the printouts of bt3.py (bow per stave and subsample), bt2.py (flat-chip simulation) and gap.py (scattering between the planes)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
B,O,A_,I,G="#257de0","#f47230","#00b894","#191919","#666666"
plt.rcParams.update({"font.size":9,"axes.edgecolor":G,"axes.labelcolor":G,"xtick.color":G,"ytick.color":G,"text.color":I,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.7})
S=[("single-stave tracks only",-47,6,64,6),("cross-stave tracks only",-70,2,50,2),("all hits within 10 mm of centre",-47,11,30,10),("runs 53–56",-66,2,49,2),("runs 57–59",-68,2,47,2)]
f,a=plt.subplots(1,2,figsize=(11.4,3.8),dpi=170,gridspec_kw=dict(width_ratios=[1.15,1]))
y=np.arange(len(S))[::-1]+1.
for c,j,nm in ((B,1,"stave 0"),(O,3,"stave 1 (mounted flipped)")): a[0].errorbar([s[j] for s in S],y,xerr=[s[j+1] for s in S],fmt="o",ms=6,color=c,lw=1.8,mec="w",mew=.8,label=nm)
a[0].errorbar([1.7,-2.8],[0,0],xerr=[1,1],fmt="D",ms=5,color=G,lw=1.8,mec="w",mew=.8,label="simulation with flat chips (2 samples)")
a[0].axvline(0,color="#d0d0d0",lw=.8,zorder=0); a[0].set_yticks(list(y)+[0]); a[0].set_yticklabels([s[0] for s in S]+["simulated flat chips"]); a[0].set_xlim(-90,90); a[0].set_ylim(-.6,7.9)
a[0].set_xlabel("height of the chip's far end (15 mm) relative to its centre [µm]"); a[0].legend(frameon=False,fontsize=8.5,loc="upper center",ncol=1,handletextpad=.4,labelspacing=.3); a[0].set_title("Chip bow fitted in separate track samples",fontsize=9.5,loc="left")
x=[0,.2,.4,.6,.8]
for v,c,ls,nm,dy in (([0,-52,-99,-126,-86],B,"-","data, stave 0",8),([0,-44,-85,-134,-128],O,"-","data, stave 1",-9),([0,11,40,88,239],G,"--","simulated: all at the planes",0),([0,-24,-62,-74,-6],A_,"--","simulated: 60% between the planes",0)): a[1].plot(x,v,ls,marker="o",ms=5,color=c,lw=1.8,mec="w",mew=.8,label=nm)
a[1].axhline(0,color="#d0d0d0",lw=.8,zorder=0); a[1].set_ylim(-155,260); a[1].set_xlabel("assumed share of the scattering between the planes"); a[1].set_ylabel("change in −2 ln L (lower = better)"); a[1].legend(frameon=False,fontsize=8.5,loc="upper left"); a[1].set_title("Where the scattering happens (single-stave tracks)",fontsize=9.5,loc="left")
f.tight_layout(w_pad=2.); f.savefig(LEGACY_ROOT + "/notes/eli_cosmics_pulls_chi2/figures_iter6/iter6_bow_checks_and_gap_scattering.png")
