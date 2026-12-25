import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d=np.load("fig.npz"); B,O,I,G="#257de0","#f47230","#191919","#666666"
plt.rcParams.update({"font.size":9,"axes.edgecolor":G,"axes.labelcolor":G,"xtick.color":G,"ytick.color":G,"text.color":I,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.7})
f,a=plt.subplots(1,3,figsize=(12.6,3.7),dpi=170)
for k,c,nm,ty in (("z0",B,"stave 0",12),("z1",O,"stave 1 (mounted flipped)",30)):
    x,z,e=d[k]; a[0].errorbar(x,z,e,fmt="o",ms=5,color=c,lw=1.5,mec="w",mew=.8,label=nm)
a[0].axhline(0,color="#d0d0d0",lw=.8,zorder=0); a[0].set_xlabel("position along the chip's long side [mm]"); a[0].set_ylabel("height of the chip surface [µm]"); a[0].legend(frameon=False,loc="upper center",fontsize=8.5); a[0].set_ylim(-90,95)
a[0].set_title("Chip shape seen by the tracks\n(average of the 5 chips of each stave)",fontsize=9.5,loc="left")
b=np.arange(0,5.01,.1)
for k,c,nm in (("now",O,"iter6, as is"),("after",B,"after the proposed changes")): a[1].hist(d[k],b,histtype="step",lw=1.8,color=c,label=nm)
a[1].axvline(.7,color=G,lw=1,ls=(0,(3,3))); a[1].text(.76,a[1].get_ylim()[1]*.97,"expected peak ≈ 0.7",fontsize=8.5,color=G,va="top"); a[1].legend(frameon=False,fontsize=8.5,loc="center right"); a[1].set_xlabel("χ²/N$_{DoF}$"); a[1].set_ylabel("tracks / 0.1"); a[1].set_xlim(0,5); a[1].set_title("Peak of χ²/N$_{DoF}$, all tracks\n(same tracks in both)",fontsize=9.5,loc="left")
b=np.geomspace(.1,1000,29); x=np.sqrt(b[1:]*b[:-1]); N=len(d["cv2"]); h=np.histogram(d["cv2"],b)[0]
a[2].errorbar(x,h,np.sqrt(h),fmt="o",ms=4.5,color=I,lw=1.2,mec="w",mew=.6,label="data, bend removed")
for k,c,nm in (("toy_cfg",O,"simulated: material as in config"),("toy_fit",B,"simulated: more material")): a[2].stairs(np.maximum(np.histogram(d[k],b)[0]*N/len(d[k]),.2),b,color=c,lw=1.8,label=nm)
a[2].set_xscale("log"); a[2].set_yscale("log"); a[2].set_ylim(.8,9000); a[2].set_xlabel("χ²/N$_{DoF}$"); a[2].set_ylabel("tracks / bin"); a[2].legend(frameon=False,fontsize=8.5,loc="upper right"); a[2].set_title("Tail of χ²/N$_{DoF}$\n(simulation: sea-level muon momenta)",fontsize=9.5,loc="left")
f.tight_layout(w_pad=2.2); f.savefig(LEGACY_ROOT + "/notes/eli_cosmics_pulls_chi2/figures_iter6/iter6_bend_peak_tail.png")
