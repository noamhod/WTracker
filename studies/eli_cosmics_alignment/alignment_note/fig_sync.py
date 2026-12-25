import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### (a) how a missed trigger breaks the pairing, (b) the measured counter offset of runs 53-59, from the *_sync.txt summaries
import re,os,numpy as np
P=LEGACY_ROOT; OUT=P+"/notes/eli_cosmics_pulls_chi2/fig_sync.pdf"
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
DUR={53:70.46,54:64.94,55:216.75,56:100.75,57:192.86,58:187.19,59:165.26} ### hours, first to last event (from the synced trees)
INK,GR,B,O,RED,LG="#191919","#666666","#257de0","#f47230","#c2185b","#d9d9d9"
fig=plt.figure(figsize=(7.1,6.3)); a=fig.add_axes([.02,.755,.96,.215]); a.axis("off"); a.set_xlim(0,10.4); a.set_ylim(-.15,3.35)
a.text(0,3.22,"(a) How one missed trigger breaks the pairing (sketch)",fontsize=8.5,weight="bold",va="center")
n0=[101,102,103,None,104,105,106]; n1=[101,102,103,104,105,106,107]; x=np.arange(7)*1.0+2.45
for i,q in enumerate(x):
    a.plot([q,q],[.55,2.62],color=LG,lw=.8,zorder=0)
    for y,n,c in ((2.15,n0,B),(1.02,n1,O)):
        if(n[i] is None): a.text(q,y,"missed",ha="center",va="center",fontsize=7.5,color=RED,bbox=dict(fc="white",ec=RED,ls="--",lw=.8,boxstyle="round,pad=.3"))
        else: a.text(q,y,str(n[i]),ha="center",va="center",fontsize=8,color="white",bbox=dict(fc=c,ec="none",boxstyle="round,pad=.35"))
    off=0 if i<3 else 1
    a.text(q,.28,"0" if i<3 else ("–" if i==3 else "+1"),ha="center",va="center",fontsize=8,color=INK)
a.text(0,2.15,"stave 0: trg_n",va="center",color="#1b5ba6"); a.text(0,1.02,"stave 1: trg_n",va="center",color="#b5501c"); a.text(0,.28,"offset, stave 1 − stave 0",va="center",fontsize=7.5)
a.annotate("",(x[5]-.12,1.28),(x[6]-.1,1.9),arrowprops=dict(arrowstyle="<|-|>",lw=1,color=RED,mutation_scale=7)); a.text(x[6]+.22,1.6,"equal numbers,\nbut not the\nsame trigger",fontsize=7.2,color=RED,va="center")
a.annotate("",(x[1],1.28),(x[1],1.9),arrowprops=dict(arrowstyle="<|-|>",lw=1,color=INK,mutation_scale=7)); a.text(x[1]+.12,1.6,"correct pair",fontsize=7.2,color=INK,va="center")
a.text(x[0]-.0,2.82,"one trigger every 1.005 ms",fontsize=7.2,color=GR,ha="left")
tot=None
for k,r in enumerate(range(53,60)):
    L=open(f"{P}/data/eli_cosmics_Dec2025_synced/runs/tree_Run{r}_sync.txt").read().split("\n"); st=[]; t=0.; rs=[]
    for l in L:
        m=re.search(r"restart \d+ at\s+([\d.]+) h after a\s+([\d.]+) h stop",l)
        if m: rs.append((float(m[1])-float(m[2]),float(m[1])))
    seg=[]; e=-1
    for l in L:
        m=re.search(r"at the start: ([+-]\d+)",l)
        if m: e+=1; seg.append([(0. if e==0 else rs[e-1][1],int(m[1]))])
        m=re.search(r"slip at\s+([\d.]+) h .*offset [+-]\d+ -> ([+-]\d+)",l)
        if m: seg[-1].append((float(m[1]),int(m[2])))
    m=re.search(r"in one event before (\d+), after (\d+)",[l for l in L if "chips hit on both" in l][0]); big=(int(m[1]),int(m[2]))
    h=.072; ax=fig.add_axes([.10,.635-k*.0945,.70,h]); ends=[b[0] for b in rs]+[None]
    for s,en in zip(seg,ends):
        en=DUR[r] if(en is None) else en
        tt=[q[0] for q in s]+[en]; v=[q[1] for q in s]
        for i in range(len(v)):
            ax.plot(tt[i:i+2],[v[i]]*2,color=(INK if v[i]==0 else RED),lw=2.6,solid_capstyle="butt")
            if(i): ax.plot([tt[i]]*2,v[i-1:i+1],color=GR,lw=.8)
    for x0,x1 in rs: ax.axvspan(x0,x1,color="#ececec",lw=0); 
    ax.axhline(0,color=LG,lw=.7,zorder=0); ax.set_xlim(0,220); ax.set_ylim(-5.8,5.8); ax.set_yticks([-5,0,5]); ax.tick_params(labelsize=6.5,length=2)
    if(k<6): ax.set_xticklabels([])
    ax.text(221,1.6,f"run {r}",fontsize=7.8,weight="bold",va="center"); ax.text(221,-2.6,f"{big[0]} → {big[1]}",fontsize=7.8,va="center",color=INK)
    if(k==0): ax.set_title("(b) Measured offset, runs 53–59",loc="left",fontsize=8.5,weight="bold",x=-.12,pad=6); ax.text(221,8.,"muon pairs in one\nevent, before → after",fontsize=6.8,color=GR,va="center")
    if(k==0): fig.text(.335,.7245,"black: 0, pairs correct.  red: pairs wrong.  grey: data taking stopped",fontsize=6.9,color=GR,va="center")
    if(k==3): ax.set_ylabel("offset [triggers]",fontsize=8)
    tot=big if tot is None else (tot[0]+big[0],tot[1]+big[1])
ax.set_xlabel("time since the start of the run [hours]"); print("pairs with >=3 chips on both staves:",tot)
fig.savefig(OUT); fig.savefig(OUT.replace(".pdf",".png"),dpi=200)
