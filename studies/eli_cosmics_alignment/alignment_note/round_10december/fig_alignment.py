import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### (1) change of the constants per iteration, from the commented history in the config; (2) chi2/dof of the same tracks at the three stages
import re,os,numpy as np
P=LEGACY_ROOT; N=P+"/notes/eli_cosmics_pulls_chi2/"; H=os.path.dirname(os.path.abspath(__file__))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,GR,B,O,A,LG="#191919","#666666","#257de0","#f47230","#00b894","#e3e3e3"
L=open(P+"/conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt_BEFORE_MATDEFAULT_11122026").read().split("\n")
### in-stave: the combined lines after the second "Iteration 0"
s=[i for i,l in enumerate(L) if "Iteration 0: HT20" in l and "singlestave0/1" in l][1]
M=[]
for l in L[s:s+12]:
    if(re.match(r"#? ?misalignment = ",l)):
        M.append([[float(x) for x in re.search(rf"ALPIDE_{q}:dx=(\S+?),dy=(\S+?),dz=(\S+?),theta=(\S+?)(?: |$)",l).groups()] for q in range(10)])
M=np.array(M); print("in-stave sets",M.shape)
s=[i for i,l in enumerate(L) if "Iteration 0: HT20" in l and "crossstaves" in l][0]; C=[]
for l in L[s:s+50]:
    m=re.match(r"#? ?delta(theta)?([xyz])\s+= 0:0 1:(\S+)",l)
    if m:
        if(m[1] is None and m[2]=="x"): C.append([])
        C[-1].append(float(m[3]))
C=np.array(C); print("stave sets",C.shape)
np.savetxt(H+"/stave_constants.txt",C,fmt="%.6f"); np.savetxt(H+"/instave_constants.txt",M.reshape(len(M)*10,4),fmt="%.3e")
dM=np.diff(np.concatenate([0*M[:1],M]),axis=0); dC=np.diff(np.concatenate([0*C[:1],C]),axis=0)
mx=lambda a: np.abs(a).max()
for st,r in ((0,range(0,5)),(1,range(5,10))):
    print("stave",st); [print("  iter %d  max|change| x %.2f y %.2f z %.2f um  rot %.3f mrad"%(i,mx(dM[i,r,0])*1e3,mx(dM[i,r,1])*1e3,mx(dM[i,r,2])*1e3,mx(dM[i,r,3])*1e3)) for i in range(len(M))]
print("stave move change [um,um,um,urad x3]"); print((dC*[1e3,1e3,1e3]+0 if False else dC*np.array([1e3]*3+[np.pi/180*1e6]*3)).round(2))
fig,ax=plt.subplots(1,2,figsize=(7.1,2.75),sharey=True,gridspec_kw=dict(left=.085,right=.985,bottom=.155,top=.87,wspace=.07))
it=np.arange(len(M)); xy=np.abs(dM[:,:,:2]).max((1,2))*1e3; z=np.abs(dM[:,:,2]).max(1)*1e3; ro=np.abs(dM[:,:,3]).max(1)*1e3*15
for v,c,m,n in ((xy,B,"o","x, y"),(z,O,"s","z"),(ro,A,"^","rotation × 15 mm")): ax[0].plot(it,v,m+"-",color=c,ms=5,lw=1.6,label=n)
ax[0].set_title("(a) Step 1: largest change of any chip",loc="left",fontsize=8.5,weight="bold")
it=np.arange(len(C)); xy=np.abs(dC[:,:2]).max(1)*1e3; z=np.abs(dC[:,2])*1e3; ro=np.abs(dC[:,3:]).max(1)*np.pi/180*1e3*40
for v,c,m,n in ((xy,B,"o","x, y"),(z,O,"s","z"),(ro,A,"^","rotation × 40 mm")): ax[1].plot(it,v,m+"-",color=c,ms=5,lw=1.6,label=n)
ax[1].set_title("(b) Step 2: change of the stave-1 move",loc="left",fontsize=8.5,weight="bold")
for a in ax: a.set_yscale("log"); a.set_xlabel("iteration"); a.set_ylim(.1,2000); a.grid(axis="y",color=LG,lw=.6); a.set_axisbelow(True); a.set_xticks(range(6)); a.set_xlim(-.3,5.3); a.legend(frameon=False,fontsize=7.5,loc="upper right")
ax[0].set_xlim(-.3,4.3); ax[0].set_xticks(range(5)); ax[0].set_ylabel("change of the constants [µm]"); ax[0].set_yticks([.1,1,10,100,1000],["0.1","1","10","100","1000"])
fig.savefig(N+"fig_convergence.pdf"); fig.savefig(N+"fig_convergence.png",dpi=200)
### stages
s=np.load(H+"/stages.npz"); fig,ax=plt.subplots(1,2,figsize=(7.1,2.6),sharey=False,gridspec_kw=dict(left=.085,right=.985,bottom=.165,top=.87,wspace=.17))
bn=np.logspace(-1.5,4,56)
for k,(tt,sel) in enumerate((("(a) Single-stave tracks",(0,1)),("(b) Cross-stave tracks",(2,)))):
    a=ax[k]
    for n,c,lab,ls in (("none",GR,"no alignment","-"),("instave",O,"after step 1 (in-stave)","-" if k==0 else (0,(4,2))),("both",B,"after steps 1 and 2","-")):
        if(k==0 and n=="both"): continue
        v=s[n]; v=v[np.isin(v[:,1],sel)]; _,i=np.unique(v[:,0],return_index=True); v=v[i,4]; h,_=np.histogram(np.clip(v,bn[0]*1.01,bn[-1]*.99),bins=bn); a.stairs(h,bn,color=c,lw=1.6,ls=ls,label=f"{lab}: median {np.median(v):.3g}" if np.median(v)<1000 else f"{lab}: median {np.median(v):.0f}")
    a.axvline(1,color=LG,lw=.8,zorder=0); a.set_xscale("log"); a.set_xlabel("χ²/dof"); a.set_title(tt,loc="left",fontsize=8.5,weight="bold"); a.set_ylim(0,a.get_ylim()[1]*1.32); a.legend(frameon=False,fontsize=7.3,loc="upper left"); a.set_xlim(.03,1e4); a.set_xticks([.1,1,10,100,1000,10000],["0.1","1","10","100","1000","10⁴"])
ax[0].set_ylabel("tracks per bin")
fig.savefig(N+"fig_stages.pdf"); fig.savefig(N+"fig_stages.png",dpi=200)
