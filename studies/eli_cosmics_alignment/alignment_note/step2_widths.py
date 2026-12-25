import numpy as np,json,os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
### table of the widths (residuals, pulls) and the figure width of the y residuals vs |slope in y|, for tracks with chi2/dof<3 (the cut of all
### residual plots of the note), from perf_step2.npz (data and perfect-detector simulation, step2_perf.py). hits are split by chip:
### end chips ALPIDE_0, 4, 5, 9 (first and last chip of each stave along z) and middle chips ALPIDE_1-3, 6-8
S=os.path.dirname(os.path.abspath(__file__)); OUT=S+"/../../"
D=np.load(S+"/perf_step2.npz"); trk=D["trk"]; hit=D["hit"]; it=hit[:,0].astype(int); simc=D["simc_50_10"]; simh=D["simh_50_10"]
w=lambda v:float((np.quantile(v,.84)-np.quantile(v,.16))/2)
endc=np.isin(hit[:,1].astype(int),[0,4,5,9]); CL=(("middle",~endc),("end",endc))
POP={"all":np.ones(len(trk),bool),"single-stave":trk[:,1]==0,"stave 0":(trk[:,1]==0)&(trk[:,2]==0),"stave 1":(trk[:,1]==0)&(trk[:,2]==1),"cross-stave":trk[:,1]==1}
NUM={}
for cut in (3,5):
    for pn,m in POP.items():
        for cn,cm in CL:
            ok=m[it]&(trk[it,3]<cut)&cm; d=[w(hit[ok,3+j])*(1e3 if j<2 else 1) for j in range(4)]
            s=np.mean([[w(simh[r][m[it]&(simc[r][it]<cut)&cm,j])*(1e3 if j<2 else 1) for j in range(4)] for r in range(3)],0).tolist()
            NUM[f"{cut}|{pn}|{cn}"]=dict(data=d,sim=s,nhits=int(ok.sum()))
            print(f"chi2<{cut} {pn:12s} {cn:6s} {ok.sum():6d} hits  res x {d[0]:5.2f} | {s[0]:5.2f}  y {d[1]:5.2f} | {s[1]:5.2f}   pull x {d[2]:.3f} | {s[2]:.3f}  y {d[3]:.3f} | {s[3]:.3f}")
for pn in POP:
    for cn,_ in CL:
        a,b=NUM[f"3|{pn}|{cn}"],NUM[f"5|{pn}|{cn}"]; print(f"cut 5 vs 3, {pn} {cn}: data change % {np.round(100*(np.array(b['data'])/a['data']-1),1)}")
### figure: width of the y residuals vs |ty|, chi2/dof<3
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#666666","xtick.color":"#666666","ytick.color":"#666666"})
INK,B,LG="#191919","#257de0","#e3e3e3"
edges=np.array([0,.1,.2,.3,.45,.7]); xc=(edges[:-1]+edges[1:])/2; ty=np.abs(hit[:,11]); FIG={}
fig,ax=plt.subplots(1,2,figsize=(7.1,2.6),sharey=True,gridspec_kw=dict(left=.075,right=.99,bottom=.165,top=.87,wspace=.06))
for a,(cr,lab) in zip(ax,((0,"(a) Single-stave tracks"),(1,"(b) Cross-stave tracks"))):
    for (cn,cm),ls,mk,on in zip(CL,("-","--"),("o","s"),("ALPIDE_1–3, 6–8","ALPIDE_0, 4, 5, 9")):
        ok=(trk[it,1]==cr)&(trk[it,3]<3)&cm; y=[]
        for lo,hi_ in zip(edges[:-1],edges[1:]):
            q=ok&(ty>=lo)&(ty<hi_); y.append(w(hit[q,4])*1e3 if q.sum()>40 else np.nan)
        a.plot(xc,y,mk+ls,color=B,ms=4,lw=1.3,label=f"data, {on}")
        ys=[]
        for lo,hi_ in zip(edges[:-1],edges[1:]):
            r=[]
            for rep in range(3):
                q=(trk[it,1]==cr)&(simc[rep][it]<3)&cm&(ty>=lo)&(ty<hi_)
                if q.sum()>40: r.append(w(simh[rep][q,1])*1e3)
            ys.append(np.mean(r) if r else np.nan)
        a.plot(xc,ys,ls,color=INK,lw=1.,label=f"simulation, {on}"); FIG[f"{cr}|{cn}"]=dict(data=y,sim=ys)
        print(lab,cn,"data",np.round(y,1),"sim",np.round(ys,1))
    a.set_title(lab,loc="left",fontsize=8.5,weight="bold"); a.set_xlabel("|slope in y| of the track"); a.grid(axis="y",color=LG,lw=.6); a.set_axisbelow(True); a.set_ylim(0,32)
ax[0].set_ylabel("width of the y residuals [µm]"); ax[0].legend(frameon=False,fontsize=6.4,loc="upper left",ncol=1)
fig.savefig(OUT+"fig_step2_slope.pdf"); fig.savefig(OUT+"fig_step2_slope.png",dpi=200)
json.dump(dict(table=NUM,figure=FIG,edges=edges.tolist()),open(S+"/numbers_widths.json","w"),indent=1)
