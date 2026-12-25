import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### chi2, leave-one-out residuals and pulls of the iter6 tracks with the old and the new material description
import sys,os,glob,pickle,numpy as np
from scipy.stats import gaussian_kde
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
from tracker_lib import config,utils,objects,mle_fit
config.init_config("conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt",False); cfg=config.Config().map
D=pickle.load(open(glob.glob("alignment/eli_cosmics_Dec2025_synced/HT100*allstaves_afterstavealignment_crossstavealignment_iter6/*nocuts*.pkl")[0],"rb"))
def mode(c): 
    x=np.linspace(0.02,2.5,400); s=c[c<6]; s=np.r_[s,-s]; return x[gaussian_kde(s,bw_method=0.10/s.std())(x).argmax()]
hsm=mode
w=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2
for mname,lay,p in (("old map 1.1 GeV",False,1100.),("new map 2.4 GeV",True,2400.)):
    cfg["fit_material_layers"]=lay; th=np.exp(mle_fit.highland_log_theta_sq(p))
    for ename in ("cluster","5um"):
        R=[]; ch2=[]; ns=[]
        for it,e in enumerate(D):
            t=e["track"]; c=[t.trkcls[q] for q in t.detectors]; c.sort(key=lambda q:q.zTnoGmm); z=np.array([q.zTnoGmm for q in c]); x=np.array([q.xTnoGmm for q in c]); y=np.array([q.yTnoGmm for q in c])
            ex,ey=(np.array([q.dxTnoGmm for q in c]),np.array([q.dyTnoGmm for q in c])) if ename=="cluster" else (np.full(len(c),.005),)*2
            L=mle_fit.clusters_xX0(c); Cx,Cy=mle_fit.Cxy(mle_fit.scattering_structure(z,L)); X=np.column_stack([np.ones(len(z)),z-z[0]]); s=0
            for v,er,C in ((x,ex,Cx),(y,ey,Cy)):
                V=np.linalg.inv(np.diag(er**2)+th*C); b=np.linalg.solve(X.T@V@X,X.T@V@v); r=v-X@b; s+=r@V@r
            n=s/(2*len(z)-4); ch2.append(n); ns.append(len({q.SID for q in c}))
            if(mname[:3]=="old" and ename=="cluster" and it<200): assert abs(n-t.chi2ndof)<1e-3*max(1,n),(n,t.chi2ndof)
            if(n<3):
                rx,ry,vx,vy=mle_fit.loo_residuals(x,y,z,ex,ey,L,th); R+=[(int(q.det[7:]),rx[i],ry[i],rx[i]/np.sqrt(ex[i]**2+vx[i]),ry[i]/np.sqrt(ey[i]**2+vy[i])) for i,q in enumerate(c)]
        R=np.array(R); ch2=np.array(ch2); ns=np.array(ns); g=lambda k,ch: [w(R[R[:,0]==q,k]) for q in ch]; inn,out=(1,2,3,6,7,8),(0,4,5,9); f=lambda v,s=1.: "%.2f-%.2f"%(min(v)*s,max(v)*s)
        print(f"{mname} | {ename:7s} | peak {hsm(ch2):.2f} (1 stave {hsm(ch2[ns==1]):.2f}, cross {hsm(ch2[ns==2]):.2f}) median {np.median(ch2):.2f} >3 {np.mean(ch2>3):.3f} >10 {np.mean(ch2>10):.3f} | pulls x {f(g(3,range(10)))} y {f(g(4,range(10)))} | LOO width um inner x {f(g(1,inn),1e3)} y {f(g(2,inn),1e3)} outer x {f(g(1,out),1e3)} y {f(g(2,out),1e3)} | n<3 {np.sum(ch2<3)}",flush=True)
