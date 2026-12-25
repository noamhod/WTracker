from step2_common import *
import json,time
from scipy.stats import gaussian_kde
### 13 Dec: the muon momentum spectrum at the detector under ~2 m of concrete (user: ceiling of ~2 m, probably borated concrete).
### Reyna's surface spectrum I(p,theta)=cos^3(theta) I_V(p cos theta), muons slowed in the concrete (Bethe-Bloch + density effect, CSDA
### range), path X/cos(theta) with theta from each final data track. Then the note's simulation (covariance generator) with these momenta:
### chi2/dof and the widths at chi2/dof<3, compared with the sea-level spectrum the note uses.
t0=time.time(); MMU=105.658; ME=.51100; K=.307075
### concrete, Portland (PDG): Z/A, I [eV], Sternheimer C, x0, x1, a, k
ZA,I,C_,X0,X1,A_,KK=.50274,135.2e-6,3.9464,.1301,3.0466,.07515,3.5467
def dedx(T):
    ### MeV cm2/g for a muon of kinetic energy T [MeV]; ionisation (Bethe, density effect) + radiative b*E
    E=T+MMU; g=E/MMU; b2=1-1/g**2; bg2=b2*g**2; W=2*ME*bg2/(1+2*g*ME/MMU+(ME/MMU)**2); x=np.log10(np.sqrt(bg2))
    d=np.where(x>=X1,2*np.log(10)*x-C_,np.where(x>=X0,2*np.log(10)*x-C_+A_*(X1-x)**KK,0.))
    return K*ZA/b2*(.5*np.log(2*ME*bg2*W/I**2)-b2-d/2)+3e-6*E
T=np.geomspace(1.,5e5,20000); SS=dedx(T); R=np.concatenate([[0],np.cumsum(np.diff(T)/(.5*(SS[1:]+SS[:-1])))])+1./SS[0]   ### CSDA range, g/cm2
pT=lambda t:np.sqrt((t+MMU)**2-MMU**2)/1e3; P=pT(T)   ### GeV
print("dE/dx minimum %.3f MeV cm2/g at p=%.2f GeV (PDG concrete: 1.711)"%(SS.min(),P[SS.argmin()]))
for pp in (.5,1.,2.,5.): print("  p=%.1f GeV: range %.0f g/cm2, dE/dx %.2f"%(pp,np.interp(pp,P,R),np.interp(pp,P,SS)))
IV=lambda p: .00253*p**-(.2455+1.288*np.log10(p)-.2555*np.log10(p)**2+.0209*np.log10(p)**3)
pg=np.geomspace(.01,300,6000)
def pdf(Xc,c):
    ### momentum pdf at the detector for zenith cos(theta)=c, under Xc g/cm2 (vertical thickness)
    if Xc<=0: ps=pg; jac=np.ones_like(pg)
    else: ps=np.interp(np.interp(pg,P,R)+Xc/c,R,P); jac=np.gradient(ps,pg)
    f=c**3*IV(ps*c)*jac*(ps*c>.15); return f/np.trapezoid(f,pg)
T_=load(FIN["all"]); N=len(T_); G=[]
for t in T_:
    ds,X,L=hits(t); CC,M=weights(X,L); st=[stave(q) for q in ds]; z=X[:,2]; dz=z-z.mean()
    mx,my=(dz*X[:,0]).sum()/(dz**2).sum(),(dz*X[:,1]).sum()/(dz**2).sum()
    G.append(dict(X=X,L=L,CC=CC,M=M,n=len(X),cross=len(set(st))==2,ch=np.array([int(q[7:]) for q in ds]),c=1/np.sqrt(1+mx**2+my**2)))
cos=np.array([g["c"] for g in G]); cross=np.array([g["cross"] for g in G])
print(N,"tracks; zenith angle of the tracks: median %.1f deg, 90%% %.1f deg"%(np.degrees(np.median(np.arccos(cos))),np.degrees(np.quantile(np.arccos(cos),.9))),flush=True)
cb=np.quantile(cos,np.linspace(0,1,21)); ib=np.clip(np.digitize(cos,cb[1:-1]),0,19); cc=np.array([cos[ib==k].mean() for k in range(20)])
SC={"sea level, vertical (note)":None,"sea level, track angles":0.,"1.5 m concrete (345 g/cm2)":345.,"2 m concrete (460 g/cm2)":460.,"2 m borated, 2.5 g/cm3 (500 g/cm2)":500.,"2.5 m concrete (575 g/cm2)":575.,"2 m heavy concrete, 3.5 g/cm3 (700 g/cm2)":700.}
w68=lambda v:(np.quantile(v,.84)-np.quantile(v,.16))/2; b0=PFIT/np.sqrt(PFIT**2+(MMU/1e3)**2)   ### 15 Dec: the fit's momentum, 2.2 GeV
J={}
for nm,Xc in SC.items():
    if Xc is None: F=[pdf(0.,1.)]*20
    else: F=[pdf(Xc,c) for c in cc]
    CD=[np.cumsum(f*np.gradient(pg))/np.sum(f*np.gradient(pg)) for f in F]
    mix=np.mean([F[k] for k in ib],0); cm=np.cumsum(mix*np.gradient(pg)); cm/=cm[-1]; q=lambda f:float(np.interp(f,cm,pg))
    pth=float(np.trapezoid(mix*(pg**2+(MMU/1e3)**2)/pg**4,pg)**-.5)
    r=np.random.default_rng(5); o={"median":q(.5),"q10":q(.1),"q90":q(.9),"mean":float(np.trapezoid(mix*pg,pg)),"f_below_0.5":float(np.interp(.5,pg,cm)),"f_below_1":float(np.interp(1.,pg,cm)),"p_theta":pth}
    c2=[];H=[]
    for rep in range(3):
        u=r.random(N); pp=np.array([np.interp(u[i],CD[ib[i]],pg) for i in range(N)]); s=PFIT*b0/(pp*pp/np.sqrt(pp**2+(MMU/1e3)**2))
        for it,(g,f) in enumerate(zip(G,s)):
            n=g["n"]; h=[np.linalg.cholesky(np.eye(n)*SIG**2+TH2*f**2*C)@r.normal(size=n) for C in g["CC"]]
            c2.append((h[0]@g["M"][0]@h[0]+h[1]@g["M"][1]@h[1])/(2*n-4))
            if c2[-1]<3:
                rx,ry,vx,vy=mle_fit.loo_residuals(h[0],h[1],g["X"][:,2],[SIG]*n,[SIG]*n,g["L"],TH2)
                H.append(np.column_stack([np.full(n,g["cross"]),np.isin(g["ch"],[0,4,5,9]),rx,ry,rx/np.sqrt(SIG**2+vx),ry/np.sqrt(SIG**2+vy)]))
    c2=np.array(c2).reshape(3,N); H=np.vstack(H)
    for gn,m in (("all",cross|~cross),("single",~cross),("cross",cross)):
        v=c2[:,m].ravel(); o[gn]={"peak":float((lambda x:x[gaussian_kde(np.r_[v[v<6],-v[v<6]],bw_method=.1/np.r_[v[v<6],-v[v<6]].std())(x).argmax()])(np.linspace(.02,2.5,250))),"chi2_median":float(np.median(v)),"f3":float(np.mean(v>3)),"f5":float(np.mean(v>5)),"f10":float(np.mean(v>10))}
        if gn!="all":
            for en,e in (("middle",0),("end",1)):
                hh=H[(H[:,0]==(gn=="cross"))&(H[:,1]==e)]; o[gn][en]=[round(1e3*w68(hh[:,2]),2),round(1e3*w68(hh[:,3]),2),round(w68(hh[:,4]),3),round(w68(hh[:,5]),3)]
    o["f_below_0.1"]=float(np.interp(.1,pg,cm)); J[nm]=o; print(f"{nm}: p median {o['median']:.2f} (10% {o['q10']:.2f}, 90% {o['q90']:.1f}) below 0.5: {100*o['f_below_0.5']:.0f}% below 1: {100*o['f_below_1']:.0f}% p_theta {pth:.2f} | chi2 median all {o['all']['chi2_median']:.2f} single {o['single']['chi2_median']:.2f} cross {o['cross']['chi2_median']:.2f}; >3 all {100*o['all']['f3']:.0f}% single {100*o['single']['f3']:.0f}% cross {100*o['cross']['f3']:.0f}% >10 all {100*o['all']['f10']:.1f}% | widths chi2<3 [res x,y um; pull x,y] single mid {o['single']['middle']} end {o['single']['end']} cross mid {o['cross']['middle']} end {o['cross']['end']}  ({time.time()-t0:.0f}s)",flush=True)
json.dump(J,open(S+"/numbers_concrete.json","w"),indent=1)
