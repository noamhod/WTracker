from step2_common import *
import json
from scipy.stats import gaussian_kde
from spectrum import Spectrum,track_cos,theta_scale
### 13 Dec: simulated momenta at the detector under the 2 m concrete ceiling (spectrum.py); fit momenta 2.4 (used), 2.2, 2.0 (median at the
### detector, the user may re-align with these) and 1.1 GeV; spectrum table: the ceiling variants instead of the lower limits
### the fit assumes one momentum for every track (fit_theta2_pMeV = 2400). what would change with 1.1 GeV (<1/(beta p)^2>^-1/2 of the
### spectrum: the momentum whose scattering equals the average scattering) instead of 2.4 GeV (median)? same final tracks and hits:
### chi2/dof (data and the perfect-detector simulation of step2_perf.py), the chi2<3 selection as a momentum filter (simulation),
### widths of the residuals and pulls at chi2<3 (middle / end chips), and the rigid move of stave 1 (step 2, linearised on the final constants)
### 15 Dec: the reco and all three steps now use 2.2 GeV (BASE); 2.4 (the 2.4 GeV round), 2.0 and 1.1 GeV are the alternatives
BASE="2.2"; PF={"2.2":2.2,"2.4":2.4,"2.0":2.0,"1.1":1.1}; TH={k:TH2*(PFIT/v)**2 for k,v in PF.items()}
assert abs(cfg["fit_theta2_pMeV"]-2200)<1e-6
def Mof(z,CC,th2):
    n=len(z); A_=np.column_stack([np.ones(n),z-z[0]]); M=[]
    for C in CC:
        V=np.linalg.inv(np.eye(n)*SIG**2+th2*C); M.append(V-V@A_@np.linalg.solve(A_.T@V@A_,A_.T@V))
    return M
T=load(FIN["all"]); N=len(T); G=[]
for t in T:
    ds,X,L=hits(t); CC=mle_fit.scattering_structure(X[:,2],L); ch=np.array([int(q[7:]) for q in ds])
    G.append(dict(ch=ch,X=X,L=L,CC=CC,M={k:Mof(X[:,2],CC,th) for k,th in TH.items()},cr=int(len({stave(q) for q in ds})==2),s0=stave(ds[0]),
                  tx=np.polyfit(X[:,2],X[:,0],1)[0],ty=np.polyfit(X[:,2],X[:,1],1)[0],cos=track_cos(X)))
COS=np.array([g["cos"] for g in G]); SPC=Spectrum(); SPEC={}
for nm,X_,vert in (("open sky, vertical",0.,True),("open sky",0.,False),("1.5 m, 2.3 g/cm3",345.,False),("2 m, 2.3 g/cm3",460.,False),("2 m, 2.5 g/cm3",500.,False),("2.5 m, 2.3 g/cm3",575.,False),("2 m, 3.5 g/cm3",700.,False)):
    SPEC[nm]=Spectrum(X_,vert).numbers(COS); print("spectrum",nm,{k:round(x,3) for k,x in SPEC[nm].items()},flush=True)
def c2(h0,h1,M): return (h0@M[0]@h0+h1@M[1]@h1)/(2*len(h0)-4)
def loo(h0,h1,g,k):
    n=len(h0); rx,ry,vx,vy=mle_fit.loo_residuals(h0,h1,g["X"][:,2],[SIG]*n,[SIG]*n,g["L"],TH[k])
    return np.column_stack([rx,ry,rx/np.sqrt(SIG**2+vx),ry/np.sqrt(SIG**2+vy)])
### data
DC={k:np.array([c2(g["X"][:,0],g["X"][:,1],g["M"][k]) for g in G]) for k in PF}
stored=np.array([t.chi2ndof for t in T]); print("check: stored chi2/dof vs 2.2 GeV here, max |diff|",np.abs(stored-DC[BASE]).max(),flush=True)
DH={k:np.vstack([loo(g["X"][:,0],g["X"][:,1],g,k) for g in G]) for k in PF}
it=np.concatenate([[i]*len(g["ch"]) for i,g in enumerate(G)]); chh=np.concatenate([g["ch"] for g in G]); endc=np.isin(chh,[0,4,5,9])
### simulation: true p from the spectrum, 5 um, all the material; the same hits fitted with both momenta
SC={k:[] for k in PF}; SH={k:[] for k in PF}; SP=[]
for rep in range(3):
    r=np.random.default_rng(31+rep); pp=SPC.draw(r,COS); q=theta_scale(pp,PFIT); SP.append(pp)
    sc={k:[] for k in PF}; sh={k:[] for k in PF}
    for g,qq in zip(G,q):
        n=len(g["ch"]); h=[np.linalg.cholesky(np.eye(n)*SIG**2+TH2*qq**2*C)@r.normal(size=n) for C in g["CC"]]
        for k in PF: sc[k].append(c2(h[0],h[1],g["M"][k])); sh[k].append(loo(h[0],h[1],g,k))
    for k in PF: SC[k].append(np.array(sc[k])); SH[k].append(np.vstack(sh[k]))
    print("simulated",rep,flush=True)
SP=np.array(SP); SC={k:np.array(v) for k,v in SC.items()}
mode=lambda c:float((lambda x,s:x[gaussian_kde(np.r_[s,-s],bw_method=.10/np.r_[s,-s].std())(x).argmax()])(np.linspace(.02,2.5,400),c[c<6]))
w=lambda v:float((np.quantile(v,.84)-np.quantile(v,.16))/2)
cr=np.array([g["cr"] for g in G]); s0=np.array([g["s0"] for g in G])
POP={"all":np.ones(N,bool),"single-stave":cr==0,"stave 0":(cr==0)&(s0==0),"stave 1":(cr==0)&(s0==1),"cross-stave":cr==1}
OUT={"spectrum":SPEC,"chi2":{},"widths":{},"filter":{}}
st=lambda c:dict(peak=mode(c),median=float(np.median(c)),f3=float(np.mean(c>3)),f5=float(np.mean(c>5)),f10=float(np.mean(c>10)))
for pn,m in POP.items():
    OUT["chi2"][pn]={k:dict(data=st(DC[k][m]),sim=st(SC[k][:,m].ravel())) for k in PF}
    OUT["chi2"][pn]["both"]={f"data_kept_only_{k}":float(np.mean((DC[k][m]<3)&(DC[BASE][m]>=3))) for k in PF if k!=BASE}|{f"data_kept_only_{BASE}_not_{k}":float(np.mean((DC[BASE][m]<3)&(DC[k][m]>=3))) for k in PF if k!=BASE}
    print(pn,m.sum(),{k:{a:({q:round(x,3) for q,x in b.items()} if isinstance(b,dict) else round(b,3)) for a,b in v.items()} for k,v in OUT["chi2"][pn].items()})
    for k in PF:
        for cn,cm in (("middle",~endc),("end",endc)):
            ok=m[it]&(DC[k][it]<3)&cm; d=[w(DH[k][ok,j])*(1e3 if j<2 else 1) for j in range(4)]
            s=np.mean([[w(SH[k][rep][m[it]&(SC[k][rep][it]<3)&cm,j])*(1e3 if j<2 else 1) for j in range(4)] for rep in range(3)],0).tolist()
            OUT["widths"][f"{pn}|{k}|{cn}"]=dict(data=d,sim=s,nhits=int(ok.sum()))
            print(f"  widths chi2<3 p={k} {cn:6s} data res x,y {d[0]:.2f} {d[1]:.2f} pull {d[2]:.3f} {d[3]:.3f} | sim {s[0]:.2f} {s[1]:.2f} {s[2]:.3f} {s[3]:.3f}")
### the chi2<3 selection as a momentum filter (simulation, all tracks)
PB=[0.,.5,1,PFIT,10,300]   ### 13 Dec: from 0, the ceiling lets muons below 0.15 GeV through
for k in PF:
    kept=SC[k]<3; OUT["filter"][k]=dict(bins=PB,kept=[float(kept[(SP>=a)&(SP<b)].mean()) for a,b in zip(PB[:-1],PB[1:])],median_p_kept=float(np.median(SP[kept])),median_p_all=float(np.median(SP)),kept_all=float(kept.mean()))
    print("filter",k,{a:round(x,3) if isinstance(x,float) else x for a,x in OUT["filter"][k].items()})
### step 2, linearised: rigid move of stave 1 (pivot = its middle chip) that minimises the chi2 of the cross-stave tracks with chi2/dof<5,
### on top of the final constants. same tracks with both weightings, and each momentum with its own window
PV=np.array([.05,0.,47.2])
def design(g):
    X=g["X"]; n=len(X); Dx=np.zeros((n,6)); Dy=np.zeros((n,6)); tx,ty=g["tx"],g["ty"]
    for i in range(n):
        if g["ch"][i]<5: continue
        a,b,c=X[i]-PV
        Dx[i]=[1,0,-tx,-tx*b,c+tx*a,-b]; Dy[i]=[0,1,-ty,-c-ty*b,ty*a,a]
    return Dx,Dy
DD=[design(g) if g["cr"] else None for g in G]
def rigid(k,sel):
    NN=np.zeros((6,6)); bb=np.zeros(6); c=0.; nd=0
    for i in np.nonzero(sel)[0]:
        g=G[i]; Dx,Dy=DD[i]; M=g["M"][k]; h=g["X"]
        NN+=Dx.T@M[0]@Dx+Dy.T@M[1]@Dy; bb+=Dx.T@M[0]@h[:,0]+Dy.T@M[1]@h[:,1]; nd+=2*len(h)-4
    q=-np.linalg.solve(NN,bb); return q,np.sqrt(np.diag(np.linalg.inv(NN)))
U=np.array([1e3]*3+[1e3]*3)   ### mm -> um, rad -> mrad
R={}
### 15 Dec: window chi2/dof<3, that of the last iterations of step 2 in the 2.2 GeV round (<5 in the 2.4 GeV round)
WS=3.
for nm,k,sel in [(f"{BASE}, own window",BASE,(cr==1)&(DC[BASE]<WS))]+[x for k in PF if k!=BASE for x in ((f"{k}, same tracks",k,(cr==1)&(DC[BASE]<WS)),(f"{k}, own window",k,(cr==1)&(DC[k]<WS)))]:
    q,e=rigid(k,sel); R[nm]=dict(q=(q*U).tolist(),e=(e*U).tolist(),n=int(sel.sum()))
    print(f"step 2 {nm:18s} {sel.sum()} tracks: dx dy dz [um] {np.round(q[:3]*1e3,2)} +- {np.round(e[:3]*1e3,2)}  rx ry rz [mrad] {np.round(q[3:]*1e3,4)} +- {np.round(e[3:]*1e3,4)}")
OUT["step2"]=R
json.dump(OUT,open(S+"/numbers_momentum.json","w"),indent=1)
