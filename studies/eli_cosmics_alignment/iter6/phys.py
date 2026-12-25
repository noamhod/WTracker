### with the PHYSICAL sea-level spectrum (Reyna vertical muons + PDG e+-), how much material does the scattering need? free: base theta*p (K), position errors. board rows: ratio R
import mix; from mix import *
p=np.geomspace(.01,200,4000) ### GeV
l=np.log10(p); mu=.00253*1e4*p**-(.2455+1.288*l-.2555*l**2+.0209*l**3)*(p>.1)        ### /m2/s/sr/GeV
### e+-: integral 30,6,0.2 above 0.01,0.1,1 GeV, log-log interpolated
li=np.interp(l,[-2,-1,0,1,2.4],np.log10([30,6,.2,.2/30**1.3,.2/30**1.3/60])); el=-np.gradient(10**li,p)
bmu=p/np.sqrt(p**2+.10566**2); dp=np.gradient(p); print("integrals: muons >1 GeV %.0f, >0.1 GeV %.0f; e >10 MeV %.0f /m2/s/sr"%((mu*dp)[p>1].sum(),(mu*dp).sum(),(el*dp).sum()))
le=np.log(TH); ed=np.r_[-99,0.5*(le[1:]+le[:-1]),99]
def wts(K,fe):
    a,_=np.histogram(np.log(1e-3*K/(p*bmu)),ed,weights=mu*dp); b,_=np.histogram(np.log(1e-3*K/p),ed,weights=el*dp*fe); w=a+b; return w/w.sum()
def setC(R):
    for g in mix.G:
        bd=np.stack([T[i][:,hc["py"]]>=432 for i in g["r"]]); g["C"]=np.stack([Cg(z,q) for z,q in zip(g["z"],np.where(bd,R,1.))])
def lnl(L,w): m=L.max(1,keepdims=True); return -2*float((np.log(np.exp(L-m)@w+1e-300)+m[:,0]).sum())
if __name__=="__main__":
    best=None
    for R in (2.,3.,4.):
        setC(R)
        for sx,sy in ((.0042,.0048),(.0045,.0051),(.0048,.0054)):
            L=logL([sx,sy],"const"); fr=-2*em(L,nit=600)[1]
            for fe in (0.,.5,1.):
                v=[(lnl(L,wts(K,fe)),K) for K in np.geomspace(.2,3,28)]; b=min(v); best=min(best or (9e9,),(b[0],b[1],fe,R,sx)); print(f"R {R} sig {1e3*sx:.1f}/{1e3*sy:.1f} e-frac x{fe}: K {b[1]:.2f} GeV mrad  -2lnL {b[0]:.0f}  (free spectrum {fr:.0f})",flush=True)
    print("best",best)
    def hl(x): return 13.6*np.sqrt(x)*(1+.038*np.log(x))
    xs=np.geomspace(3e-4,.05,2000)
    print("config: base x/X0 %.5f K %.3f; board x/X0 %.5f K %.3f"%(.05/93.7+.05/285.7,hl(.05/93.7+.05/285.7),.05/93.7+.05/285.7+1.6/178.7+.1/360,hl(.05/93.7+.05/285.7+1.6/178.7+.1/360)))
    print("K -> x/X0:",[(round(k,2),round(float(np.interp(k,hl(xs),xs)),4)) for k in (best[1],best[1]*np.sqrt(best[3]))])
