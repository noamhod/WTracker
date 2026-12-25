### numbers for the figure: bend profile per stave from residuals, chi2 now/after, toys; and the effective board entry for the config
import mix; from mix import *
import poly; from poly import terms
from scipy.optimize import brentq
hl=lambda x: 13.6*np.sqrt(x)*(1+.038*np.log(x)); b=.05/93.7+.05/285.7; xt=brentq(lambda x: hl(x)**2-3*hl(b)**2,b,.02); print("R=3: extra x/X0 %.5f = %.3f mm FR4 (no glue)"%(xt-b,(xt-b)*178.7))
Qc=np.load(H+"/corr.npz")["quad"]; raw=np.concatenate([k[:,[3,4]] for k in T]); P2=np.load(H+"/P2.npz"); tm=[tuple(q) for q in P2["tm"]]
A=np.concatenate(T); CH=A[:,1].astype(int); hit=np.repeat(np.arange(NT),n); c2=np.load(H+"/cv2.npy")
### residual of each hit if only ITS OWN bend is left uncorrected: leave-one-out with the corrected hits, then its own z-shift added back
r=np.zeros((off[-1],4)); m=np.zeros((off[-1],2))
Pfull=P2["P"]; u=(A[:,3]-CEN[CH,0])/7.; v=(A[:,4]-CEN[CH,1])/15.; zt=np.stack([u**a*v**c for a,c in tm],1)
for i,k in enumerate(T):
    s=slice(off[i],off[i+1]); z=k[:,hc["z"]]; X=np.c_[np.ones(len(z)),z-z[0]]
    for a in (0,1):
        Vi=np.linalg.inv(np.eye(len(z))*(.0042,.0048)[a]**2+th2*C[i]); B=Vi@X; G_=np.linalg.inv(X.T@B); M=Vi-B@G_@B.T; y=Qc[s][:,a]; D=np.diag(M); r[s,a]=M@y/D; r[s,2+a]=1/D; m[s,a]=(G_@B.T@y)[1]
quad=[j for j,q in enumerate(tm) if sum(q)==2]; own=(zt[:,quad]*Pfull[CH][:,[3+j for j in quad]]).sum(1)   ### own bend (z shift) in mm
r0=r[:,:2]+m*own[:,None]   ### add back: the hit is left where the flat chip puts it
ok=c2[hit]<3; out={}
for st,chs in ((0,range(5)),(1,range(5,10))):
    s=ok&np.isin(CH,list(chs)); ed=np.linspace(-15,15,16); y=15*v; xs=[];zs=[];es=[]
    for a,b_ in zip(ed[:-1],ed[1:]):
        q=s&(y>=a)&(y<b_)&(abs(u)<.5); w=1/r[q,2:]; num=(w*r0[q]*m[q]).sum(); den=(w*m[q]**2).sum(); xs.append(.5*(a+b_)); zs.append(1e3*num/den); es.append(1e3/np.sqrt(den))
    out[f"z{st}"]=np.array([xs,zs,es]); print(st,np.round(zs,0),"+-",np.round(es,0))
import opt; from opt import run,const,cur
out["now"]=CHI; C18=list(C); C[:]=[Cg(k[:,hc["z"]],np.where(k[:,hc["py"]]>=432,3.,1.)) for k in T]; out["after"]=run(Qc,const(.0042,.0048),th2*(1100/700)**2)[0]; C[:]=C18
from toy import toy
out["toy_cfg"]=toy(.262,18.4,0,(.0042,.0048),nrep=4); out["toy_fit"]=toy(1.49,3,0,(.0042,.0048),nrep=4); out["cv2"]=c2
np.savez(H+"/fig.npz",**out)
