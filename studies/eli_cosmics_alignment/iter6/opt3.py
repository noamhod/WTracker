### options with 5 um errors in both directions. "gap board" = 1.6 mm FR-4 of the OTHER stave, 7.2 mm away, wherever the track does not hit that stave's chip (a hypothesis)
from opt import *
from air import Cthin, Cair
hl=lambda x: 13.6*np.sqrt(x)*(1+.038*np.log(x)); f=.05/93.7+.05/285.7; wb=(hl(f+1.6/178.7+.1/360)/hl(f))**2
Z0=np.array([0,20,40,60,80.]); Z1=np.array([7.35,27.35,47.35,67.35,87.35]); C18=list(C)
def gap(k):
    z=k[:,5]; s=k[:,2].astype(int); allz=np.r_[Z0,Z1]; o=[q for q in allz if z[0]<q<z[-1] and np.abs(z-q).min()>1]; return Cthin(z,np.array(o),np.full(len(o),wb)) if len(o) else np.zeros((len(z),)*2)
GP=[gap(k) for k in T]; AR=[Cair(k[:,5]) for k in T]; e5=const(.005,.005)
for nm,xy,e,p,g,s in (("NOW",rawXY,cur,1100,0,0),("5 um",rawXY,e5,1100,0,0),("5 um, p800",rawXY,e5,800,0,0),("bend, 5 um, p1100",Q,e5,1100,0,0),("bend, 5 um, p800",Q,e5,800,0,0),
   ("no bend, 5 um, gap board, p4000",rawXY,e5,4000,1,0),("no bend, 5 um, gap board, p2400",rawXY,e5,2400,1,0),("bend, 5 um, gap board, p4000",Q,e5,4000,1,1),("bend, 5 um, gap board, p2400",Q,e5,2400,1,1),("bend, 5 um, gap board, p1100",Q,e5,1100,1,0)):
    C[:]=[c+(a if g else 0)+g*b for c,a,b in zip(C18,AR,GP)]; rep(nm,xy,e,th2*(1100/p)**2,bool(s))
