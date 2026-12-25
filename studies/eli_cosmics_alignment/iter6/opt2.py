import opt; from opt import *
C18=list(C); bd=[k[:,hc["py"]]>=432 for k in T]; C3=[Cg(k[:,hc["z"]],np.where(b,3.,1.)) for k,b in zip(T,bd)]
def setc(q): C[:]=q
hb=np.concatenate(bd)
def bpull(c,R): 
    m=c[hit]<3; w=lambda s: 1.4826*np.median(np.abs(R[s][:,2:]),0); a,b=w(m&hb),w(m&~hb); return f"      robust pull on board rows x {a[0]:.2f} y {a[1]:.2f}, elsewhere x {b[0]:.2f} y {b[1]:.2f}"
for nm,xy,e,p,q,s in (("NOW",rawXY,cur,1100,C18,0),
   ("config only: 5um, p1100",rawXY,const(.005,.005),1100,C18,1),("config only: 5um, p800",rawXY,const(.005,.005),800,C18,0),("config only: 4.5um, p800",rawXY,const(.0045,.0045),800,C18,0),("config only: 4.5um, p800, R3",rawXY,const(.0045,.0045),800,C3,1),("config only: 5um, p800, R3",rawXY,const(.005,.005),800,C3,0),
   ("bend + 4.5um, p800, R3",Q,const(.0045,.0045),800,C3,1),("bend + 4.5um, p700, R3",Q,const(.0045,.0045),700,C3,1),("bend + 5um, p800, R3",Q,const(.005,.005),800,C3,0),("bend + 4.2/4.8um, p800, R3",Q,const(.0042,.0048),800,C3,1),("bend + 4.2/4.8um, p700, R3",Q,const(.0042,.0048),700,C3,1)):
    setc(q); c,R=rep(nm,xy,e,th2*(1100/p)**2,bool(s)); print(bpull(c,R),flush=True)
