### absolute scale: physical sea-level spectrum (muons + electrons), CAD boards. which base angle*momentum K (GeV mrad per Si+Kapton plane) and which board ratio fit?
from fitmat import *
from phys import wts,lnl
hl=lambda x: 13.6*np.sqrt(x)*(1+.038*np.log(x)); f=.05/93.7+.05/285.7; fb=1.6/178.7+.1/360
prep(); r=[]
for R in (6,9,12,18.4):
    for s in ((.0042,.0048),(.0045,.0051),(.0048,.0054)):
        for g in mix.G: g["C"]=g["B"][0]+R*(g["B"][1]+g["B"][2])
        L=logL(s,"const"); fr=-2*em(L,nit=400)[1]
        for fe in (0,.5,1.):
            b=min((lnl(L,wts(k,fe)),k) for k in np.geomspace(.15,1.5,36)); r.append((b[0],R,s,fe,b[1],fr))
r.sort(); 
for q in r[:6]: print("-2lnL %.0f (free spectrum %.0f)  R %.1f err %.1f/%.1f e-frac %.1f  K %.3f GeV mrad -> board K %.2f"%(q[0],q[5],q[1],1e3*q[2][0],1e3*q[2][1],q[3],q[4],q[4]*np.sqrt(q[1])))
for R in (6,9,12,18.4): q=min(x for x in r if x[1]==R); print("best for R %.1f: %.0f, K %.3f, board K %.2f"%(R,q[0]-r[0][0],q[4],q[4]*np.sqrt(R)))
print("config by Highland: plane K %.3f, board alone %.3f, ratio %.1f | with the whole-telescope log (x sum ~ 5 planes+4 boards): plane %.3f board %.3f"%(hl(f),hl(fb),(hl(fb)/hl(f))**2,13.6*np.sqrt(f)*(1+.038*np.log(5*f+4*fb)),13.6*np.sqrt(fb)*(1+.038*np.log(5*f+4*fb))))
