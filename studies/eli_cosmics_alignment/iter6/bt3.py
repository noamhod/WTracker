### is the SIZE of the bow stable? shared bow, separately per stave, from independent subsamples. 5 um errors, rigid freedom always refitted
import bendtest; from bendtest import *
_c=bendtest.cols
def cols2(name,m):
    if name=="perstave": mx,my=m[:,0],m[:,1]; return [(-mx*f,-my*f,ST*2+j,4,.1) for j,f in enumerate((u*u,v*v))]
    return _c(name,m)
bendtest.cols=cols2
XY=XY0; D0=design(["flat"],slopes(XY)); D=design(["flat","perstave"],slopes(XY)); out,c,_,_=cv(XY,["flat","shared"]); good=c<5; y=15*v; my=slopes(XY)[off[:-1],1]; mx=slopes(XY)[off[:-1],0]
ymax=np.array([np.abs(y[off[i]:off[i+1]]).max() for i in range(NT)]); sl=np.hypot(mx,my)
def tot(p,D_,s): q=corr(XY,D_,p); cc=chi(q)*(2*n-4); return cc[s].sum()
for nm,s in (("all",good),("single-stave only",good&(TY<2)),("cross-stave only",good&(TY==2)),("single, slope<0.15",good&(TY<2)&(sl<.15)),("single, slope>0.15",good&(TY<2)&(sl>.15)),("all hits within 10 mm of centre",good&(ymax<10)),("cross, 5 hits",good&(TY==2)&(n==5)),("cross, 6+ hits",good&(TY==2)&(n>5)),("cross, slope<0.3",good&(TY==2)&(sl<.3)),("cross, slope>0.3",good&(TY==2)&(sl>.3)),("runs 53-56",good&(RUN<57)),("runs 57-59",good&(RUN>=57))):
    p0,_e=fit(XY,D0,s); p,e=fit(XY,D,s); d_=tot(p0,D0,s)-tot(p,D,s); a,b=1e3*p[-4:],1e3*e[-4:]
    print(f"{nm:32s} N {s.sum():5d} | stave 0: short {a[0]:+4.0f}+-{b[0]:2.0f} long {a[1]:+4.0f}+-{b[1]:2.0f} | stave 1: short {a[2]:+4.0f}+-{b[2]:2.0f} long {a[3]:+4.0f}+-{b[3]:2.0f} | chi2 drop {d_:7.0f} of {tot(p0,D0,s):.0f} (4 numbers)",flush=True)
