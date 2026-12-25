### the bow again, now with the CAD material map (both boards = config FR-4), 5 um errors
import com,sys; from com import *
import boards; R=18.4; p=float(sys.argv[2])
if sys.argv[3]=="cad": com.C[:]=[cov(i,boards.layers(i),R,R) for i in range(NT)] if False else [boards.cov(i,boards.layers(i),R,R) for i in range(NT)]
com.th2=th2*(1100/p)**2
import bendtest; from bendtest import *
_c=bendtest.cols
def cols2(name,m):
    if name=="perstave": mx,my=m[:,0],m[:,1]; return [(-mx*f,-my*f,ST*2+j,4,.1) for j,f in enumerate((u*u,v*v))]
    return _c(name,m)
bendtest.cols=cols2
pr=lambda nm,c: print(f"{nm:40s} median chi2/dof: cross 5 hits {np.median(c[(TY==2)&(n==5)]):.3f}  6+ {np.median(c[(TY==2)&(n>5)]):.3f}  single {np.median(c[TY<2]):.3f}",flush=True)
print("map",sys.argv[3],"p",p); pr("as is",chi(XY0)); 
for nm,x in (("flat chips, all rigid freedom",[]),("+ rivals (9/chip)",["pitch","inplane","angle"]),("+ bow per stave (4 numbers)",["perstave"]),("+ bow+twist per chip",["quad"])):
    out,c,D,sel=cv(XY0,["flat"]+x); pr(nm,c)
    if x==[]: D0,cs0=D,c
    if x==["perstave"]: D1=D
good=cs0<5; cd=lambda XY: chi(XY)*(2*n-4)
for nm,s in (("all",good),("single",good&(TY<2)),("cross",good&(TY==2)),("runs 53-56",good&(RUN<57)),("runs 57-59",good&(RUN>=57))):
    p0,_e=fit(XY0,D0,s); q,e=fit(XY0,D1,s); a,b=1e3*q[-4:],1e3*e[-4:]; d_=(cd(corr(XY0,D0,p0))-cd(corr(XY0,D1,q)))[s].sum()
    print(f"  {nm:10s} N {s.sum():5d} | stave 0 short {a[0]:+.0f}+-{b[0]:.0f} long {a[1]:+.0f}+-{b[1]:.0f} | stave 1 short {a[2]:+.0f}+-{b[2]:.0f} long {a[3]:+.0f}+-{b[3]:.0f} | chi2 drop {d_:.0f} of {cd(corr(XY0,D0,p0))[s].sum():.0f}",flush=True)
