### finer edges, and extra material inside the openings (tracks that cross a board's opening between their first and last hit)
from fitmat import *
d0=np.load(H+f"/cadfit_{K}.npz")["p"]
best=lambda: min((val(m*d0[0],m*d0[1],d0[2:]),m) for m in (.8,1.,1.25))
prep(); r=best()[0]
print("half length:",{y:round(min(val(m*d0[0],m*d0[1],d0[2:]) for m in (.8,1.,1.25))-r) for y in (15.0,15.2,15.4,15.6,16.0,16.4) if prep(ylen=y) is not None})
print("near edge  :",{y:round(min(val(m*d0[0],m*d0[1],d0[2:]) for m in (.8,1.,1.25))-r) for y in (405,415,420,425,428,435) if prep(redge=y) is not None})
### extra thin layer in the opening of every board that is crossed through its opening
def opened(i,which):
    k=T[i]; z=k[:,5]; o=[]; hitc=set(k[:,1].astype(int))
    for c in range(10):
        s=0 if c<5 else 1; zb=DET[c,2]+(.8 if s==0 else -.8)
        if not (z[0]<zb<z[-1]): continue
        x,y=np.interp(zb,z,k[:,3]),np.interp(zb,z,k[:,4]); yl=abs(y-DET[c,1]); row=LOC[c][0]*x+LOC[c][1]
        if yl<15.725 and -54<row<431.5: o.append(zb)
    z0=np.array(o); A_=np.maximum(z[:,None]-z0[None,:],0); return A_@A_.T
prep(); op=[opened(i,0) for i in range(NT)]; 
for g in mix.G: g["O"]=np.stack([op[i] for i in g["r"]])
def v2(x,m):
    for g in mix.G: g["C"]=g["B"][0]+m*d0[0]*g["B"][1]+m*d0[1]*g["B"][2]+x*g["O"]
    return -2*em(logL(d0[2:],"const"),nit=400)[1]
### the opening layer is degenerate with the chip itself for hit planes, so compare with boards at fixed FR-4/chip ratio too
for x in (0,.25,.5,1,2,4): print(f"extra layer in the openings = {x} chips: {min(v2(x,m) for m in (1.,1.25,1.6,2.2,3.))-r:+.0f}",flush=True)
### the part of the telescope with no other board at all: chip-only scattering from the second differences
