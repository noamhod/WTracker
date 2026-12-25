### scan the opening of the carrier board: half length along the chip, the short-side edges, and where the boards sit along z
from fitmat import *
d0=np.load(H+f"/cadfit_{K}.npz")["p"]
def go(lab,**kw):
    L=prep(**kw); b=min((val(m*d0[0],m*d0[1],d0[2:]),m) for m in (.75,1.,1.3)); nb=sum(q[1]==2 for l in L for q in l); print(f"  {lab:34s} {b[0]:.0f}  (x{b[1]}) other-board crossings {nb}",flush=True); return b[0]
print("reference"); r=go("CAD opening")
print("half length of the opening along the chip [mm]");
for y in (9,11,12,13,14,15,17): go(f"{y}",ylen=y)
print("far short-side edge of the opening [readout row]")
for q in (-150,0,20,40,60): go(f"row {q}",rlo=q)
print("near edge (config 431.5)")
for q in (410,425,440,455): go(f"row {q}",redge=q)
print("board centre relative to the chip plane, away from the pair's outer side [mm]")
for o in (-.8,0.01,.8,1.6): go(f"{o}",off=o)
