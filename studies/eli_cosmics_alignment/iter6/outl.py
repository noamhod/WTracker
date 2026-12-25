from fitmat import *
d0=np.load(H+f"/cadfit_{K}.npz")["p"]
best=lambda: min(val(m*d0[0],m*d0[1],d0[2:]) for m in (.8,1.,1.25))
prep(); r=best(); print("board half size [mm]:",{o:round(best()-r) for o in (33,34,34.5,35.5,36,37) if prep(out=o) is not None})
prep(ylen=15.5,redge=427.5); print("opening 15.5 mm, row 427.5: %+.0f"%(best()-r))
