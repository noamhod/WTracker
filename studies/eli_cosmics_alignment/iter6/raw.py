### fit-free look: flat-chip alignment only, no bend anywhere. slope of the residual vs track slope = apparent z offset of the hit; compare chip ends and centre
from bendtest import *
XY=np.load(H+"/flatXY.npy"); c=chi(XY); R=np.zeros((len(A),2)); VV=np.zeros(len(A)); m=slopes(XY)
for i in range(NT):
    s=slice(off[i],off[i+1]); D=np.diag(ML[i]); R[s]=ML[i]@XY[s]/D[:,None]; VV[s]=1/D
ok=(c<8)[hit]; y=15*v
for sv in (0,1):
    for a,nm in ((0,"x residual vs x slope"),(1,"y residual vs y slope")):
        o=[]
        for lo,hi in ((-15,-11),(-11,-5),(-5,5),(5,11),(11,15)):
            s=ok&(ST==sv)&(y>=lo)&(y<hi); w=1/VV[s]; X=np.c_[np.ones(s.sum()),m[s,a]]; H_=np.linalg.inv((X*w[:,None]).T@X); b=H_@((X*w[:,None]).T@R[s,a]); rr=R[s,a]-X@b; f=np.sqrt(np.mean(rr**2*w)); o.append(f"{-1e3*b[1]:+4.0f}+-{1e3*f*np.sqrt(H_[1,1]):.0f}")
        print(f"stave {sv}, {nm}: apparent height [um] at y in (-15,-11) (-11,-5) (-5,5) (5,11) (11,15): "+"  ".join(o))
