### corrected hits (cross-validated): no bend / bow only (uu,vv + tilts) / full quadratic. saves coordinates per track
from poly import *
tm,PRE=setup(2); ev=np.arange(NT)%2==0; good=np.load(H+"/cv2.npy")<5; iuv=3+tm.index((1,1)); out={}
def drop(PRE,cols):
    r=[]
    for c,Jx,Jy,Mx,My,x,y in PRE:
        Jx,Jy=Jx.copy(),Jy.copy(); Jx[:,cols]=0; Jy[:,cols]=0; r.append((c,Jx,Jy,Mx,My,x,y))
    return r
itl=[3+tm.index(q) for q in ((1,0),(0,1))]
for nm,Q in (("quad",PRE),("bow",drop(PRE,[iuv])),("bowonly",drop(PRE,[iuv]+itl))):
    XY=[None]*NT; o=np.zeros(NT)
    for a in (ev,~ev):
        P_,E_,_=fit(Q,a&good,tm); c=chis(Q,P_); o[~a]=c[~a]
        for i in np.where(~a)[0]:
            ch,Jx,Jy,_,_,x,y=Q[i]; XY[i]=np.c_[x+(Jx*P_[ch]).sum(1),y+(Jy*P_[ch]).sum(1)]
    print(show(o,f"{nm:8s}")); out[nm]=np.concatenate(XY)
np.savez(H+"/corr.npz",**out)
