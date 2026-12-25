### width of the local kink (second difference of 3 neighbouring hits of the same stave, 20 mm apart) against y. no momentum, no fit, no bend
from com import *
import sys
tri=[]
for i in range(NT):
    if TY[i]==2: continue
    k=T[i]
    if len(k)!=5: continue
    st=k[:,hc["py"]]>=432
    for j in (1,2,3):
        if st[j-1] or st[j] or st[j+1]: continue
        tri.append((TY[i],k[j,4],k[j,3],k[j-1,3]-2*k[j,3]+k[j+1,3],k[j-1,4]-2*k[j,4]+k[j+1,4],k[j+1,4]-k[j-1,4],RUN[i] if "RUN" in globals() else 0,j,i))
t_=np.array(tri)
for j in (1,2,3):
  for s in (0,1):
    m=(t_[:,0]==s)&(t_[:,7]==j)
    for q in (3,4): t_[m,q]-=np.median(t_[m,q])
def wq(v,f): return np.quantile(np.abs(v),f)
for s,ed,pred in ((0,[12.4,15.7,20,24,28,31,33,35,37,39,42.5],"board of stave 1: hatch below 15.7, FR-4 15.7..35, nothing above 35"),(1,[-15,-13,-11,-9,-7.6,-5,-2,2,6,9,11.7,15],"board of stave 0: nothing below -7.6, FR-4 -7.6..11.7, hatch above 11.7")):
    print("stave",s,"|",pred)
    for a,b in zip(ed[:-1],ed[1:]):
        m=(t_[:,0]==s)&(t_[:,1]>=a)&(t_[:,1]<b); n=m.sum()
        if n<30: print(a,b,n); continue
        rng=np.random.default_rng(1); o=[]
        for q in (3,4):
            for f in (.5,.8):
                v=t_[m,q]; bs=[wq(rng.choice(v,n),f) for _ in range(200)]; o.append("%5.1f+-%.1f"%(1e3*wq(v,f),1e3*np.std(bs)))
        print("  y %6.1f..%5.1f N %5d | x kink: 50%% below %s, 80%% below %s | y kink: %s, %s  um"%((a,b,n)+tuple(o)))
