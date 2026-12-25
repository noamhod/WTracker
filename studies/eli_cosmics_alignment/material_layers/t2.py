### (a) the code's layers against my independent offline version; (b) brute force: inclined tracks, 3D kicks in every layer
import sys,os,numpy as np
S="/private/tmp/claude-501/s/118996329043/scratchpad/impl/"; sys.argv=["x","none"]; sys.path.insert(0,"/private/tmp/claude-501/s/118996329043/scratchpad/it6")
import com; from com import *
import boards; from boards import *
f=.05/93.7+.05/285.7; fb=1.6/178.7; Xa=303900.
CC=np.load(S+"C_on.npy",allow_pickle=True); bad=[]; dif=[]
for i in range(NT):
    k=T[i]; z=k[:,5]; m=np.polyfit(z,k[:,3],1)[0],np.polyfit(z,k[:,4],1)[0]; s2=1+m[0]**2+m[1]**2
    o=[(q[0],fb if q[1] in (1,2) else f) for q in layers(i,ylen=15.5,redge=427.5,rlo=-56.5)]
    for a,b in zip(z[:-1],z[1:]): mm,h_=(a+b)/2,(b-a)/(2*np.sqrt(3)); o+=[(mm-h_,(b-a)/2/Xa),(mm+h_,(b-a)/2/Xa)]
    zs=np.array([q[0] for q in o]); x=np.array([q[1] for q in o])*np.sqrt(s2); w=x*(1+.038*np.log(x.sum()))**2/(f*(1+.038*np.log(f))**2)
    A_=np.maximum(z[:,None]-zs[None,:],0); Cc=(A_*w)@A_.T*s2; c=CC[i].reshape(2,len(z),len(z)); 
    ### code order = detector order of the track
    tot=lambda M: np.sort(np.linalg.eigvalsh(M))[-1]
    dif.append(tot(c[0])/tot(Cc*(1+m[0]**2))-1)
dif=np.array(dif); print("code vs offline map, largest eigenvalue of Cx: median %.1e, within 1%%: %.2f%%, within 5%%: %.2f%% of %d tracks"%(np.median(np.abs(dif)),100*np.mean(np.abs(dif)<.01),100*np.mean(np.abs(dif)<.05),NT))
### brute force
rng=np.random.default_rng(2); N=400000; th=1e-4; mx,my=.15,.45; s2=1+mx**2+my**2; zs=np.array([0.,6.4,20.]); ze=np.array([20.,40.,60.]); d=np.tile(np.array([mx,my,1.])/np.sqrt(s2),(N,1)); p=np.zeros((N,2)); out=np.zeros((N,3,2)); zc=0.; ev=sorted([(q,0) for q in zs]+[(q,1) for q in ze],key=lambda q:(q[0],-q[1])); j=0
for q,kind in ev:
    p=p+d[:,:2]/d[:,2:]*(q-zc); zc=q
    if kind==1: out[:,j]=p; j+=1
    else:
        a=np.cross(d,[0,0,1.]); a/=np.linalg.norm(a,axis=1,keepdims=True); b=np.cross(d,a); g=rng.normal(0,th,(N,2)); d=d+g[:,:1]*a+g[:,1:]*b; d/=np.linalg.norm(d,axis=1,keepdims=True)
A_=np.maximum(ze[:,None]-zs[None,:],0); C0=A_@A_.T*th**2
for a,fa,nm in ((0,s2*(1+mx**2),"x"),(1,s2*(1+my**2),"y")): r=np.cov(out[:,:,a].T)/(fa*C0); print(f"brute force / formula, inclined track, {nm}: {r.min():.4f} .. {r.max():.4f}  (inclination factor {fa:.3f})")
### tracks where the two maps differ: how close is a crossing to an edge of a board, opening or chip?
bad=np.where(np.abs(dif)>.01)[0]; near=[]; every=[]
def dist(i):
    k=T[i]; z=k[:,5]; b=9.
    for c in range(10):
        for zl in (DET[c,2],DET[c,2]+(.8 if c<5 else -.8)):
            if not z[0]<zl<z[-1]: continue
            x,y=np.interp(zl,z,k[:,3]),np.interp(zl,z,k[:,4]); yl=abs(y-DET[c,1]); v=(LOC[c][0]*x+LOC[c][1])*.02688-6.881
            b=min(b,abs(yl-15.5),abs(yl-14.97),abs(yl-35),abs(yl-15),abs(v-4.6),abs(v-6.88),abs(v+6.88),abs(v+8.4),abs(v+7.69))
    return b
g=np.array([dist(i) for i in bad]); print("differing tracks %d; distance of their closest crossing to an edge: 95%% below %.3f mm"%(len(bad),np.quantile(g,.95)),"| between rows -30..0 of a chip without a hit counted as chip offline, not in the code")
