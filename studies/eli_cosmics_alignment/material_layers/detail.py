### which ingredients of the material description do the data want? hits as they are (no bow), free momentum spectrum, free constant hit errors
import sys; sys.argv=["x","none"]
from mix import *
import mix, boards; from boards import *
f=.05/93.7+.05/285.7; fb=1.6/178.7+.1/360; Xa=303900.
Lr=[layers(i,ylen=15.5,redge=427.5) for i in range(NT)]
SL=np.array([[np.polyfit(k[:,5],k[:,q],1)[0] for q in (3,4)] for k in T]); SEC=np.sqrt(1+(SL**2).sum(1))
def build(i,log="layer",path=False,proj=False,air=False,bscale=1.,old=False):
    k=T[i]; z=k[:,5]; o=[]
    if old: o=[(q[0],f+(fb if 432<=r<=511 else 0)) for q,r in zip(Lr[i],k[:,hc["py"]])]; o=[(z[a],f+(fb if 432<=k[a,hc["py"]]<=511 else 0)) for a in range(len(z))]
    else: o=[(q[0],fb*bscale if q[1] in (1,2) else f) for q in Lr[i]]
    if air:
        for a,b in zip(z[:-1],z[1:]): m,h_=(a+b)/2,(b-a)/(2*np.sqrt(3)); o+=[(m-h_,(b-a)/2/Xa),(m+h_,(b-a)/2/Xa)]
    zs=np.array([q[0] for q in o]); x=np.array([q[1] for q in o])*(SEC[i] if path else 1.)
    lg=(1+.038*np.log(x)) if log=="layer" else (1+.038*np.log(x.sum())); w=x*lg**2/(f*(1+.038*np.log(f))**2)
    A_=np.maximum(z[:,None]-zs[None,:],0); Cc=(A_*w)@A_.T; s2=SEC[i]**2
    return (Cc*s2*(1+SL[i,0]**2),Cc*s2*(1+SL[i,1]**2)) if proj else (Cc,Cc)
def logL2(s):
    L=np.zeros((NT,len(TH)))
    for g in mix.G:
        I=np.eye(g["m"]); X=np.stack([np.ones_like(g["z"]),g["z"]-g["z"][:,:1]],2)
        for v,e,CC in ((g["x"],s[0],g["Cx"]),(g["y"],s[1],g["Cy"])):
            V=e**2*I+TH[None,:,None,None]**2*CC[:,None]; Vi=np.linalg.inv(V); XV=X.transpose(0,2,1)[:,None]@Vi; A_=XV@X[:,None]; u=XV@v[:,None,:,None]
            q=np.einsum("ti,taij,tj->ta",v,Vi,v)-np.einsum("taij,taij->ta",u,np.linalg.solve(A_,u)); L[g["r"]]+=-.5*(q+np.linalg.slogdet(V)[1]+np.linalg.slogdet(A_)[1])
    return L
def go(nm,sc=(1.,),**kw):
    b=(9e9,)
    for bs in sc:
        B=[build(i,bscale=bs,**kw) for i in range(NT)]
        for g in mix.G: g["Cx"]=np.stack([B[i][0] for i in g["r"]]); g["Cy"]=np.stack([B[i][1] for i in g["r"]])
        for s in ((.0042,.0055),(.0045,.006),(.0048,.0064)):
            L=logL2(s); w,l,_=em(L,nit=400); b=min(b,(-2*l,bs,s,[round(-2*em(L[TY==t_],nit=300)[1]) for t_ in (0,1,2)]),key=lambda q:q[0])
    global R0; R0=b if nm=="today's map" else R0
    print(f"{nm:62s} {b[0]-R0[0]:+7.0f}  [stave0 {b[3][0]-R0[3][0]:+d} stave1 {b[3][1]-R0[3][1]:+d} cross {b[3][2]-R0[3][2]:+d}]  board x{b[1]} err {1e3*b[2][0]:.1f}/{1e3*b[2][1]:.1f}",flush=True)
go("today's map",old=True); go("CAD boards, log per layer (as the code)"); go("CAD boards, log of the whole path",log="all"); go("  + inclined path length",log="all",path=True)
go("  + projection of the angle",log="all",path=True,proj=True); go("  + air",log="all",path=True,proj=True,air=True); go("  (air without projection)",log="all",path=True,air=True)
go("all, board thickness free",sc=(.6,.8,1.25,1.5),log="all",path=True,proj=True,air=True)
