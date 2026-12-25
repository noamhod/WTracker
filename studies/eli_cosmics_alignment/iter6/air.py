### (1) the air between the planes as a continuous scatterer: effect on the chi2 and pulls. (2) where along z does the scattering happen (single-stave tracks, momentum spectrum free)
import mix; from mix import *
from opt import rep,const,Q
import opt
hl=lambda x: 13.6*np.sqrt(x)*(1+.038*np.log(x)); f=.05/93.7+.05/285.7; Xa=303900.
def Cthin(z,zs,w): A=np.maximum(z[:,None]-zs[None,:],0)*np.sqrt(w)[None,:]; return A@A.T
def Cair(z,nsub=6):
    ### slices of air between consecutive hits, weight relative to theta^2 of one Si+Kapton plane (common log term)
    o=np.zeros((len(z),len(z)))
    for a,b in zip(z[:-1],z[1:]):
        d_=(b-a)/nsub; zs=a+(np.arange(nsub)+.5)*d_; o+=Cthin(z,zs,np.full(nsub,(d_/Xa)/f))
    return o
def incl(i,ax): 
    k=T[i]; m=[np.polyfit(k[:,5],k[:,q],1)[0] for q in (3,4)]; s=1+m[0]**2+m[1]**2; return s**1.5*(1+m[ax]**2)
if __name__=="__main__":
    part=sys.argv[2]
    if part=="chi":
        air=[Cair(k[:,5]) for k in T]; C0=list(C); e5=const(.005,.005)
        for nm,th,add in (("5 um, p=1100",th2,0),("5 um, p=1100, with air",th2,1),("5 um, p=800",th2*(1100/800)**2,0),("5 um, p=800, with air",th2*(1100/800)**2,1)):
            C[:]=[c+add*a for c,a in zip(C0,air)]; rep(nm,Q,e5,th)
    else:
        sv=int(part); g0=mix.G; mix.G=[g for g in g0 if g["m"]==5]; keep=np.where(TY==sv)[0]
        g=mix.G[0]; s=np.isin(g["r"],keep); 
        for q in list(g): 
            if q!="m": g[q]=g[q][s]
        bd=np.stack([T[i][:,hc["py"]]>=432 for i in g["r"]]); Z=g["z"]
        def lnl(fr,de,R):
            w=np.where(bd,R,1.); g["C"]=np.stack([ (1-fr)*Cthin(z,z,ww)+fr*Cthin(z,z[:-1]+de,np.ones(4)) + (fr==0)*0 for z,ww in zip(Z,w)]); L=logL([.0042,.0048],"const"); return -2*em(L[g["r"]],nit=500)[1]
        base=min((lnl(0,0,R),R) for R in (2,3,4)); print(f"stave {sv}: {s.sum()} tracks. all scattering at the planes: best strip ratio {base[1]}, reference 0")
        for fr in (.3,.6,1.):
            print(f"  fraction {fr:.1f} of the scattering at distance d after each plane: "+"  ".join(f"d={de:.1f}:{min(lnl(fr,de,R) for R in ((3,) if fr<1 else (1,)))-base[0]:+.0f}" for de in (2.5,5,7.2,10,12.8,15,17.5)),flush=True)
