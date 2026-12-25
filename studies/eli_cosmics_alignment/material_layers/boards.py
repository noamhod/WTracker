### scattering matrix from the CAD: both carrier boards of every pair, each with its own opening. x/X0 is turned into theta^2 per layer, relative to one Si+Kapton plane
from com import *
DET=np.array([cfg["rdetectors"][q] for q in cfg["detectors"]],float); DET[5:]+=[0.793968,0.028609,0.145508]
HX=13.05; LOC=[]                                     ### local row from lab x, per chip (from the hits)
pid={}
A=np.concatenate(T); 
for c in range(10):
    m=A[:,1].astype(int)==c; LOC.append(np.polyfit(A[m,3],A[m,hc["py"]],1) if m.sum() else (0,0))
def layers(i,ylen=15.725,rlo=-54.,redge=431.5,off=.8,out=35.):
    """(z, x, y, chip, kind) of all the boards and chips between the first and last hit. kind: 0 hit plane, 1 own board (strip), 2 other board, 3 chip crossed without a hit"""
    k=T[i]; z=k[:,5]; o=[]; hitc=set(k[:,1].astype(int)); st=set(k[:,2].astype(int))
    for a in range(len(z)): o.append((z[a],0,0.,int(k[a,1])))
    for c in range(10):
        s=0 if c<5 else 1; zc=DET[c,2]; zb=zc+(off if s==0 else -off)
        if not (z[0]<zb<z[-1]): continue
        x,y=np.interp(zb,z,k[:,3]),np.interp(zb,z,k[:,4]); yl=y-DET[c,1]; row=LOC[c][0]*x+LOC[c][1]
        if abs(yl)>out: continue
        hatch=abs(yl)<ylen and rlo<row<redge
        if c in hitc:
            if not hatch: o.append((zb,1,row,c))
        else:
            if not hatch: o.append((zb,2,row,c))
            elif abs(yl)<15 and -30<row<512: o.append((zc,3,row,c))
    return o
def cov(i,lay,Rown,Roth):
    z=T[i][:,5]; w=np.array([{0:1.,1:Rown,2:Roth,3:1.}[q[1]] for q in lay]); zs=np.array([q[0] for q in lay]); A_=np.maximum(z[:,None]-zs[None,:],0)
    return (A_*w)@A_.T
