import os; LEGACY_ROOT = os.environ["WTRACKER_LEGACY_ROOT"]  # the folder of the old code (legacy_root in local.toml)
### the 3D drawing of the note: the two staves with their carrier boards, true CAD dimensions, positions from the config.
### an orthographic projection with the plates painted from the far one (low z) to the near one (high z), so the
### semi-transparent overlaps are exact and the output is vector. run from the project folder
import sys,os,numpy as np
P=LEGACY_ROOT; sys.path.insert(0,P); os.chdir(P)
OUT=P+"/notes/eli_cosmics_pulls_chi2/fig_detector_3d.pdf"
from tracker_lib import config,utils,evtdisp
config.init_config("conf/config_cosmics_data_ELI-NP_Dec_2025_synced.txt",False); cfg=config.Config().map
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch,Polygon
plt.rcParams.update({"font.size":8,"font.family":"DejaVu Sans"})
CHIP={0:"#257de0",1:"#f47230"}; BOARD={0:"#a9c9ee",1:"#f7c3a2"}; EDGE={0:"#1b5ba6",1:"#b5501c"}; INK="#191919"; GR="#666666"; RED="#c2185b"
H=cfg["fit_board"]["half"]; O=cfg["fit_board"]["hole"]; T=evtdisp.BOARD_THICK; t0,t1,tu=evtdisp.BOARD_TONGUE
### chip frame (long,short): outline with the connector tongue and its notch, the opening, the four screw holes
outl=[(-H[0],-H[1]),(H[0],-H[1]),(H[0],H[1]),(tu,H[1]),(tu,t1),(-12.77,t1),(-12.77,41.2),(-14.27,40.2),(-15.77,41.2),(-15.77,t1),(-tu,t1),(-tu,H[1]),(-H[0],H[1])]
open_=[(O[0],O[2]),(O[1],O[2]),(O[1],O[3]),(O[0],O[3])]
scr=[[(sx*30+1.6*np.cos(a),sy*30+1.6*np.sin(a)) for a in np.linspace(0,2*np.pi,16,endpoint=False)] for sx in (-1,1) for sy in (-1,1)]
ph,el=np.radians(-28),np.radians(24)
R=np.array([-np.sin(ph),np.cos(ph),0.]); U=np.array([-np.sin(el)*np.cos(ph),-np.sin(el)*np.sin(ph),np.cos(el)]); V=np.array([np.cos(el)*np.cos(ph),np.cos(el)*np.sin(ph),np.sin(el)])

class Scene:
    def __init__(s,ax,zs=1.): s.ax,s.zs,s.n=ax,zs,0
    def p(s,r): r=np.atleast_2d(np.asarray(r,float))*[1,1,s.zs]; return np.column_stack([r@R,r@U])
    def z(s): s.n+=1; return s.n
    def lab(s,det,uv,dz): return np.array([np.array(utils.transform_to_real_space([u,v,0.],det))+[0,0,dz] for u,v in uv])
    def face(s,loops,fc,ec,al,lw=.5):
        v,c=[],[]
        for L in loops:
            q=s.p(L); v+=list(q)+[q[0]]; c+=[Path.MOVETO]+[Path.LINETO]*(len(q)-1)+[Path.CLOSEPOLY]
        s.ax.add_patch(PathPatch(Path(v,c),fc=fc,ec="none",alpha=al,lw=0,zorder=s.z()))
        s.ax.add_patch(PathPatch(Path(v,c),fc="none",ec=ec,lw=lw,zorder=s.n,joinstyle="round"))
    def walls(s,lo,hi,fc,ec,al,inner):
        for i in range(len(lo)):
            j=(i+1)%len(lo); e=lo[j]-lo[i]; n=np.array([e[1],-e[0]])
            c=(lo[:,:2].mean(0)); out=n if(n@((lo[i]+lo[j])[:2]/2-c)>0) else -n
            if((out@V[:2]>0)!=inner): s.ax.add_patch(Polygon(s.p([lo[i],lo[j],hi[j],hi[i]]),fc=fc,ec=ec,lw=.35,alpha=al,zorder=s.z()))
    def board(s,det,al=.45):
        st=cfg["det2stvchp"][det][0]; z0=cfg["fit_board"]["dz"][st]; a,b=z0-T/2,z0+T/2
        ccw=lambda L: L
        lo=[s.lab(det,L,a) for L in [outl,open_]+scr]; hi=[s.lab(det,L,b) for L in [outl,open_]+scr]
        s.face(lo,BOARD[st],EDGE[st],al*.6,.3)
        s.walls(lo[1],hi[1],BOARD[st],EDGE[st],.8,True); s.walls(lo[0],hi[0],BOARD[st],EDGE[st],.8,False)
        s.face(hi,BOARD[st],EDGE[st],al)
    def chip(s,det,al=.85):
        st=cfg["det2stvchp"][det][0]; a,b=cfg["chipX"]/2,cfg["chipY"]/2
        s.face([s.lab(det,[(-a,-b),(a,-b),(a,b),(-a,b)],0.)],CHIP[st],EDGE[st],al,.6)
    def seg(s,f,za,zb,col,lw=1.3,ls="-"):
        q=s.p([f(za),f(zb)]); s.ax.plot(q[:,0],q[:,1],color=col,lw=lw,ls=ls,zorder=s.z(),solid_capstyle="butt")
    def dot(s,r,m,col,ms,**k): q=s.p(r)[0]; s.ax.plot(*q,m,color=col,ms=ms,zorder=s.z(),mec="white",mew=.6,**k)

def scene(ax,dets,tracks,zs,z0,z1,zlast):
    S=Scene(ax,zs)
    ev=[]
    for d in dets:
        st=cfg["det2stvchp"][d][0]; zc=utils.transform_to_real_space([0,0,0.],d)[2]; zb=zc+cfg["fit_board"]["dz"][st]
        ev+=[(zc,"chip",d),(zb,"board",d)]
    ev.sort(); cur={i:z0 for i in range(len(tracks))}
    def upto(z):
        for i,(f,st,col) in enumerate(tracks): S.seg(f,cur[i],z,col); cur[i]=z
    def inside(f,d,z,what):
        r=f(z); o=np.array(utils.transform_to_real_space([0,0,0.],d)); J=np.array([np.array(utils.transform_to_real_space(u,d))-o for u in ([1.,0,0],[0,1.,0])])[:,:2]
        u,v=np.linalg.solve(J.T,(r-o)[:2])
        if(what=="chip"): return abs(u)<cfg["chipX"]/2 and abs(v)<cfg["chipY"]/2
        return abs(u)<H[0] and abs(v)<H[1] and not (O[0]<u<O[1] and O[2]<v<O[3])
    n=[[0,0] for _ in tracks]
    for z,w,d in ev:
        upto(z)
        S.chip(d) if(w=="chip") else S.board(d)
        for i,(f,st,col) in enumerate(tracks):
            if(not z0<z<zlast or not inside(f,d,z,w)): continue
            if(w=="chip"): S.dot(f(z),"o",col,4.6); n[i][0]+=1
            else: S.dot(f(z),"X",RED,6.6); n[i][1]+=1
    upto(z1); print("chips,boards crossed per track",n)
    return S

fig=plt.figure(figsize=(7.1,4.1)); a1=fig.add_axes([0.0,0.0,.40,1.]); a2=fig.add_axes([.40,0.0,.60,1.])
def finish(ax,xl,yl,w,h):
    ### equal scales, the content centred in the panel of w x h inches
    sc=max((xl[1]-xl[0])/w,(yl[1]-yl[0])/h); cx,cy=sum(xl)/2,sum(yl)/2
    ax.set_xlim(cx-sc*w/2,cx+sc*w/2); ax.set_ylim(cy-sc*h/2,cy+sc*h/2); ax.axis("off")
### panel a: everything, true proportions. track A inside the other stave's boards, track B beyond their edge at y=35
fA=lambda z: np.array([1.2+.010*z,21.5+.085*z,z]); fB=lambda z: np.array([-3.+.015*z,37.2+.035*z,z])
S=scene(a1,cfg["detectors"],[(fA,0,INK),(fB,0,"#777777")],1.,-11,97,81)
for f,t in ((fA,"A"),(fB,"B")): q=S.p(f(97))[0]; a1.text(q[0],q[1]+1.5,t,fontsize=10,weight="bold",ha="center",color=INK,zorder=1000)
### a small triad
o=np.array([52,-36,-24.]); L=15
for v,n in ((np.array([1,0,0]),"x"),(np.array([0,1,0]),"y"),(np.array([0,0,1]),"z")):
    a,b,c=S.p([o,o+L*v,o+(L+5)*v]); a1.annotate("",b,a,arrowprops=dict(arrowstyle="-|>",lw=.9,color=GR,mutation_scale=7,shrinkA=0,shrinkB=0),zorder=1000); a1.text(*c,n,ha="center",va="center",color=GR,fontsize=8,zorder=1000)
fig.text(0.005,.985,"(a) The whole detector, true proportions",fontsize=8.5,weight="bold",va="top")
fig.text(0.005,.948,"blue: stave 0, orange: stave 1",fontsize=7.4,va="top",color=GR)
finish(a1,(-53,68),(-64,122),7.1*.40,4.1)
### panel b: from the first chip to the next one of the same stave, z stretched
zs=3.6; gA=lambda z: np.array([1.0+.01*z,24.+.10*z,z]); gB=lambda z: np.array([1.0+.01*z,38.5+.02*z,z])
S=scene(a2,["ALPIDE_0","ALPIDE_9","ALPIDE_1"],[(gA,0,INK),(gB,0,"#777777")],zs,-3,26,21)
for f,t in ((gA,"A"),(gB,"B")): q=S.p(f(26))[0]; a2.text(q[0],q[1]+1.5,t,fontsize=10,weight="bold",ha="center",color=INK,zorder=1000)
fig.text(.43,.985,"(b) One gap of stave 0, z stretched by a factor %.1f"%zs,fontsize=8.5,weight="bold",va="top")
lab=lambda d,u,v,dz: utils.transform_to_real_space([u,v,0.],d)+np.array([0,0,dz])
X=73.5
def call(r,y,txt,col=INK):
    q=S.p(r)[0]; a2.annotate(txt,q,(X,y),fontsize=7.2,va="center",ha="left",color=col,arrowprops=dict(arrowstyle="-",lw=.6,color=GR,shrinkB=0,shrinkA=1,relpos=(0,.5)),zorder=1000)
call(lab("ALPIDE_1",30,-12,1.6),92,"board of chip 1",EDGE[0])
call(lab("ALPIDE_1",13.5,-5.5,0),77,"chip 1, stave 0\nz = 20.0 mm",EDGE[0])
call(S.zs*0+np.array([-22.,31.,7.2]),38,"board of chip 9, stave 1\nz = 5.6 to 7.2 mm\n1.6 mm FR-4 = 0.90% X$_0$",EDGE[1])
call(lab("ALPIDE_0",33.5,-24,1.6),8,"board of chip 0, stave 0\nz = 0 to 1.6 mm, with an\nopening behind the chip",EDGE[0])
call(lab("ALPIDE_0",14.0,-6.2,0),-19,"chip 0, stave 0, z = 0\n50 µm Si + 50 µm Kapton\n= 0.07% X$_0$",EDGE[0])
q=S.p(gA(6.4))[0]; a2.annotate("track A crosses\nthe other stave's board",q,(q[0]-50,q[1]+29),fontsize=7.4,color=RED,ha="center",va="center",arrowprops=dict(arrowstyle="-|>",lw=.9,color=RED,shrinkB=4,mutation_scale=8),zorder=1000)
q=S.p(lab("ALPIDE_9",-9,0,0))[0]; a2.annotate("chip 9, stave 1\nz = 7.2 mm",q,(q[0]-24,q[1]-39),fontsize=7.2,color=EDGE[1],ha="center",va="center",arrowprops=dict(arrowstyle="-",lw=.6,color=GR,shrinkB=0),zorder=1000)
finish(a2,(-52,132),(-40,112),7.1*.60,4.1)
fig.savefig(OUT); fig.savefig(OUT.replace(".pdf",".png"),dpi=220); print(OUT)
