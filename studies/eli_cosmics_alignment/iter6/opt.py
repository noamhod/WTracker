### the user's numbers (chi2/dof<3, leave-one-out, gaussian fits with the script's histograms) for each possible fix, on the same tracks
from com import *
import ROOT,glob; ROOT.gROOT.SetBatch(1); ROOT.gErrorIgnoreLevel=5000
from scipy.stats import gaussian_kde
f=ROOT.TFile(glob.glob("alignment/eli_cosmics_Dec2025_synced/HT100*iter6/*chisq3_alltrks.root")[0])
B={k:(lambda a:(a.GetNbins(),a.GetXmin(),a.GetXmax()))(f.Get(f"h_{k}_x_ful_ALPIDE_0").GetXaxis()) for k in ("residual","response")}
Q=np.load(H+"/corr.npz")["quad"]; rawXY=np.concatenate([k[:,[hc["x"],hc["y"]]] for k in T])
def gfit(v,k):
    h_=ROOT.TH1D("h","",*B[k]); [h_.Fill(float(a)) for a in v]; g=ROOT.TF1("g","gaus",B[k][1],B[k][2]); h_.Fit(g,"QNRS"); r=abs(g.GetParameter(2)); h_.Delete(); return r
def run(XY,err,th):
    c=np.zeros(NT); R=np.zeros((off[-1],4)); 
    for i,k in enumerate(T):
        s_=slice(off[i],off[i+1]); z=k[:,hc["z"]]; X=np.c_[np.ones(len(z)),z-z[0]]
        for a in (0,1):
            e=err(k,a); Vi=np.linalg.inv(np.diag(e**2)+th*C[i]); M=Vi-Vi@X@np.linalg.solve(X.T@Vi@X,X.T@Vi); v=XY[s_][:,a]; Mv=M@v
            c[i]+=v@Mv; D=np.diag(M); R[s_,a]=Mv/D; R[s_,2+a]=Mv/np.sqrt(D)
    return c/(2*n-4),R
hit=np.repeat(np.arange(NT),n); CH=np.concatenate([k[:,1] for k in T]).astype(int)
def mode(c): 
    x=np.linspace(0.02,2.5,400); s=c[c<6]; s=np.r_[s,-s]; return x[gaussian_kde(s,bw_method=0.10/s.std())(x).argmax()]
def rep(nm,XY,err,th,show=False):
    c,R=run(XY,err,th); m=c[hit]<3; pl=np.array([[gfit(R[m&(CH==q),2+a],"response") for a in (0,1)] for q in range(10)]); re=np.array([[1e3*gfit(R[m&(CH==q),a],"residual") for a in (0,1)] for q in range(10)])
    rng_=np.random.default_rng(1); md=[mode(c[rng_.integers(0,NT,NT)]) for _ in range(12)]
    inn=[1,2,3,6,7,8]; ou=[0,4,5,9]
    print(f"{nm:34s} MPV {mode(c):.2f}+-{np.std(md):.2f} [single {mode(c[TY<2]):.2f} cross {mode(c[TY==2]):.2f}] med {np.median(c):.2f} <3 {100*np.mean(c<3):.1f}% >10 {100*np.mean(c>10):.1f}% | pulls {pl.min():.2f}-{pl.max():.2f} (middle {pl[inn].mean():.2f} outer {pl[ou].mean():.2f}) | res middle {re[inn].min():.1f}-{re[inn].max():.1f} outer {re[ou].min():.1f}-{re[ou].max():.1f}",flush=True)
    if show: print("   pulls x",np.round(pl[:,0],2),"y",np.round(pl[:,1],2)); print("   res x",np.round(re[:,0],1),"y",np.round(re[:,1],1))
    return c,R
cur=lambda k,a: k[:,hc["ex" if a==0 else "ey"]]
def const(sx,sy): return lambda k,a: np.full(len(k),(sx,sy)[a])
if __name__=="__main__":
    rep("now",rawXY,cur,th2,True)
    rep("5 um only (no bend)",rawXY,const(.005,.005),th2)
    c,_=rep("bend, current errors",Q,cur,th2,True)
    rep("bend + 5 um",Q,const(.005,.005),th2,True)
    rep("bend + 4.5/5.0 um",Q,const(.0045,.005),th2)
    rep("bend + 4.2/4.8 um",Q,const(.0042,.0048),th2,True)
    ch=np.load(H+"/mix_quad_chip.npz")["par"] if os.path.exists(H+"/mix_quad_chip.npz") else None
    if ch is not None: rep("bend + per chip",Q,lambda k,a: ch[10*a+k[:,1].astype(int)],th2,True)
    for p in (800,600): rep(f"bend + 4.2/4.8 um, p={p}",Q,const(.0042,.0048),th2*(1100/p)**2)
