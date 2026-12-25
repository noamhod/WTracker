### cross-stave tracks: width of track-cluster per chip for (a) reco line, (b) plain straight line with the cluster errors, (c) leave-one-out
import sys,os,glob,numpy as np
sys.path.insert(0,os.getcwd()); m=sys.argv[1]
from tracker_lib import config,utils,objects,mle_fit; config.init_config(f"conf/e2e_{m}.txt",False); cfg=config.Config().map
R={}
for f in glob.glob(f"data/eli_re_{m}/runs/run_*/*alltrks.pkl"):
    for e in utils.read_pickle_stream(open(f,"rb")):
        t=e["track"]; s={cfg["det2stvchp"][d][0] for d in t.detectors}
        if len(s)<2 or not t.chi2ndof<3: continue
        H=np.array([[t.trkcls[d].xTnoGmm,t.trkcls[d].yTnoGmm,t.trkcls[d].zTnoGmm] for d in t.detectors]); E=np.array([[utils.clserr_x(t.trkcls[d]),utils.clserr_y(t.trkcls[d])] for d in t.detectors])
        x0,mx,y0,my=t.params[:4]; z=H[:,2]+cfg["zGlobalOffset"]; a=x0+mx*z-cfg["xGlobalOffset"]-H[:,0]
        A=np.vstack([np.ones(len(H)),H[:,2]]).T/E[:,[0]]; ab=np.linalg.lstsq(A,H[:,0]/E[:,0],rcond=None)[0]; b=ab[0]+ab[1]*H[:,2]-H[:,0]
        l=mle_fit.loo_track(t)
        for i,d in enumerate(t.detectors): R.setdefault(d,[]).append((a[i],b[i],l[d][0],H[i,2]))
w=lambda v:1e3*1.4826*np.median(np.abs(v-np.median(v)))
print(m,"layers",cfg["fit_material_layers"],"| chip z[mm] | width um of: reco line, plain line, leave-one-out | median um of the same")
for d in sorted(R,key=lambda k:np.median(np.array(R[k])[:,3])):
    r=np.array(R[d]); print(f"  {d} {np.median(r[:,3]):6.1f} | "+" ".join("%6.1f"%w(r[:,k]) for k in range(3))+" | "+" ".join("%+5.1f"%(1e3*np.median(r[:,k])) for k in range(3)))
