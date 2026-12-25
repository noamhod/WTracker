#!/usr/bin/python
### how much does the Hough seeding bias the measured cluster resolution, and how many
### true tracks does it keep?
###
### the seeder accepts a cell when at least N of the 10 layer-pairs land in the SAME 4D
### cell. for a real track the 10 pair-intersections scatter around the truth by an amount
### set by the cluster resolution and the lever arm, so demanding many of them in one cell
### is a collinearity cut: it keeps the tracks whose hits happened to line up well, and the
### residuals of the survivors are then smaller than the true resolution.
###
### this generates straight tracks with a KNOWN resolution, pushes them through exactly the
### same binning and pair counting, and reports the acceptance and the recovered resolution.
### use it to pick a working point before deriving the table with cluster_resolution.py.
import os,sys,math,itertools,collections,argparse
import numpy as np
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from tracker_lib import config

parser = argparse.ArgumentParser(description='seeding_bias_toy.py...')
parser.add_argument('-conf',  metavar='config file', required=True, help='full path to config file')
parser.add_argument('-sigma', metavar='true resolution [um]', required=False, default="5.0", help='true cluster resolution in um')
parser.add_argument('-ntrk',  metavar='n tracks', required=False, default="30000", help='how many toy tracks')
parser.add_argument('-mult',  metavar='multiplicity bucket', required=False, default="mid", help='low/mid/hgh/inf, which binning to use')
parser.add_argument('-scan',  metavar='scan sigma too', required=False, default="0", help='also scan the true sigma [0/1]')
argus = parser.parse_args()
cfg = config.Config(argus.conf).map
SIG  = float(argus.sigma)*1e-3
N    = int(argus.ntrk)
mult = argus.mult

z  = np.array([cfg["rdetectors"][det][2] for det in cfg["detectors"]],dtype=float)
AX = [(cfg[f"seed_thetax_range_{mult}"],cfg[f"seed_nbins_thetax_{mult}"]),
      (cfg[f"seed_rhox_range_{mult}"],  cfg[f"seed_nbins_rhox_{mult}"]),
      (cfg[f"seed_thetay_range_{mult}"],cfg[f"seed_nbins_thetay_{mult}"]),
      (cfg[f"seed_rhoy_range_{mult}"],  cfg[f"seed_nbins_rhoy_{mult}"])]

def binof(v,lohi,n):
    lo,hi = lohi
    return int(np.floor((v-lo)/(hi-lo)*n))+1

### the residual is measured against a fit through the same point, so undo the leverage
zc  = z-z.mean()
LEV = [math.sqrt(max(1.0-(1.0/len(z)+zc[i]**2/(zc**2).sum()),1e-9)) for i in range(len(z))]
A   = np.vstack([np.ones(len(z)),z]).T
IREF = len(z)//2   ### look at the middle layer

def run(sig,seed=0):
    rng = np.random.default_rng(1234+seed)
    acc = collections.Counter()
    res = collections.defaultdict(list)
    for _ in range(N):
        ### a straight track with a plausible inclination, then smear the hits
        mx = rng.uniform(-0.02,0.02); cx = rng.uniform(-5,5)
        my = rng.uniform( 0.00,0.04); cy = rng.uniform(-5,5)
        x = cx+mx*z+rng.normal(0,sig,len(z))
        y = cy+my*z+rng.normal(0,sig,len(z))
        cnt = collections.Counter()
        for i,j in itertools.combinations(range(len(z)),2):
            thx = math.atan2(z[j]-z[i], x[i]-x[j]); rhx = x[i]*math.sin(thx)+z[i]*math.cos(thx)
            thy = math.atan2(z[j]-z[i], y[i]-y[j]); rhy = y[i]*math.sin(thy)+z[i]*math.cos(thy)
            cnt[(binof(thx,*AX[0]),binof(rhx,*AX[1]),binof(thy,*AX[2]),binof(rhy,*AX[3]))] += 1
        best = max(cnt.values())
        cf,_,_,_ = np.linalg.lstsq(A,x,rcond=None)
        r = x[IREF]-(cf[0]+cf[1]*z[IREF])
        for req in range(1,11):
            if(best>=req):
                acc[req] += 1
                res[req].append(r)
    return acc,res

npairs = math.comb(len(cfg["detectors"]),2)
print(f"\n  binning '{mult}': theta {AX[0][1]} bins over {AX[0][0]}, rho {AX[1][1]} bins over {AX[1][0]}")
print(f"  {len(z)} layers at z={list(z)} mm  ->  {npairs} layer-pairs")
print(f"  toy tracks: {N}, true resolution {SIG*1e3:.2f} um\n")
acc,res = run(SIG)
print(f"  {'required pairs':>15}{'true-track acceptance':>24}{'recovered sigma [um]':>23}{'bias':>8}")
for req in range(4,npairs+1):
    r = np.array(res[req])
    rec = r.std()/LEV[IREF]*1e3 if(len(r)>100) else float('nan')
    print(f"  {req:>15}{100*acc[req]/N:>23.2f}%{rec:>23.2f}{rec/(SIG*1e3):>8.3f}")
print(f"\n  a bias well below 1 means the measured residual is the cell size, not the sensor.")
print(f"  pick the loosest requirement whose fake rate you can still live with.")

if(argus.scan=="1"):
    print(f"\n  scanning the true resolution at the full {npairs}-pair requirement:")
    print(f"  {'true sigma [um]':>16}{'acceptance':>13}{'recovered [um]':>17}")
    for s in (3e-3,4e-3,5e-3,6e-3,7e-3):
        a2,r2 = run(s,seed=7)
        rr = np.array(r2[npairs])
        rec = rr.std()/LEV[IREF]*1e3 if(len(rr)>100) else float('nan')
        print(f"  {s*1e3:>16.1f}{100*a2[npairs]/N:>12.2f}%{rec:>17.2f}")
    print(f"  if the recovered value barely moves, the measurement is insensitive to the truth.")
