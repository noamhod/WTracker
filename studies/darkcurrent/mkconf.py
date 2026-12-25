### build a side config from the Run940 darkcurrent template, never touching the original.
### usage: python dkstudy/mkconf.py OUT.txt RUN VARIANT [key=value ...]
###   RUN     - the run number; picks the raw tree and its data subfolder
###   VARIANT - the side data folder name under data/e320_dkstudy/
###   key=value overrides any active config key; "HT=N" sets all 16 seed_nbins_* to N
import sys,os,re,shutil
TEMPLATE = "conf/config_beam_data_E320_prototype_tracker_Jun102026_darkcurrent_Run940.txt"
SRC = {940:"data/e320_prototype_beam_Jun102026_darkcurrent"}
for r in (943,945,949,951,954,955,956,958): SRC[r] = "data/e320_prototype_beam_Jun102026_alignment"
out,run,var = sys.argv[1],int(sys.argv[2]),sys.argv[3]
ovr = {}
for a in sys.argv[4:]:
    k,v = a.split("=",1)
    if(k=="HT"):
        for c in ("low","mid","hgh","inf"):
            for p in ("thetax","thetay","rhox","rhoy"): ovr[f"seed_nbins_{p}_{c}"] = v
    else: ovr[k] = v
### the side data folder: a symlink to the raw tree and a copy of the bad-trigger list
### the path MUST contain "e320": config.py detects the setup from the inputfile string
rundir = f"data/e320_dkstudy/{var}/runs"
os.makedirs(f"{rundir}/run_{run:07d}/beam_quality",exist_ok=True)
src = os.path.abspath(f"{SRC[run]}/runs/tree_Run{run}.root")
lnk = f"{rundir}/tree_Run{run}.root"
if(not os.path.islink(lnk)): os.symlink(src,lnk)
bt = f"{SRC[run]}/runs/run_{run:07d}/beam_quality/tree_Run{run}_BadTriggers.pkl"
shutil.copy(bt,f"{rundir}/run_{run:07d}/beam_quality/")
ovr["inputfile"] = lnk
ovr["first2process"] = ovr.get("first2process","0")
ovr["nmax2process"]  = ovr.get("nmax2process","0")
### the BEAMQUALITY flags only steer the bad-trigger finder, which is precomputed and copied above
lines = open(TEMPLATE).read().split("\n")
seen = set(); res = []
for l in lines:
    m = re.match(r"^([A-Za-z_0-9]+)\s*=",l)
    if(m and m.group(1) in ovr):
        k = m.group(1); res.append(f"{k} = {ovr[k]}"); seen.add(k)
    else: res.append(l)
miss = [k for k in ovr if k not in seen]
if(miss): sys.exit(f"ERROR: keys not in the template: {miss}")
open(out,"w").write("\n".join(res))
print(f"wrote {out}  run={run} var={var}  overrides={ {k:v for k,v in ovr.items() if not k.startswith('seed_nbins')} }"
      + (f"  HT={ovr['seed_nbins_thetax_low']}" if 'seed_nbins_thetax_low' in ovr else ""))
