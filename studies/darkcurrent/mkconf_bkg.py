### side configs for the beam-background runs (beam, no foil) from the user's bkg config, never touching it:
### the run's commented block is switched on, the raw tree is symlinked and the bad-trigger list copied into
### data/e320_dkstudy/<VARIANT>/runs/, and every seed_nbins_* is set to HT (all 16, as in the HT side configs
### the dark-kill BDT was trained on).
### usage: python dkstudy/mkconf_bkg.py VARIANT HT RUN [RUN ...]
import sys,os,re,shutil
TEMPLATE = "conf/config_beam_data_E320_prototype_tracker_Jun102026_bkg.txt"
SRC = "data/e320_prototype_beam_Jun102026_bkg/runs"
var,ht,runs = sys.argv[1],sys.argv[2],[int(r) for r in sys.argv[3:]]
lines = open(TEMPLATE).read().split("\n")
for run in runs:
    rundir = f"data/e320_dkstudy/{var}/runs"
    os.makedirs(f"{rundir}/run_{run:07d}/beam_quality",exist_ok=True)
    lnk = f"{rundir}/tree_Run{run}.root"
    if(not os.path.islink(lnk)): os.symlink(os.path.abspath(f"{SRC}/tree_Run{run}.root"),lnk)
    shutil.copy(f"{SRC}/run_{run:07d}/beam_quality/tree_Run{run}_BadTriggers.pkl",f"{rundir}/run_{run:07d}/beam_quality/")
    res = []; inblk = False; found = False
    for l in lines:
        if(l.strip()==f"# ### begin {run}"): inblk = True; found = True; res.append(l); continue
        if(l.strip()==f"# ### end {run}"):   inblk = False; res.append(l); continue
        ### switch the block's settings on: "# key = value" and "# [SECTION]", not the "# ###" comments
        if(inblk and l.startswith("# ") and not l.startswith("# #")): l = l[2:]
        m = re.match(r"^([A-Za-z_0-9]+)\s*=",l)
        if(m and m.group(1)=="inputfile"): l = f"inputfile     = {lnk}"
        if(m and m.group(1).startswith("seed_nbins_")): l = f"{m.group(1)} = {ht}"
        res.append(l)
    if(not found): sys.exit(f"ERROR: no '# ### begin {run}' block in {TEMPLATE}")
    out = f"dkstudy/conf/{var}_{run}.txt"
    open(out,"w").write("\n".join(res))
    print(f"wrote {out}  inputfile={lnk}  HT={ht}")
