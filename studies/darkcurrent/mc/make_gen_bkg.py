### generator jsons for the BACKGROUND MC (dark current; beam-on adds plane-independent hits), from gen_MC943v4.json
### (same digitizer, material, misalignment, energy model). one free population "dark" at z = -1 mm.
###   fit : generous independent gaussians (for the truth-reweighting fit to Run940, fitdark.py)
###   off : the fitted source (fitdark.json), Run940 noise  (beam off)
###   on  : the fitted source, Run940 noise + the beam-induced plane-independent hits (Runs 936-939)
### usage: python dkstudy/mc/make_gen_bkg.py fit|off|on NEVENTS MEAN_PARTICLES NOISE_LO,NOISE_HI RUN
import sys,json,copy
kind,nev,lam = sys.argv[1],int(sys.argv[2]),float(sys.argv[3])
nz = [int(x) for x in sys.argv[4].split(",")]; run = int(sys.argv[5])
g = json.load(open("dkstudy/mc/gen_MC943v4.json"))
p = copy.deepcopy(g["populations"][1]); p["name"] = "dark"; p["weight"] = 1.0; p["use_xcor"] = False
p["origin_z_mm"] = [-1.0,-1.0]; p["origin_model"] = "gauss"; p["angle_model"] = "gauss"
if(kind=="fit"):
    p["origin_x_mm"],p["origin_y_mm"],p["theta_x_rad"],p["theta_y_rad"] = [2.0,6.0],[82.0,14.0],[-3.7e-3,4.0e-3],[33.6e-3,7.0e-3]
    g["populations"] = [p]
else:
    ### one population per fitted component (fitdark.json), weight = its generated share
    g["populations"] = []
    for j,q in enumerate(json.load(open("dkstudy/mc/fitdark.json"))["comps"]):
        c = copy.deepcopy(p); c["name"] = f"dark{j+1}"; c["weight"] = q["w"]
        c["origin_x_mm"],c["origin_y_mm"] = [q["mx"],q["sx"]],[q["my"],q["sy"]]
        c["theta_x_rad"],c["theta_y_rad"] = [q["mtx"]*1e-3,q["stx"]*1e-3],[q["mty"]*1e-3,q["sty"]*1e-3]
        c["origin_slope_mm_per_mrad"] = {"x":q["kx"],"y":q["ky"]}
        g["populations"].append(c)
g["ntracks_per_event"] = {"poisson":lam}
g["background"] = {"enable":True,"model":"uniform","clusters_per_plane":nz}
g["nevents"],g["run"],g["seed"] = nev,run,94000+run
g["output"] = f"data/e320_dkstudy/MCB{kind}/runs/tree_RunX.root"
g["_comment"] = f"dkstudy background MC ({kind}): dark-current source at z=-1 mm, Poisson({lam}) particles, noise {nz} clusters/plane"
json.dump(g,open(f"dkstudy/mc/gen_MCB{kind}.json","w"),indent=2)
print(f"wrote dkstudy/mc/gen_MCB{kind}.json")
