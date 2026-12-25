### Run943-like MC v4: the core as in v3 (parametric, aimed), the broad component as the two tracker-plane
### sources of fit4pop.py: thrown freely from z = -1 mm (just upstream of the window, so its scattering is
### applied) with gaussian x, y and gaussian angles. digitizer as in v3.
### usage: python dkstudy/mc/make_gen_v4.py NEVENTS CORE_WEIGHT NTRK_LO,NTRK_HI BKG_LO,BKG_HI
import sys,json,copy
FIT = json.load(open("dkstudy/mc/fit4pop.json"))
g = json.load(open("dkstudy/mc/gen_MC943v3.json"))
nev,wc = int(sys.argv[1]),float(sys.argv[2])
nt = [int(x) for x in sys.argv[3].split(",")]; bk = [float(x) for x in sys.argv[4].split(",")]
core = g["populations"][0]; core["weight"] = wc
def free(name,q,w):
    p = copy.deepcopy(core); p["name"] = name; p["weight"] = w
    for k in ("aim_plane","aim_from_origin","aim_x_mm","aim_y_mm","aim_model"): p.pop(k,None)
    p["origin_model"] = "gauss"; p["origin_x_mm"] = [q[0],q[1]]; p["origin_y_mm"] = [q[2],q[3]]; p["origin_z_mm"] = [FIT["zs"],FIT["zs"]]
    p["angle_model"] = "gauss"; p["use_xcor"] = False
    p["theta_x_rad"] = [q[4]*1e-3,q[5]*1e-3]; p["theta_y_rad"] = [q[6]*1e-3,q[7]*1e-3]
    return p
g["populations"] = [core,free("broad1",FIT["broad1"],(1-wc)*FIT["a"]),free("broad2",FIT["broad2"],(1-wc)*(1-FIT["a"]))]
g["ntracks_per_event"] = nt; g["background"]["clusters_per_particle"] = bk
g["nevents"] = nev; g["run"] = 40; g["seed"] = 94340
g["output"] = "data/e320_dkstudy/MC943v4/runs/tree_RunX.root"
g["_comment"] = "dkstudy Run943-like MC v4: core (aimed) + two broad sources parametrised at the tracker (fit4pop.py)"
json.dump(g,open("dkstudy/mc/gen_MC943v4.json","w"),indent=2)
print("weights core/broad1/broad2: %.3f %.3f %.3f  ntracks %s  bkg/particle %s"%(wc,(1-wc)*FIT["a"],(1-wc)*(1-FIT["a"]),nt,bk))
