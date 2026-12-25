### SIGNAL MC v5: core as in v4 (parametric, aimed) + the foil-induced broad component refitted with the measured
### background held fixed (fit5pop.py). no background particles: the background has its own MC (make_gen_bkg.py).
### usage: python dkstudy/mc/make_gen_v5.py NEVENTS CORE_WEIGHT NTRK_LO,NTRK_HI [RUN] [TAG] [CPP_LO,CPP_HI]
### CPP = background clusters per particle on a plane (a fixed value keeps the planes coherent, as in the data)
import sys,json,copy
FIT = json.load(open("dkstudy/mc/fit5pop.json"))
g = json.load(open("dkstudy/mc/gen_MC943v4.json"))
nev,wc = int(sys.argv[1]),float(sys.argv[2]); nt = [int(x) for x in sys.argv[3].split(",")]
run = int(sys.argv[4]) if(len(sys.argv)>4) else 60; tag = sys.argv[5] if(len(sys.argv)>5) else "MC943v5"
core,b1,b2 = g["populations"]; core["weight"] = wc
for p,q,w in ((b1,FIT["broad1"],(1-wc)*FIT["a"]),(b2,FIT["broad2"],(1-wc)*(1-FIT["a"]))):
    p["weight"] = w; p["origin_x_mm"] = [q[0],q[1]]; p["origin_y_mm"] = [q[2],q[3]]; p["origin_z_mm"] = [FIT["zs"],FIT["zs"]]
    p["theta_x_rad"] = [q[4]*1e-3,q[5]*1e-3]; p["theta_y_rad"] = [q[6]*1e-3,q[7]*1e-3]
g["ntracks_per_event"] = nt
if(len(sys.argv)>6): g["background"]["clusters_per_particle"] = [float(x) for x in sys.argv[6].split(",")]
g["nevents"] = nev; g["run"] = run; g["seed"] = 94300+run
g["output"] = f"data/e320_dkstudy/{tag}/runs/tree_RunX.root"
g["_comment"] = "dkstudy SIGNAL MC v5: core (aimed, as v4) + foil-induced broad refitted with the measured background fixed (fit5pop.py)"
json.dump(g,open(f"dkstudy/mc/gen_{tag}.json","w"),indent=2)
print("wrote dkstudy/mc/gen_%s.json: weights core/broad1/broad2 %.3f %.3f %.3f  ntracks %s"%(tag,wc,(1-wc)*FIT["a"],(1-wc)*(1-FIT["a"]),nt))
