### the final Run943-like generator json: core + broad-1 + broad-2 at their fitted (fit3pop.py) values,
### the digitizer re-tuned to Run943's cluster sizes, no extra smear, and the multiplicity scaled so the
### reconstructed rate lands on Run943's 32.6 base tracks per trigger (HT1250).
### usage: [DKVER=v4] python dkstudy/mc/make_gen_v3.py [NEVENTS] [BKG_PER_PARTICLE_LO,HI]
###   DKVER names the version (gen_MC943<ver>.json, data/e320_dkstudy/MC943<ver>, run = 10 x the version number)
import sys,os,json,copy,numpy as np
VER = os.environ.get("DKVER","v3"); RUN = 10*int(VER.lstrip("v"))
FIT = json.load(open("dkstudy/mc/fit3pop.json"))
g = json.load(open("dkstudy/mc/gen_MC943v2_fit.json"))
Z = np.load("dkstudy/mc/fit3pop.npz")
nev = int(sys.argv[1]) if(len(sys.argv)>1) else 1500
bkg = [float(x) for x in sys.argv[2].split(",")] if(len(sys.argv)>2) else [0.45,1.0]
core = g["populations"][0]; tmpl = copy.deepcopy(g["populations"][1])
def setp(pop,q):
    pop["origin_x_mm"] = [q[0],q[1]]; pop["origin_y_mm"] = [q[2],q[3]]; pop["aim_y_mm"] = [q[4],q[5]]; pop["aim_x_mm"] = [q[6],q[7]]
setp(core,FIT["core"]); core["weight"] = 1-FIT["f"]
b1 = copy.deepcopy(tmpl); b1["name"] = "broad1"; setp(b1,FIT["broad1"]); b1["weight"] = FIT["f"]*FIT["a"]
b2 = copy.deepcopy(tmpl); b2["name"] = "broad2"; setp(b2,FIT["broad2"]); b2["weight"] = FIT["f"]*(1-FIT["a"])
g["populations"] = [core,b1,b2]
### the digitizer that reproduces Run943's cluster sizes (13 um charge cloud, threshold 0.12); P(n>=5) 7.9% vs 8.0%
g["digitization"].update({"sigma_frac_x":round(13/29.24,3),"sigma_frac_y":round(13/26.88,3),"threshold":0.12,"charge_lognorm_width":0.65})
g["default_resolution_um"] = 1.0       ### below the digitizer everywhere -> no extra smear
### multiplicity: the fitting sample gave sum(w)/1500 base tracks per trigger at the fitted mixture; the new
### digitizer keeps 66.7/62.3 more of them through maxcls<=4 (v3 still landed 1.5% low, hence the /1.015)
pred = Z["w"].sum()/1500*(66.7/62.3)/1.015; sc = 32.6/pred
lo,hi = g["ntracks_per_event"]; g["ntracks_per_event"] = [int(round(lo*sc)),int(round(hi*sc))]
g["background"]["clusters_per_particle"] = bkg
g["nevents"] = nev; g["run"] = RUN; g["seed"] = 94300+RUN
g["output"] = f"data/e320_dkstudy/MC943{VER}/runs/tree_RunX.root"
g["_comment"] = "dkstudy final Run943-like MC: core + two broad (beam-induced) sources fitted to Run943 (fit3pop.py), digitizer tuned to Run943 cluster sizes"
json.dump(g,open(f"dkstudy/mc/gen_MC943{VER}.json","w"),indent=2)
print(f"predicted {pred:.1f} base tracks/trig at the old multiplicity -> scale {sc:.3f}: ntracks {g['ntracks_per_event']}, background/particle {bkg}")
print("weights core/broad1/broad2: %.3f %.3f %.3f"%(core["weight"],b1["weight"],b2["weight"]))
