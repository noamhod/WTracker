### trigger-level beam information: every numeric EPICS PV of a run, per trigger, joined to the trigger's
### track counts. the question: does any PV predict the dark-current tracks of a trigger (Run940), so that
### triggers - or a pulse class - can be dropped in the signal runs?
### usage: python dkstudy/epics.py   (caches dkstudy/epics_<run>.npz)
import sys,os,pickle,numpy as np
sys.path.append('dkstudy'); sys.path.append('.')
RAW = {940:"data/e320_prototype_beam_Jun102026_darkcurrent/runs/tree_Run940.root",
       943:"data/e320_prototype_beam_Jun102026_alignment/runs/tree_Run943.root"}

### one pass over the raw tree: trg_n and every PV that parses as a number
def read_pvs(run):
    fn = f"dkstudy/epics_{run}.npz"
    if(os.path.isfile(fn)):
        Z = np.load(fn,allow_pickle=True); return Z["trg"],Z["pv"].item()
    import ROOT
    ROOT.gInterpreter.AddIncludePath("DetectorEvent/20260318/"); ROOT.gSystem.Load('libtrk_event_dict.dylib')
    f = ROOT.TFile.Open(RAW[run]); t = f.Get("MyTree"); n = t.GetEntries()
    trg = np.zeros(n,int); pv = {}
    for i in range(n):
        t.GetEntry(i); trg[i] = t.event.trg_n
        for k in t.event.ev_epics_frame.pv_map:
            try: x = float(str(k.second.value))
            except ValueError: continue
            pv.setdefault(str(k.first),np.full(n,np.nan))[i] = x
    np.savez(fn,trg=trg,pv=np.array(pv,dtype=object)); return trg,pv

### the PVs that actually change from trigger to trigger
def varying(pv,minvals=5):
    return [k for k,v in sorted(pv.items()) if(len(np.unique(v[np.isfinite(v)]))>=minvals)]

if __name__=="__main__":
    for r in (940,943):
        trg,pv = read_pvs(r); print(f"run {r}: {len(trg)} triggers, {len(pv)} numeric PVs, varying: {varying(pv)}")
