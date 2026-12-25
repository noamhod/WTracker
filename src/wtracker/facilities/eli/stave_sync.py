# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""ELI-NP stave trigger sync: `wtracker eli sync` (was scripts/stave_trigger_sync.py; the algorithm is unchanged).

Re-pair the stave frames of a raw run file after fixing the per-stave trigger counter slips.
each stave (MOSAIC) counts the periodic trigger itself, and the event builder puts frames with EQUAL trg_n in one event.
when a board misses a count, its trg_n is off by one from then on, and the two halves of a track crossing both staves
end up in different events. here, for every frame of a non-reference stave, the offset to the reference stave is
measured from the nearest reference frame in time: offset = trg - trg_ref - (ts - ts_ref)/P (P = trigger period).
the offsets are turned into a step function (the slip list), subtracted from that stave's trg_n, and all frames are
regrouped by the corrected trg_n. timestamps are only used to find the slips; the pairing itself is by trigger number.
output: same file layout (MyTree with branch "event", MyTreeMeta copied as is), events sorted by trigger number,
and a <name>_sync.txt summary with the slip list and checks. the input file is never modified.
event-level fields of the output: trg_n = corrected trigger number, ts_begin/ts_end = those of the reference-stave frame
if present, else of the first frame (in the input they are stale for events without the reference stave).
the trg_n of each stave frame is set to the corrected value (the applied offsets are listed in the summary).
DAQ restarts inside one run (e.g. Run55/58/59 after days-long stops) reset the counters to ~0, so trigger numbers repeat.
the file is split where the reference counter goes back; offsets are measured and frames grouped per DAQ start only.
to keep trg_n unique, each later DAQ start is shifted to continue the numbering as if the counter had run through the stop
(at least last number + 1). the shifts are in the summary: raw trg_n of the reference stave = synced trg_n - shift.
a run that is already in sync is not touched: same events, same order, same frames. if its event-level fields are right too
(or it has one stave only) the output is a byte-for-byte copy, otherwise only those fields are corrected.
where the offset cannot be measured the pairing of the input is kept, with a WARNING in the summary.
"""
from __future__ import annotations

import collections
import os
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ...errors import WTrackerError
from ...io.rootenv import load_detector_event


@dataclass
class SyncResult:
    path: Path          # the synced file
    summary: Path       # <name>_sync.txt
    lines: list         # the summary lines
    copied: bool        # nothing to correct: the output is a byte-for-byte copy of the input


FRAC_MAX  = 0.3   ### a measured offset is used only if it is this close to an integer
PHASE_WIN = 30e9  ### window [ns] before/after a slip to tell which stave lost the count


def read_frames(tin,log=print):
    ### one row per stave frame: entry, index in the event, stave id, trg_n, ts_begin, ts_end, chips with hits
    ### and the event-level (trg_n, ts_begin, ts_end) of every entry
    rows = []
    head = []
    runs = collections.Counter()
    nent = tin.GetEntries()
    for i in range(nent):
        tin.GetEntry(i)
        ev = tin.event
        runs[int(ev.run_number)] += 1
        head.append((int(ev.trg_n),int(ev.ts_begin),int(ev.ts_end)))
        for k,s in enumerate(ev.st_ev_buffer):
            nch = sum(1 for c in s.ch_ev_buffer if c.hits.size()>0)
            rows.append((i,k,int(s.stave_id),int(s.trg_n),int(s.ts_begin),int(s.ts_end),nch))
        if(i>0 and i%500000==0): log(f"   read {i}/{nent} entries")
    return np.array(rows,dtype=np.int64), np.array(head,dtype=np.int64), runs.most_common(1)[0][0]


def trigger_period(F):
    ### median ns per trigger between consecutive frames of one stave (closer than 10 s, if there are enough such)
    F = F[np.argsort(F[:,4])]
    d = np.diff(F[:,3:5],axis=0)
    ok = (d[:,0]>0) & (d[:,1]>0)
    if(np.sum(ok & (d[:,1]<10e9))>=10): ok = ok & (d[:,1]<10e9)
    if(not np.any(ok)): return np.nan,False,np.nan
    P = np.median(d[ok,1]/d[ok,0])
    ### periodic: the clock and the counter agree between neighbouring frames. if not (e.g. beam triggers), only frames much
    ### closer in time than any two triggers are surely from the same trigger: the last value returned is that spacing
    periodic = np.mean(np.abs(d[ok,1]/P-d[ok,0])<FRAC_MAX)>0.9
    return P,periodic,d[ok,1].min()


def copy_as_is(fin_name,outname,lines,why,outdir,log=print):
    ### nothing to correct: the output is the input file, byte for byte
    os.makedirs(outdir,exist_ok=True)
    shutil.copyfile(fin_name,outname)
    return finish(outname,lines+[f"{why}: the output is a byte-for-byte copy of the input"],log,copied=True)


def finish(outname,lines,log=print,copied=False):
    txt = str(Path(outname).with_name(Path(outname).stem+"_sync.txt"))
    with open(txt,"w") as fo: fo.write("\n".join(lines)+"\n")
    log("\n".join("   "+l for l in lines))
    log(f"   summary written to {txt}")
    return SyncResult(Path(outname),Path(txt),lines,copied)


def measure_offsets(R,S,P,window_ns):
    ### for each frame of stave S (sorted by time): offset to the nearest reference frame, or nan if none within the window
    j = np.clip(np.searchsorted(R[:,4],S[:,4]),1,len(R)-1)
    j = np.where(np.abs(R[j-1,4]-S[:,4])<np.abs(R[j,4]-S[:,4]),j-1,j)
    dt = S[:,4]-R[j,4]
    x = (S[:,3]-R[j,3]) - dt/P
    m = np.round(x)
    good = (np.abs(dt)<window_ns) & (np.abs(x-m)<FRAC_MAX)
    return np.where(good,m,np.nan)


def step_function(t,m,minrun):
    ### piecewise-constant offset from the measured offsets m at times t (sorted). a value change counts only if it is
    ### seen on minrun consecutive measurements (isolated values are outliers). the step sits midway between the last
    ### measurement of the old value and the first of the new one. returns [(t_from, offset, t_last_old, t_first_new)]
    n = len(m)
    i0 = None
    for i in range(n):
        if(np.all(m[i:i+minrun]==m[i]) and n-i>=minrun):
            i0 = i
            break
    if(i0 is None): return []
    cur = m[i0]
    steps = [(-np.inf,cur,np.nan,np.nan)]
    last = i0
    for i in range(i0+1,n):
        if(m[i]==cur):
            last = i
            continue
        if(n-i>=minrun and np.all(m[i:i+minrun]==m[i])):
            steps.append(((t[last]+t[i])/2.,m[i],t[last],t[i]))
            cur = m[i]
            last = i
    return steps


def apply_steps(ts,steps):
    tch = np.array([s[0] for s in steps])
    val = np.array([s[1] for s in steps])
    return val[np.searchsorted(tch,ts,side="right")-1].astype(np.int64)


def daq_restarts(R):
    ### R sorted by time. a restart = the counter goes back. returns the boundary times (mid-gap) and (row before, row after)
    i = np.where(np.diff(R[:,3])<0)[0]
    return (R[i,4]+R[i+1,4])/2., list(zip(i,i+1))


def phase_jump(F,tc,P,t0):
    ### how much a stave's counter moved relative to the clock across time tc (median over PHASE_WIN on each side)
    ph = F[:,3]-(F[:,4]-t0)/P
    pre  = ph[(F[:,4]<tc) & (F[:,4]>tc-PHASE_WIN)]
    post = ph[(F[:,4]>tc) & (F[:,4]<tc+PHASE_WIN)]
    if(len(pre)<5 or len(post)<5): return np.nan
    return np.median(post)-np.median(pre)


def sync_file(fin_name,outdir,detevtlib="20251209",refstave=0,window_ms=20.,minrun=5,force=False,log=print):
    outname = os.path.join(outdir,os.path.basename(fin_name))
    if(os.path.realpath(os.path.dirname(fin_name))==os.path.realpath(outdir)):
        raise WTrackerError(f"output folder is the input folder ({outdir}): would overwrite {fin_name}")
    if(os.path.exists(outname) and not force):
        log(f"{outname} exists (use --force to overwrite). skipping.")
        return None
    log(f"---- {fin_name}")
    ROOT = load_detector_event(detevtlib)
    fin = ROOT.TFile.Open(fin_name)
    tin = fin.Get("MyTree")
    tmeta = fin.Get("MyTreeMeta")
    extra = [k.GetName() for k in fin.GetListOfKeys() if k.GetName() not in ("MyTree","MyTreeMeta")]
    if(len(extra)>0): log(f"   note: these keys are NOT copied: {extra}")
    tin.GetEntry(0)
    _ = tin.event ### bind the input buffer before cloning, so the clone keeps its own address below

    ### pass 1: all frames, offsets, slips
    F,H,runnum = read_frames(tin,log)
    staves = sorted(set(F[:,2].tolist()))
    ref = refstave
    lines = [f"input  {fin_name}", f"output {outname}", f"run {runnum}; staves {staves}; reference stave {ref}",
             "frames per stave: "+", ".join(f"{s}:{np.sum(F[:,2]==s)}" for s in staves)]
    if(len(staves)<2 or ref not in staves):
        fin.Close()
        return copy_as_is(fin_name,outname,lines,"only one stave, nothing to sync" if(len(staves)<2) else f"WARNING reference stave {ref} is not in the file",outdir,log)
    refrows = np.where(F[:,2]==ref)[0]
    refrows = refrows[np.argsort(F[refrows,4],kind="stable")]
    R = F[refrows]
    P,periodic,dtmin = trigger_period(R)
    if(not np.isfinite(P)):
        fin.Close()
        return copy_as_is(fin_name,outname,lines,"WARNING too few frames to measure the trigger period, not synced",outdir,log)
    window = window_ms*1e6 if(periodic) else min(window_ms*1e6,FRAC_MAX*dtmin)
    t0 = F[:,4].min()
    trgcorr = F[:,3].copy()
    lines.append(f"trigger period {P/1e3:.4f} us" if(periodic) else f"the trigger is not periodic (median {P/1e6:.3f} ms per trigger): offsets measured only from frames within {window/1e6:.3f} ms")

    ### DAQ restarts: the counters start again from ~0, so the file is handled as separate DAQ starts
    tbound,rpairs = daq_restarts(R)
    epoch = np.searchsorted(tbound,F[:,4],side="right")
    nep = len(tbound)+1
    lines.append(f"DAQ restarts inside the file (reference counter went back): {len(tbound)}")
    for e,(a,b) in enumerate(rpairs):
        lines.append(f"   restart {e+1} at {(R[b,4]-t0)/3.6e12:8.3f} h after a {(R[b,4]-R[a,4])/3.6e12:6.1f} h stop: stave {ref} counter {R[a,3]} -> {R[b,3]}")
    nfix = 0 ### frames whose number is corrected
    eref = epoch[refrows]
    for s in staves:
        if(s==ref): continue
        for e in range(nep):
            tag = f"stave {s}" if(nep==1) else f"stave {s}, DAQ start {e+1}/{nep}"
            idx = np.where((F[:,2]==s) & (epoch==e))[0]
            if(len(idx)==0): continue
            idx = idx[np.argsort(F[idx,4])]
            S = F[idx]
            Re = R[eref==e]
            steps = []
            if(len(Re)>=2):
                m = measure_offsets(Re,S,P,window)
                meas = ~np.isnan(m)
                steps = step_function(S[meas,4],m[meas],minrun)
            if(len(steps)==0):
                lines.append(f"{tag}: WARNING no stable offset measured; its {len(idx)} frames are NOT synced (paired by equal trg_n, as in the input)")
                continue
            off = apply_steps(S[:,4],steps)
            trgcorr[idx] = S[:,3]-off
            nfix += int(np.sum(off!=0))
            nout = int(np.sum(m[meas]!=off[meas]))
            lines.append(f"{tag}: offset measured on {int(meas.sum())} of {len(S)} frames; {nout} measured frames disagree with the step function (outliers)")
            lines.append(f"   offset (trg_n of stave {s} minus that of stave {ref} for the same trigger) at the start: {int(steps[0][1]):+d}")
            for (tc,v,ta,tb),prev in zip(steps[1:],steps[:-1]):
                jr = phase_jump(Re,tc,P,t0)
                js = phase_jump(S,tc,P,t0)
                who = f"counters vs clock: stave {ref} {jr:+.2f}, stave {s} {js:+.2f}"
                lines.append(f"   slip at {(tc-t0)/3.6e12:8.3f} h (located within {(tb-ta)/1e9:6.1f} s): offset {int(prev[1]):+d} -> {int(v):+d}; {who}")

    ### the regrouping: per DAQ start, sort by corrected trg_n, reference stave last inside an event (as in the input)
    ### unique numbers: shift each later DAQ start so it continues the numbering through the stop
    shift = np.zeros(nep,dtype=np.int64)
    for e in range(1,nep):
        a,b = rpairs[e-1] ### last reference frame before the stop, first after
        prev,cur = (epoch==e-1),(epoch==e)
        cont = R[a,3]+shift[e-1]+int(round((R[b,4]-R[a,4])/P))-R[b,3]
        shift[e] = max(cont,trgcorr[prev].max()+shift[e-1]+1-trgcorr[cur].min())
        lines.append(f"DAQ start {e+1}: trigger numbers shifted by {shift[e]:+d} (raw trg_n = synced trg_n - shift)")
    trgcorr = trgcorr+shift[epoch]
    order = np.lexsort((-F[:,2],trgcorr,epoch))
    groups = []
    gid = np.zeros(len(F),dtype=np.int64)
    cur = None
    for r in order:
        key = (epoch[r],trgcorr[r])
        if(cur is None or key!=cur[0] or F[r,2] in [F[q,2] for q in cur[1]]):
            cur = (key,[])
            groups.append(cur)
        gid[r] = len(groups)-1
        cur[1].append(r)

    ### already in sync: no number corrected, no restart, and the events are those of the input
    nin = tin.GetEntries()
    nonempty = len(np.unique(F[:,0]))
    samepairs = (len(groups)==nonempty and len(np.unique(F[:,[0]]*len(groups)+gid[:,None]))==nonempty)
    insync = (nfix==0 and nep==1 and samepairs)
    if(insync):
        ### keep the events and the frames in them in the input order
        groups = sorted(((key,sorted(rows)) for key,rows in groups),key=lambda g: g[1][0])
        for i,(_,rows) in enumerate(groups): gid[rows] = i

    ### checks on the pairing, before (same input entry) and after (same DAQ start and corrected trg_n)
    for s in staves:
        if(s==ref): continue
        rows_s = np.where(F[:,2]==s)[0]
        S = F[rows_s]
        j = np.clip(np.searchsorted(R[:,4],S[:,4]),1,len(R)-1)
        j = np.where(np.abs(R[j-1,4]-S[:,4])<np.abs(R[j,4]-S[:,4]),j-1,j)
        same = np.abs(S[:,4]-R[j,4])<P/2. ### same trigger: the two staves' timestamps can differ by up to ~0.4 ms
        rows_r = refrows[j]
        before = same & (F[rows_s,0]==F[rows_r,0])
        after  = same & (gid[rows_s]==gid[rows_r])
        big = same & (F[rows_s,6]>=3) & (F[rows_r,6]>=3)
        lines.append(f"stave {s} vs {ref}: frame pairs from the same trigger (|dt|<P/2): {int(same.sum())}; in one event before {int(before.sum())}, after {int(after.sum())}")
        if(np.any(before & ~after)): lines.append(f"   WARNING {int((before & ~after).sum())} good pairs of the input are not in one event any more")
        lines.append(f"   of these with >=3 chips hit on both staves: {int(big.sum())}; in one event before {int((big&before).sum())}, after {int((big&after).sum())}")
    for name,g in (("before",F[:,0]),("after",gid)):
        n = g.max()+1
        lo = np.full(n,np.iinfo(np.int64).max); hi = np.zeros(n,dtype=np.int64)
        np.minimum.at(lo,g,F[:,4]); np.maximum.at(hi,g,F[:,4])
        nfr = np.bincount(g,minlength=n)
        lines.append(f"events with >1 frame, {name}: {int((nfr>1).sum())}; of these with frames more than P/2 apart in time (not one trigger): {int(((nfr>1)&(hi-lo>=P/2.)).sum())} (should be ~0 after)")
    gtrg = np.array([k[1] for k,_ in groups])
    _,cw = np.unique(gtrg,return_counts=True)
    lines.append(f"repeated event trg_n in the output: {int((cw>1).sum())} (should be 0); event trg_n increasing through the file: {bool(np.all(np.diff(gtrg)>=0))}")
    if(nin>nonempty): lines.append(f"note: {nin-nonempty} events of the input have no stave frames; they are dropped unless the file is copied as is")
    lines.append(f"events: {nin} in, {len(groups)} out; out events with >1 stave: {sum(1 for g in groups if len(g[1])>1)}")

    if(insync):
        ### event-level fields: right if they are those of the reference frame, else of the first frame
        lead = np.array([next((r for r in rows if F[r,2]==ref),rows[0]) for _,rows in groups])
        nstale = int(np.sum(np.any(H[F[lead,0]]!=F[lead][:,3:6],axis=1)))
        if(nstale==0):
            fin.Close()
            return copy_as_is(fin_name,outname,lines,"already in sync",outdir,log)
        lines.append(f"already in sync: events, order and frames are unchanged; only the event-level trg_n/ts of {nstale} events are corrected (stale in the input, e.g. where stave {ref} has no frame)")

    ### pass 2: write
    os.makedirs(outdir,exist_ok=True)
    fout = ROOT.TFile(outname,"RECREATE","",fin.GetCompressionSettings())
    tout = tin.CloneTree(0)
    ev = ROOT.detector_event()
    tout.SetBranchAddress("event",ev)
    last = -1
    nfr = 0
    for ig,(key,rows) in enumerate(groups):
        ev.st_ev_buffer.clear()
        tsb = None
        for r in rows:
            entry,k,sid = int(F[r,0]),int(F[r,1]),int(F[r,2])
            if(entry!=last):
                tin.GetEntry(entry)
                last = entry
            ev.st_ev_buffer.push_back(tin.event.st_ev_buffer[k])
            ev.st_ev_buffer.back().trg_n = int(key[1])
            if(sid==ref or tsb is None): tsb = (int(F[r,4]),int(F[r,5]))
            nfr += 1
        ev.trg_n = int(key[1])
        ev.ts_begin = tsb[0]
        ev.ts_end = tsb[1]
        ev.run_number = runnum
        tout.Fill()
        if(ig>0 and ig%500000==0): log(f"   wrote {ig}/{len(groups)} events")
    fout.cd()
    tout.Write()
    tmeta_out = tmeta.CloneTree(-1,"fast")
    tmeta_out.Write()
    lines.append(f"frames written {nfr} (read {len(F)})")
    fout.Close()
    fin.Close()
    return finish(outname,lines,log)
