"""`wtracker e320 beam-quality`, `wtracker e320 bpms`, `wtracker eli sync` and `wtracker mc` against the old
scripts/trigger_analyzer_new.py, bpms_analyzer.py, stave_trigger_sync.py and mc_generator.py (see
facility_compare.py): the bad-trigger lists, the ROOT files, the synced trees and the generated trees must be
identical. Each case runs in its own process."""
import subprocess
import sys
from pathlib import Path

import pytest

from wtracker.io.runs import facility_of

from .oldcode import LEGACY, have_legacy

pytestmark = [pytest.mark.legacy, pytest.mark.root, pytest.mark.slow,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
RAW943 = D / "e320_prototype_beam_Jun102026_alignment/runs/tree_Run943.root"
RAW502 = D / "e320_prototype_beam_Feb2025_alignment/runs/tree_Run502.root"
ELI = "data/eli_cosmics_Dec2025_alignmentX/runs"
CASES = [
    # E320 2026 beam run, every entry, the PV cuts of the job
    ("beamquality", ["e320_jun2026.toml", "943"], [], RAW943),
    # a slice that does not start at 0, with a low pixel-count cut and the occupancy maps
    ("beamquality", ["e320_jun2026.toml", "943"], ["first=2000", "last=4000", "maxocc=300", "hits"], RAW943),
    # the BPMs of a 2025 run (fixed EPICS fields), without its bad triggers
    ("bpms", ["e320_feb2025.toml", "502"], [], RAW502),
    # ELI cosmics slices: a counter slip of stave 1 (Run54 at 18.91 h), a DAQ restart after a 4-day stop (Run55),
    # a stretch that is already in sync (Run53 at 3 h: only the stale event-level fields are corrected)
    ("sync", [f"{ELI}/tree_Run54.root"], ["hours=18.91", "span=30000"], LEGACY / ELI / "tree_Run54.root"),
    ("sync", [f"{ELI}/tree_Run55.root"], ["restart", "span=30000"], LEGACY / ELI / "tree_Run55.root"),
    ("sync", [f"{ELI}/tree_Run53.root"], ["hours=3", "span=30000"], LEGACY / ELI / "tree_Run53.root"),
    # the fast MC, same seed, with the generators of the dark-current study (the high-chi2/dof misalignment): the
    # core and broad populations with background, and the beam-on background alone
    ("mc", ["e320_mc_jun2026_HT1500.toml", "gen_E320_Jun2026_dk_signal_v5.json"], ["nevents=40"],
     LEGACY / "dkstudy/mc/gen_MC943v5.json"),
    ("mc", ["e320_mc_jun2026_HT1500.toml", "gen_E320_Jun2026_dk_bkg_on.json"], ["nevents=60"],
     LEGACY / "dkstudy/mc/gen_MCBon.json"),
]


@pytest.mark.parametrize("mode,args,opts,need", CASES,
                         ids=[f"{c[0]}-{Path(c[1][-1]).stem if c[0] in ('sync', 'mc') else c[1][1]}-" + "-".join(o.split("=")[0] for o in c[2]) for c in CASES])
def test_facility_tools_match_the_old_code(mode, args, opts, need, tmp_path_factory):
    if not need.exists():
        pytest.skip(f"{need} not found")
    work = tmp_path_factory.mktemp("fac")
    if facility_of(str(work)) is not None:
        pytest.skip(f"the temporary path {work} contains 'e320'/'eli': the old code would take it for a facility")
    cmd = [sys.executable, "-m", "tests.legacy.facility_compare", mode]
    cmd += [args[0], str(work)] if mode == "sync" else [*args, str(work)]
    r = subprocess.run(cmd + opts, capture_output=True, text=True, cwd=Path(__file__).resolve().parents[2])
    oks = [ln for ln in r.stdout.splitlines() if ln.startswith("OK")]
    print("\n".join(oks))
    assert r.returncode == 0 and oks, (r.stdout[-2000:] + r.stderr[-4000:])
