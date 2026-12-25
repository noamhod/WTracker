"""`wtracker reco` and `wtracker analyze` against the old scripts/multiproc_analyzer.py and scripts/pickle_analyzer.py:
the histogram file, the event pickles and the configuration pickle of the reconstruction, and the allplots ROOT file
and the track records of the analysis, must be identical (see reco_compare.py). Two workers, so the split into ranges,
the per-worker event files and the histogram merging are compared too. Each case runs in its own process."""
import subprocess
import sys
from pathlib import Path

import pytest

from wtracker.io.runs import facility_of

from .oldcode import LEGACY, have_legacy

pytestmark = [pytest.mark.legacy, pytest.mark.root, pytest.mark.slow,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
# (job, run, first entry, entries, extra inputs, the raw file that must exist)
CASES = [
    ("e320_jun2026.toml", 943, 100, 40, ["badtriggers"],
     D / "e320_prototype_beam_Jun102026_alignment/runs/tree_Run943.root"),
    # dark current: the butterfly cut is on; with the online and offline event displays (the file names are compared)
    ("e320_jun2026_darkcurrent.toml", 940, 0, 60, ["badtriggers", "displays"],
     D / "e320_prototype_beam_Jun102026_darkcurrent/runs/tree_Run940.root"),
    # the whole merged ELI beam run: 78 events, 1326 tracks
    ("eli_beam_sep2026_merged.toml", 1270, 0, 0, [], D / "eli_beam_Sep17_2026_merged/runs/tree_Run1270.root"),
    # cosmics with the noise mask; entries 5439 and 7748 have tracks across the two staves
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53, 5000, 3000, ["noise"],
     D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/tree_Run53.root"),
    # the noise scan of the first 5001 entries (old noise_analyzer.py vs wtracker noise), then the reco with it
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53, 0, 5000, ["noisescan"],
     D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/tree_Run53.root"),
    ("e320_mc_jun2026_HT1500.toml", 60, 0, 30, [], D / "e320_dkstudy/MC943v5_misaligned_wbkg/runs/tree_Run60.root"),
    # with the pixels and clusters kept in the events (MC: with their truth)
    # (and the analysis with the wave histograms and the EUDAQ tree, which needs the pixels)
    ("e320_mc_jun2026_HT1500.toml", 60, 0, 30, ["pixels", "waves", "eudaq"], D / "e320_dkstudy/MC943v5_misaligned_wbkg/runs/tree_Run60.root"),
]


@pytest.mark.parametrize("job,run,first,n,extras,raw", CASES, ids=[f"{c[0].removesuffix('.toml')}-{c[1]}" + "".join(f"-{x}" for x in c[4] if x not in ("badtriggers", "noise")) for c in CASES])
def test_reco_and_analysis_match_the_old_code(job, run, first, n, extras, raw, tmp_path_factory):
    if not raw.exists():
        pytest.skip(f"{raw} not found")
    work = tmp_path_factory.mktemp("reco")
    if facility_of(str(work)) is not None:
        pytest.skip(f"the temporary path {work} contains 'e320'/'eli': the old code would take it for a facility")
    r = subprocess.run([sys.executable, "-m", "tests.legacy.reco_compare", job, str(run), str(first), str(n), "2", str(work),
                        *extras, f"raw={raw}", "analyze"], capture_output=True, text=True, cwd=Path(__file__).resolve().parents[2])
    oks = [ln for ln in r.stdout.splitlines() if ln.startswith("OK")]
    print("\n".join(oks))
    assert r.returncode == 0 and any(o.startswith("OK analysis") for o in oks), (r.stdout[-2000:] + r.stderr[-4000:])
    assert ("noisescan" not in extras) or any(o.startswith("OK noise") for o in oks), oks
    assert ("displays" not in extras) or any(o.startswith("OK displays") for o in oks), oks
