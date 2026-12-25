"""`wtracker align chips` and `wtracker align staves` against the old scripts/alignment_fitter_multirun.py and
scripts/stave_alignment_fitter.py, on the track lists the old analysis left in the old run folders (see
align_compare.py): the histogram files, the selected tracks and the fitted constants must be identical.
Each case runs in its own process."""
import subprocess
import sys
from pathlib import Path

import pytest

from wtracker.io.runs import facility_of

from .oldcode import LEGACY, have_legacy

pytestmark = [pytest.mark.legacy, pytest.mark.root, pytest.mark.slow,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
COSMICS = D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs"
# (job, runs, options, a track list that must exist)
CASES = [
    # (no E320 case since 22 Dec 2026: the E320 cases ran on the removed alignmentX job; the old track list of the
    # high-chi2/dof job, 101 tracks from 11 Sep, loses all of them to the job's butterfly and strip cuts, in both codes)
    # ELI cosmics, two runs: dz and the chip tilts (step 3 of the ELI alignment), material layers, ALPIDE_4 as reference
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", "53,55", ["ref=ALPIDE_4", "trksperrun=1500", "axes2align=xyzthetatiltxtilty"],
     COSMICS / "run_000000053/tree_Run53_alltrks.pkl"),
    # ELI cosmics, the single-stave step on stave 1 (stave 0 held fixed)
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", "53", ["ref=ALPIDE_9", "alignment_stave_tracks=single", "alignment_stave=1"],
     COSMICS / "run_000000053/tree_Run53_alltrks.pkl"),
    # ELI beam, two merged runs
    ("eli_beam_sep2026_merged.toml", "1270,1271", ["ref=ALPIDE_4"], D / "eli_beam_Sep17_2026_merged/runs/run_0000001270/tree_Run1270_alltrks.pkl"),
    # the stave-to-stave fit (step 2 of the ELI alignment), stave 1 moving
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", "53,56", ["staves=1"], COSMICS / "run_000000053/tree_Run53_alltrks.pkl"),
]


@pytest.mark.parametrize("job,runs,opts,pkl", CASES, ids=[f"{c[0].removesuffix('.toml')}-{c[1]}-" + "-".join(o.split("=")[0] for o in c[2]) for c in CASES])
def test_alignment_matches_the_old_code(job, runs, opts, pkl, tmp_path_factory):
    if not pkl.exists():
        pytest.skip(f"{pkl} not found")
    work = tmp_path_factory.mktemp("align")
    if facility_of(str(work)) is not None:
        pytest.skip(f"the temporary path {work} contains 'e320'/'eli': the old code would take it for a facility")
    r = subprocess.run([sys.executable, "-m", "tests.legacy.align_compare", job, runs, str(work), *opts],
                       capture_output=True, text=True, cwd=Path(__file__).resolve().parents[2])
    oks = [ln for ln in r.stdout.splitlines() if ln.startswith("OK")]
    print("\n".join(oks))
    assert r.returncode == 0 and oks, (r.stdout[-2000:] + r.stderr[-4000:])
