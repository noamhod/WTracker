"""Pixels, DAQ errors, accelerator data, clusters and the noise mask: wtracker against the old code on real raw
files (and an MC file). Each case runs in its own process (one DetectorEvent version per process)."""
import subprocess
import sys

import pytest

from .oldcode import LEGACY, have_legacy

pytestmark = [pytest.mark.legacy, pytest.mark.root, pytest.mark.slow,
              pytest.mark.skipif(not have_legacy(), reason="the old code not found (legacy_root in local.toml)")]

D = LEGACY / "data"
CASES = [
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53,
     D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/run_000000053/tree_Run53.root", 0, 3000,
     D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/run_000000055/tree_Run55_noise.root"),
    # entries of Run53 with clusters on all three layers (found by a scan): the seeding, the hole rule and the
    # material-layer fits on two staves
    ("eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", 53,
     D / "eli_cosmics_Dec2025_synced_wmatmap_2200MeV/runs/run_000000053/tree_Run53.root",
     "5439,7748,10661,11204,28058,40148,42325,55932,57296,95806,98785,100337,102625,104499,105501,105950,108728,"
     "109244,111603,111970,112336,129269,133997,139807,150598,154111,156918,158963,163933,170928,171481,174624,"
     "177165,177401,179287,179463,180279,181558,182653,190152", 0, None),
    ("e320_jun2026.toml", 943,
     D / "e320_prototype_beam_Jun102026_alignment/runs/run_0000943/tree_Run943.root", 100, 20, None),
    ("e320_mc_jun2026_HT1500.toml", 60, D / "e320_dkstudy/MC943v5_misaligned_wbkg/runs/run_0000060/tree_Run60.root", 0, 50, None),
]


@pytest.mark.parametrize("job,run,raw,first,n,noise", CASES, ids=[f"{c[0].removesuffix('.toml')}-{c[1]}-{k}" for k, c in enumerate(CASES)])
def test_reco_input(job, run, raw, first, n, noise):
    if not raw.exists():
        pytest.skip(f"{raw} not found")
    args = [sys.executable, "-m", "tests.legacy.raw_compare", job, str(run), str(raw), str(first), str(n)]
    if noise is not None and noise.exists():
        args.append(str(noise))
    from pathlib import Path
    r = subprocess.run(args, capture_output=True, text=True, cwd=Path(__file__).resolve().parents[2])
    print(r.stdout[-2000:])
    assert r.returncode == 0, (r.stdout[-3000:] + r.stderr[-3000:])
    assert "OK entries=" in r.stdout
