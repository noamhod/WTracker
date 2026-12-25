# Studies

The analysis studies done with the old code, kept here as sources. They are **not part of the `wtracker` package**: they
import the OLD library (`tracker_lib`) and read the OLD `.txt` configurations, and nothing here is tested.

| folder | what | from the old code |
|---|---|---|
| `darkcurrent/` | the E320 dark-current (Run940) studies, with their MC (`mc/`) and configurations (`conf/`). The final BDT (`bdt_final.py`) is now part of wtracker: `wtracker bdt` and `CUTS.cut_bdt` ([docs/bdt.md](../docs/bdt.md)) | `dkstudy/` (the LaTeX note stays in `dkstudy/note/`) |
| `eli_cosmics_alignment/` | the ELI cosmics alignment, pulls and chi2 studies behind the note | `notes/eli_cosmics_pulls_chi2/analysis/` (the note itself stays there) |
| `plots/` | plot scripts for talks and notes | `plots/` |
| `scripts/` | single-script studies: event mixing (`mixed_event_analyzer.py`), cluster resolution, the seeding-bias toy, the MC truth summary, the dark-current alignment fitter, and the May 2025 EPICS MATLAB vs ALPIDE comparison (`E320_matlab_pvs_to_python.py`) | `scripts/` |

Only the sources moved: the outputs (pickles, ROOT files, PDFs, logs) are still with the old code, and so are the
snapshot files (`*.py_<date>`).

## Running one

From the folder of the old code, which has the old library, the old configurations and the data the scripts expect
under relative paths. The scripts find it through `WTRACKER_LEGACY_ROOT` (set it to `legacy_root` of `local.toml`):

```bash
export WTRACKER_LEGACY_ROOT=/path/to/old/code
cd $WTRACKER_LEGACY_ROOT
PYTHONPATH=$PWD python /path/to/WTracker/studies/scripts/seeding_bias_toy.py
```

## Porting

A study is ported when it is next used: its inputs then come from the `wtracker` outputs (the track lists
`<stem>_alltrks.pkl` and the event files have the same format), its configuration from a job, and its library calls
from `wtracker` (see the old-to-new table in `docs/dev/porting_status.md`). A ported study moves to a folder of its own
with a short README and, where it computes a number that matters, a test.
