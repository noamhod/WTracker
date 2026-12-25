# Installation

## Python environment

WTracker has its own virtual environment. The versions are pinned in `pyproject.toml`; they match those the old
code was validated with.

```bash
cd WTracker
python3 -m venv .venv                 # Python >= 3.11 (developed with 3.14)
.venv/bin/pip install -e ".[dev]"     # editable install + pytest
.venv/bin/wtracker --version
```

## ROOT

PyROOT is not on PyPI. Install ROOT (e.g. `brew install root` on macOS). `wtracker` finds ROOT's Python module by
itself (through `root-config`, or in the Homebrew folder `/opt/homebrew/Cellar/root/<version>/lib/root`, even when
Homebrew has not linked ROOT), so `thisroot.sh` is not needed to run wtracker; sourcing it does no harm. Check with

```bash
.venv/bin/python -c "from wtracker.io.rootenv import import_root; print(import_root().gROOT.GetVersion())"
```

This finds only the Python module. `source .venv/bin/activate` does not put ROOT's own commands (`root`,
`root-config`, `hadd`) on PATH. For those, source ROOT's setup script in the shell (Homebrew):

```bash
source /opt/homebrew/Cellar/root/6.36.06/bin/thisroot.sh
```

(or `brew link root`, which puts them in `/opt/homebrew/bin` for good).

The configuration system, the web editor and most unit tests do not need ROOT.

## DetectorEvent dictionaries

The raw EUDAQ trees need the `DetectorEvent` dictionary built for the DAQ software version that wrote them. The
headers are in `DetectorEvent/<date>/` of this repository, one folder per version, and the setup layer of each job
names the one it needs (`RUN.detevtlib`): `20251209` for ELI-NP, `20260318` for the E320 runs of 2026, older dates for
2025. The compiled libraries are not in git: build each version you need once on your machine (needs ROOT and cmake),
and again after a ROOT upgrade:

```bash
tools/build_detector_event.sh 20251209
tools/build_detector_event.sh 20260318
```

The library is loaded by absolute path, so `LD_LIBRARY_PATH` is not needed; a missing one is reported with the
command that builds it. Only one version can be loaded per process: the commands run one facility at a time.

## Local paths

Copy `local.example.toml` to `local.toml`, which is not in git, and set:

- `data_root`: the run-catalog paths are relative to it (the folder that holds `data/<campaign>/...`).
- `output_root`: everything WTracker writes goes below it. Default: `WTracker_data/` next to the repository
  folder (outside it, so outputs never mix with the code or end up in git).
- `legacy_root` (optional): the code before WTracker. Only the comparison tests (`tests/legacy`) and the old scripts
  in `studies/` and `legacy/` need it; without it those tests are skipped.

The environment variables `WTRACKER_DATA_ROOT` and `WTRACKER_OUTPUT_ROOT` override the file.
