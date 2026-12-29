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

The raw EUDAQ trees store the DAQ's C++ classes (`detector_event`, `stave_event`, `chip_event`, ...), so reading
them needs the DetectorEvent dictionary built for the DAQ software version that wrote them. The headers are in
`DetectorEvent/<date>/` of this repository, one folder per version, and the setup layer of each job names the one it
needs (`RUN.detevtlib`):

| version | data |
|---|---|
| `20251209` | ELI-NP, beam and cosmics |
| `20260318` | E320 in 2026 (Mar, Jun, the Dec cosmics) and its MC |
| `20250517` | E320 in Nov 2025 |
| `20250223` | E320 in Feb 2025 and its MC |

### Building

The compiled libraries are not in git. Build each version you need once on your machine, and again after a ROOT
upgrade (it must be built with the ROOT that runs WTracker). It needs ROOT (`root-config` on PATH, e.g. after
sourcing `thisroot.sh`) and cmake:

```bash
tools/build_detector_event.sh 20251209
tools/build_detector_event.sh 20260318
```

The script does what the README in each folder describes, in a `build/` subfolder, and copies the results up:

```bash
cd DetectorEvent/20251209
mkdir -p build && cd build
cmake .. && make
cp libtrk_event_dict.* libtrk_event_dict_rdict.pcm ..     # module.modulemap too, if made
```

It leaves three files in `DetectorEvent/20251209/`: the library (`libtrk_event_dict.so` on Linux,
`libtrk_event_dict.dylib` on macOS), `libtrk_event_dict_rdict.pcm` and `libtrk_event_dict.rootmap`. The `.pcm` must
stay next to the library.

### LD_LIBRARY_PATH

WTracker does not need it: it loads the version the job names by its absolute path, and a missing library is
reported with the command that builds it. A different version on `LD_LIBRARY_PATH` does no harm to WTracker
(checked: the same pixels with and without).

Plain ROOT needs it: an interactive `root` session, a TBrowser, your own macros, or older scripts find the classes
through the `.rootmap` files in the folders of `LD_LIBRARY_PATH` (on macOS too; `DYLD_LIBRARY_PATH` is not needed).
Without it, reading the events of a raw file fails (in PyROOT: `Could not find
"cppyy_cast<detector_event*>"`). Add the folder of the version whose
files you open, for good in `~/.zshrc` (macOS) or `~/.bashrc` (Linux):

```bash
export LD_LIBRARY_PATH=/path/to/WTracker/DetectorEvent/20251209:$LD_LIBRARY_PATH
```

Put one version on it at a time, the one that wrote the files. With another, ROOT still reads the file but drops
what that version does not know, with only a warning: e.g. with `20251209` an E320 file of 2026 loses its EPICS block
(`no dictionary for class epics_frame`). Only one version can be loaded in one process, so one WTracker command
reads the files of one version.

## Local paths

Copy `local.example.toml` to `local.toml`, which is not in git, and set:

- `data_root`: the run-catalog paths are relative to it (the folder that holds `data/<campaign>/...`).
- `output_root`: everything WTracker writes goes below it. Default: `WTracker_data/` next to the repository
  folder (outside it, so outputs never mix with the code or end up in git).
- `legacy_root` (optional): the code before WTracker. Only the comparison tests (`tests/legacy`) and the old scripts
  in `studies/` and `legacy/` need it; without it those tests are skipped.

The environment variables `WTRACKER_DATA_ROOT` and `WTRACKER_OUTPUT_ROOT` override the file.
