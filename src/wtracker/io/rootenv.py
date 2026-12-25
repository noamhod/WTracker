# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Importing PyROOT and loading the DetectorEvent dictionary.

ROOT is optional for everything except reading raw files and writing histograms. `import_root()` finds it even
without thisroot.sh (via root-config, or a Homebrew install). The DetectorEvent dictionary is loaded from
DetectorEvent/<version>/ by absolute path, so LD_LIBRARY_PATH is not needed. Only one version can be loaded per
process (they define the same classes).
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

from ..errors import WTrackerError

_loaded_version: str | None = None
_declared: str | None = None


def import_root():
    """The ROOT module (raises WTrackerError if PyROOT cannot be found)."""
    try:
        import ROOT
        return ROOT
    except ImportError:
        pass
    cands = []
    rc = shutil.which("root-config")
    if rc:
        cands.append(subprocess.run([rc, "--libdir"], capture_output=True, text=True).stdout.strip())
    cands += [str(p) for p in sorted(Path("/opt/homebrew/Cellar/root").glob("*/lib/root"), reverse=True)]
    cands += [str(p) for p in sorted(Path("/usr/local/Cellar/root").glob("*/lib/root"), reverse=True)]
    for c in cands:
        if c and (Path(c) / "ROOT").exists():
            sys.path.insert(0, c)
            try:
                import ROOT
                return ROOT
            except ImportError:
                sys.path.remove(c)
    raise WTrackerError("PyROOT not found: source thisroot.sh, or put ROOT's lib/root on PYTHONPATH")


def detector_event_dir(version: str, root: Path | None = None) -> Path:
    from ..settings import REPO
    base = Path(root) if root else REPO / "DetectorEvent"
    return base / version


def load_detector_event(version: str, root: Path | None = None):
    """Load the DetectorEvent dictionary `version` (RUN.detevtlib). Returns ROOT."""
    global _loaded_version
    ROOT = import_root()
    if _loaded_version == version:
        return ROOT
    if _loaded_version is not None:
        raise WTrackerError(f"DetectorEvent {_loaded_version} is already loaded in this process; "
                            f"{version} needs a separate process")
    d = detector_event_dir(version, root)
    lib = next((d / n for n in ("libtrk_event_dict.dylib", "libtrk_event_dict.so") if (d / n).exists()), None)
    if lib is None:
        raise WTrackerError(f"no DetectorEvent library in {d}: build it with tools/build_detector_event.sh {version}")
    ROOT.gInterpreter.AddIncludePath(str(d) + "/")
    if ROOT.gSystem.Load(str(lib)) < 0:
        raise WTrackerError(f"could not load {lib}")
    _loaded_version = version
    return ROOT


def declare_flat_event(is_mc: bool):
    """The simulated (MC) and the preprocessed files use plain structs instead of the DetectorEvent classes."""
    global _declared
    kind = "mc" if is_mc else "preprocessed"
    if _declared == kind:
        return
    if _declared is not None:
        raise WTrackerError(f"the {_declared} event structs are already declared in this process")
    ROOT = import_root()
    if is_mc:
        ROOT.gROOT.ProcessLine("struct pixel  { Int_t ix; Int_t iy; Float_t xOrig; Float_t yOrig; Float_t xFake; Float_t yFake; "
                               "Float_t Azx; Float_t Bzx; Float_t Azy; Float_t Bzy; Float_t Vx; Float_t Vy; Float_t Vz; };")
    else:
        ROOT.gROOT.ProcessLine("struct pixel  { Int_t ix; Int_t iy; };")
    ROOT.gROOT.ProcessLine("struct chip   { Int_t chip_id; std::vector<pixel> hits; };")
    ROOT.gROOT.ProcessLine("struct stave  { Int_t stave_id; std::vector<chip> ch_ev_buffer; };")
    ROOT.gROOT.ProcessLine("struct event  { Int_t trg_n; Double_t ts_begin; Double_t ts_end; std::vector<stave> st_ev_buffer; };")
    ROOT.gROOT.ProcessLine("struct run_meta_data  { Int_t run_number; Double_t run_start; Double_t run_end; };")
    _declared = kind
