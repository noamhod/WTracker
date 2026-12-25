#!/bin/bash
# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
# Build the ROOT dictionary of one DetectorEvent version (needs ROOT and cmake):
#   tools/build_detector_event.sh 20260318
# The library, its .pcm and .rootmap end up in DetectorEvent/<version>/, where wtracker loads them from.
set -euo pipefail
v=${1:?usage: $0 <version, e.g. 20260318>}
here=$(cd "$(dirname "$0")/.." && pwd)
src="$here/DetectorEvent/$v"
[ -f "$src/CMakeLists.txt" ] || { echo "no DetectorEvent/$v"; exit 1; }
mkdir -p "$src/build"
cd "$src/build"
cmake .. >/dev/null
make
cp -p libtrk_event_dict.* libtrk_event_dict_rdict.pcm "$src/" 2>/dev/null || true
[ -f module.modulemap ] && cp -p module.modulemap "$src/"
echo "built DetectorEvent/$v"
