#!/bin/bash
### reco of runs 53-59 with HT20/minpairs3 into data/zz_eli_htstudy_cosmics (side directory)
cd ~ && source venv/bin/activate && source setuproot.sh > /dev/null
cd "$WTRACKER_LEGACY_ROOT" && export LD_LIBRARY_PATH=$PWD/DetectorEvent/20251209:$LD_LIBRARY_PATH
S=/private/tmp/claude-501/s/118996329043/scratchpad/res
for r in 53 54 55 56 57 58 59; do
  echo "=== Run$r start $(date +%H:%M:%S)"
  python scripts/multiproc_analyzer.py -conf $S/cfg_ht20/cfg_Run$r.txt > $S/cfg_ht20/mp_Run$r.log 2>&1 || echo "multiproc Run$r FAILED"
  python scripts/pickle_analyzer.py   -conf $S/cfg_ht20/cfg_Run$r.txt > $S/cfg_ht20/pa_Run$r.log 2>&1 || echo "pickle_analyzer Run$r FAILED"
  echo "=== Run$r done $(date +%H:%M:%S)"
done
