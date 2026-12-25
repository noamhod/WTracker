#!/bin/bash
### reco of runs 53-59 with the chi2 fix + fit_theta2_pMeV=1100, HT500/mp9 and HT20/mp3, into side directories
cd ~ && source venv/bin/activate && source setuproot.sh > /dev/null
cd "$WTRACKER_LEGACY_ROOT" && export LD_LIBRARY_PATH=$PWD/DetectorEvent/20251209:$LD_LIBRARY_PATH
S=/private/tmp/claude-501/s/118996329043/scratchpad/res
for H in ht500 ht20; do
for r in 53 54 55 56 57 58 59; do
  echo "=== $H Run$r start $(date +%H:%M:%S)"
  python scripts/multiproc_analyzer.py -conf $S/cfg_msfix_$H/cfg_Run$r.txt > $S/cfg_msfix_$H/mp_Run$r.log 2>&1 || echo "multiproc $H Run$r FAILED"
  python scripts/pickle_analyzer.py   -conf $S/cfg_msfix_$H/cfg_Run$r.txt > $S/cfg_msfix_$H/pa_Run$r.log 2>&1 || echo "pickle_analyzer $H Run$r FAILED"
  echo "=== $H Run$r done $(date +%H:%M:%S)"
done
done
echo ALLDONE
