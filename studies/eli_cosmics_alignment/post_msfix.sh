#!/bin/bash
### extraction + matching + re-analysis on the msfix reconstructions
cd ~ && source venv/bin/activate && source setuproot.sh > /dev/null
cd "$WTRACKER_LEGACY_ROOT" && export LD_LIBRARY_PATH=$PWD/DetectorEvent/20251209:$LD_LIBRARY_PATH
S=/private/tmp/claude-501/s/118996329043/scratchpad/res
R=53,54,55,56,57,58,59
python $S/extract.py $S/cfg_msfix_ht500/cfg_Run53.txt $PWD/data/zz_eli_msfix_cosmics_ht500/runs $S/msfix_ht500.npz $R
python $S/extract.py $S/cfg_msfix_ht20/cfg_Run53.txt  $PWD/data/zz_eli_msfix_cosmics_ht20/runs  $S/msfix_ht20.npz  $R
python $S/ana8.py $S/msfix_ht20.npz $S/msfix_ht500.npz $R $S/msfix_match.pkl | head -5
mkdir -p $S/figmsfix
python $S/ana11.py $S/msfix_ht500.npz $S/msfix_ht20.npz $S/msfix_match.pkl $S/figmsfix
echo POSTDONE
