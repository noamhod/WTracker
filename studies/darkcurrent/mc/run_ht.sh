#!/bin/bash
### reconstruct + extract the production MC tree at other HT binnings
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
for H in "$@"; do
  python scripts/multiproc_analyzer.py -conf dkstudy/conf/MC943HT${H}.txt > dkstudy/logs/MC943HT${H}_mp.log 2>&1
  python dkstudy/extract.py dkstudy/conf/MC943HT${H}.txt dkstudy/feat/MC943HT${H}_10.pkl 2>&1 | tail -1
done
