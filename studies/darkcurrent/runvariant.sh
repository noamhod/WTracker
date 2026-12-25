#!/bin/bash
### reconstruct + extract every run for one seeding variant, sequentially (multiproc takes all CPUs)
### usage: dkstudy/runvariant.sh VARIANT "RUNS" [key=value ...]     e.g. HT1000 "940 943" HT=1000
VAR=$1; RUNS=$2; shift 2
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT" && export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
for r in $RUNS; do
  C=dkstudy/conf/${VAR}_${r}.txt
  python dkstudy/mkconf.py $C $r $VAR "$@" >/dev/null || { echo "mkconf failed $r"; exit 1; }
  s=$(date +%s)
  python scripts/multiproc_analyzer.py -conf $C > dkstudy/logs/${VAR}_${r}_mp.log 2>&1 || { echo "run $r: multiproc FAILED"; continue; }
  m=$(date +%s)
  python dkstudy/extract.py $C dkstudy/feat/${VAR}_${r}.pkl 2>&1 | grep -E "^run " 
  e=$(date +%s)
  echo "   [$VAR] run $r: multiproc $((m-s)) s, extract $((e-m)) s"
done
