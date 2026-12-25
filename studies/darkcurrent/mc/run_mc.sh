#!/bin/bash
### generate + reconstruct + extract one Run943-like MC sample
### usage: dkstudy/mc/run_mc.sh GEN.json CONF.txt TAG
GEN=$1; CONF=$2; TAG=$3
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
RUN=$(python3 -c "import json;print(json.load(open('$GEN'))['run'])")
python scripts/mc_generator.py -conf $CONF -gen $GEN > dkstudy/logs/${TAG}_gen.log 2>&1 || exit 1
tail -4 dkstudy/logs/${TAG}_gen.log
python scripts/multiproc_analyzer.py -conf $CONF > dkstudy/logs/${TAG}_mp.log 2>&1 || exit 1
python dkstudy/extract.py $CONF dkstudy/feat/${TAG}_${RUN}.pkl 2>&1 | tail -1
