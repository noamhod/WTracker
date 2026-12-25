#!/bin/bash
### generate one MC sample and reconstruct + extract it at HT1500 only (the reco config is MC943v4HT1500's)
### usage: dkstudy/mc/run_mc1500.sh TAG RUN    (needs dkstudy/mc/gen_<TAG>.json writing data/e320_dkstudy/<TAG>/...)
TAG=$1; RUN=$2
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
C=dkstudy/conf/${TAG}.txt
sed "s#^inputfile = .*#inputfile = data/e320_dkstudy/${TAG}_misaligned_wbkg/runs/tree_Run${RUN}.root#" dkstudy/conf/MC943v4HT1500.txt > $C
python scripts/mc_generator.py -conf $C -gen dkstudy/mc/gen_${TAG}.json > dkstudy/logs/${TAG}_gen.log 2>&1 || exit 1
grep -E "mixture|done:" dkstudy/logs/${TAG}_gen.log
python scripts/multiproc_analyzer.py -conf $C > dkstudy/logs/${TAG}_mp.log 2>&1 || exit 1
python dkstudy/extract.py $C dkstudy/feat/${TAG}_${RUN}.pkl 2>&1 | tail -1
