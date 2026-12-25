#!/bin/bash
### a Run943-like MC version: generate once, reconstruct + extract at HT 1250, 1000, 1500
### usage: dkstudy/mc/run_ver.sh v4      (needs dkstudy/mc/gen_MC943v4.json)
VER=$1; RUN=$(( 10*${VER#v} ))
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
D=data/e320_dkstudy/MC943${VER}_misaligned_wbkg/runs
sed "s#MC943_misaligned_wbkg/runs/tree_Run10.root#MC943${VER}_misaligned_wbkg/runs/tree_Run${RUN}.root#" dkstudy/conf/MC943.txt > dkstudy/conf/MC943${VER}.txt
python scripts/mc_generator.py -conf dkstudy/conf/MC943${VER}.txt -gen dkstudy/mc/gen_MC943${VER}.json > dkstudy/logs/MC943${VER}_gen.log 2>&1 || exit 1
grep -E "mixture|done:" dkstudy/logs/MC943${VER}_gen.log
for H in 1250 1000 1500; do
  C=dkstudy/conf/MC943${VER}.txt
  if [ $H != 1250 ]; then
    d=data/e320_dkstudy/MC943${VER}HT${H}_misaligned_wbkg/runs; mkdir -p $d; ln -sf $PWD/$D/tree_Run${RUN}.root $d/tree_Run${RUN}.root
    C=dkstudy/conf/MC943${VER}HT${H}.txt
    sed -e "s#MC943${VER}_misaligned_wbkg#MC943${VER}HT${H}_misaligned_wbkg#" -e "s#^\(seed_nbins_[a-z]*_[a-z]*\) = 1250#\1 = ${H}#" dkstudy/conf/MC943${VER}.txt > $C
  fi
  python scripts/multiproc_analyzer.py -conf $C > dkstudy/logs/MC943${VER}HT${H}_mp.log 2>&1 || exit 1
  python dkstudy/extract.py $C dkstudy/feat/MC943${VER}HT${H}_${RUN}.pkl 2>&1 | tail -1
done
