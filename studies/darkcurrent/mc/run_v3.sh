#!/bin/bash
### final Run943-like MC: generate once, reconstruct + extract at HT 1250, 1000, 1500
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
python scripts/mc_generator.py -conf dkstudy/conf/MC943v3.txt -gen dkstudy/mc/gen_MC943v3.json > dkstudy/logs/MC943v3_gen.log 2>&1 || exit 1
grep -E "mixture|done:" dkstudy/logs/MC943v3_gen.log
for H in 1250 1000 1500; do
  C=dkstudy/conf/MC943v3.txt; [ $H != 1250 ] && C=dkstudy/conf/MC943v3HT${H}.txt
  python scripts/multiproc_analyzer.py -conf $C > dkstudy/logs/MC943v3HT${H}_mp.log 2>&1 || exit 1
  python dkstudy/extract.py $C dkstudy/feat/MC943v3HT${H}_30.pkl 2>&1 | tail -1
done
