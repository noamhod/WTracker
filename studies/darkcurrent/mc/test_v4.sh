#!/bin/bash
### a quick v4 test: generate (the json's nevents), reconstruct at HT1250, extract
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
sed "s#MC943_misaligned_wbkg/runs/tree_Run10.root#MC943v4_misaligned_wbkg/runs/tree_Run40.root#" dkstudy/conf/MC943.txt > dkstudy/conf/MC943v4.txt
python scripts/mc_generator.py -conf dkstudy/conf/MC943v4.txt -gen dkstudy/mc/gen_MC943v4.json > dkstudy/logs/MC943v4test_gen.log 2>&1 || exit 1
grep -E "mixture|done:" dkstudy/logs/MC943v4test_gen.log
python scripts/multiproc_analyzer.py -conf dkstudy/conf/MC943v4.txt > dkstudy/logs/MC943v4test_mp.log 2>&1 || exit 1
python dkstudy/extract.py dkstudy/conf/MC943v4.txt dkstudy/feat/MC943v4test_40.pkl 2>&1 | tail -1
