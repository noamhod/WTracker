#!/bin/bash
### the signal fitting sample (MC943v2fit, generous broad population) reconstructed at HT1500
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
python scripts/multiproc_analyzer.py -conf dkstudy/conf/MC943v2fitHT1500.txt > dkstudy/logs/MC943v2fitHT1500_mp.log 2>&1 || exit 1
python dkstudy/extract.py dkstudy/conf/MC943v2fitHT1500.txt dkstudy/feat/MC943v2fitHT1500_20.pkl 2>&1 | tail -1
