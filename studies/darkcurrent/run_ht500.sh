#!/bin/bash
### everything needed for the HT500 analysis (data + MC), and the signal MC at HT 750/1000/1250 for the cut flow
cd "$WTRACKER_LEGACY_ROOT"
s=$(date +%s); dkstudy/runvariant.sh HT500c "943" HT=500 nmax2process=2000
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1; cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
python dkstudy/mkconf_bkg.py BKG500 500 934 936 937 938 939
for r in 936 937 938 939 934; do
  t=$(date +%s)
  python scripts/multiproc_analyzer.py -conf dkstudy/conf/BKG500_${r}.txt > dkstudy/logs/BKG500_${r}_mp.log 2>&1 || { echo "BKG500 $r FAILED"; continue; }
  python dkstudy/extract.py dkstudy/conf/BKG500_${r}.txt dkstudy/feat/BKG500_${r}.pkl 2>&1 | tail -1
  echo "   [BKG500] run $r: $(( $(date +%s)-t )) s"
done
for spec in "MCBoff 51 500" "MCBon 52 500" "MC943v5 60 500" "MC943v5 60 750" "MC943v5 60 1000" "MC943v5 60 1250"; do
  dkstudy/mc/reco_ht.sh $spec
done
echo "ALL DONE in $(( $(date +%s)-s )) s"
