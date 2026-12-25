#!/bin/bash
### re-reconstruct an existing MC tree at another HT binning (all 16 seed_nbins_*) and extract it
### usage: dkstudy/mc/reco_ht.sh TAG RUN HT    (needs dkstudy/conf/<TAG>.txt; writes dkstudy/feat/<TAG>HT<HT>_<RUN>.pkl)
TAG=$1; RUN=$2; H=$3
cd ~ && source venv/bin/activate && source setuproot.sh >/dev/null 2>&1
cd "$WTRACKER_LEGACY_ROOT"
export LD_LIBRARY_PATH=$PWD/DetectorEvent/20260318:$LD_LIBRARY_PATH
D=data/e320_dkstudy/${TAG}HT${H}_misaligned_wbkg/runs; mkdir -p $D
ln -sf $PWD/data/e320_dkstudy/${TAG}_misaligned_wbkg/runs/tree_Run${RUN}.root $D/tree_Run${RUN}.root
C=dkstudy/conf/${TAG}HT${H}.txt
sed -e "s#^inputfile = .*#inputfile = $D/tree_Run${RUN}.root#" -e "s#^\(seed_nbins_[a-z]*_[a-z]*\) *= *[0-9]*#\1 = ${H}#" dkstudy/conf/${TAG}.txt > $C
s=$(date +%s)
python scripts/multiproc_analyzer.py -conf $C > dkstudy/logs/${TAG}HT${H}_mp.log 2>&1 || { echo "$TAG HT$H: multiproc FAILED"; exit 1; }
python dkstudy/extract.py $C dkstudy/feat/${TAG}HT${H}_${RUN}.pkl 2>&1 | tail -1
echo "   [$TAG HT$H] $(( $(date +%s)-s )) s"
