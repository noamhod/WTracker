### the no-cut plot runs of the fitter on the final reco (constants of iteration 4 of all three steps), and one more tilts fit as a check (errors, remaining change)
F="$WTRACKER_LEGACY_ROOT"/scripts/alignment_fitter_multirun.py
python $F -conf conf_final_all.txt    -runname HT100_minpairs9_allstaves    -cuts final_nocuts -pltonly 1 > log_all.txt 2>&1 &
python $F -conf conf_final_single.txt -runname HT100_minpairs9_singlestaves -cuts final_nocuts -pltonly 1 > log_single.txt 2>&1 &
python $F -conf conf_final_cross.txt  -runname HT100_minpairs9_crossstaves  -cuts final_nocuts -pltonly 1 > log_cross.txt 2>&1 &
python $F -conf conf_tilts_check.txt  -runname HT100_minpairs9_tiltscheck   -cuts final_chisq3 -ref ALPIDE_4 > log_tiltscheck.txt 2>&1 &
wait
