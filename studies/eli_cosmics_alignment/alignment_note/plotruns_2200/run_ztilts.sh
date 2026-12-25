### 15 Dec (user's question): step 3 with z free per chip, on the final reco, chi2/dof<3, all tracks, reference ALPIDE_4; and z alone as a comparison
F="$WTRACKER_LEGACY_ROOT"/scripts/alignment_fitter_multirun.py
python $F -conf conf_ztilts.txt -runname HT100_minpairs9_ztilts -cuts final_chisq3 -ref ALPIDE_4 > log_ztilts.txt 2>&1 &
python $F -conf conf_zonly.txt  -runname HT100_minpairs9_zonly  -cuts final_chisq3 -ref ALPIDE_4 > log_zonly.txt 2>&1 &
wait
