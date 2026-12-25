### 15 Dec (user question: tilts in step 1?): singles-only fits per stave on the final reco, chi2/dof<3, step-1 references and priors; xyztheta, tilts, both. The fitter refits the reco hits, so all start from the FINAL constants
F="$WTRACKER_LEGACY_ROOT"/scripts/alignment_fitter_multirun.py
for st in 0 1; do
  R=ALPIDE_4; [ $st = 1 ] && R=ALPIDE_9
  for tag in xyzt xyztT T; do
    python $F -conf conf_s1F_${tag}_st${st}.txt -runname HT100_minpairs9_s1F${tag}_st${st} -cuts final_chisq3 -ref $R > log_s1F_${tag}_st${st}.txt 2>&1 &
  done
done
wait
