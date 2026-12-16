#!/usr/bin/env bash
# ntmix ppRef chain (2026-11-23), from the scored nn_auc sample to the X(3872)/psi(2S) ratio:
#   Punzi record -> fits (ppRef + ppRef_nonPrompt; inclusive, Bpt, nChargedTracks) -> non-prompt lxy study ->
#   validation (nominal + prompt/non-prompt mixture with the pT-inclusive fraction) -> effER (Bpt, nChargedTracks) -> resultER
# Usage: bash ppRef_ntmix_chain_driver.sh [first step, 1-6]      status: resultER/logs/ppRef_ntmix_chain_status.txt, logs: resultER/logs/ppRef_fullchain/
A=/eos/home-h/hmarques/Analysis_CODES
L=$A/resultER/logs/ppRef_fullchain
ST=$A/resultER/logs/ppRef_ntmix_chain_status.txt
mkdir -p $L
say() { echo "$(date +%m-%d_%H:%M) $*" >> $ST; }
stop() { say "STOP: $*"; exit 1; }
FROM=${1:-1}

if (( FROM <= 1 )); then
# 1. Punzi record
say "punzi start"
S=$A/selectionER/scored_samples/ntmix/ppRef_pt7p5y24/flat_ntmix_ppRef_pt7p5y24_nn_auc_scored
cd $A/selectionER
root -l -b -q "optimalCUT_X_punzi.C(\"ntmix/ppRef_pt7p5y24\",\"${S}_DATA.root\",\"${S}_MC_X3872.root\",\"((Bpt > 7.5) && (Bpt < 50)) && (abs(By) < 2.4) && (BQvalue < 0.20)\",\"nn_auc\")" > $L/punzi.log 2>&1 || stop "punzi"
say "punzi OK"

fi

if (( FROM <= 2 )); then
# 2. fits: tree x system in parallel, the three fits of one tree x system in sequence
say "fits start"
cd $A/fitER
for T in ntmix_X3872 ntmix_PSI2S; do
  for SYS in ppRef ppRef_nonPrompt; do
    (
      for F in inclusive Bpt nChargedTracks; do
        bash doRoofit.sh $T $SYS $F > $L/fit_${T}_${SYS}_${F}.log 2>&1 && say "fit $T $SYS $F OK" || say "fit $T $SYS $F FAIL"
      done
    ) &
  done
done
wait
grep -q "fit .* FAIL" <(sed -n '/fits start/,$p' $ST) && stop "after fits"

fi

if (( FROM <= 3 )); then
# 3. non-prompt lxy shapes and data-driven non-prompt fractions (inclusive + binned)
say "nonPrompt study start"
cd $A/plotER/nonPrompt_STUDY_lxy
root -l -b -q 'plot_nonPrompt_lxyShapes.C("ppRef", 0)' > $L/np_lxyShapes.log 2>&1 || stop "np lxyShapes"
root -l -b -q 'plot_nonPrompt_fraction.C("ppRef", true)' > $L/np_fraction_inclusive.log 2>&1 || stop "np fraction inclusive"
root -l -b -q 'plot_nonPrompt_fraction.C("ppRef", false)' > $L/np_fraction_binned.log 2>&1 || stop "np fraction binned"
say "nonPrompt study OK"

fi

if (( FROM <= 4 )); then
# 4. validation: nominal (inclusive + every Bpt and nChargedTracks bin), then the prompt + non-prompt mixture with the
#    pT-inclusive non-prompt fraction (B-enriched, B-suppressed, inclusive); one at a time (ACLiC in one folder)
say "validation start"
cd $A/plotER/Validation
NP=$A/plotER/nonPrompt_STUDY_lxy
FR=$NP/ppRef/nonprompt_fraction_inclusive.root
for T in ntmix_X3872 ntmix_PSI2S; do
  P=${T#ntmix_}; H=$([[ $P == PSI2S ]] && echo Psi2S || echo X3872)
  MIX=$A/fitER/ROOTfiles/ppRef_nonPrompt/nominalFitModel_${T}_ppRef_nonPrompt.root
  O=$NP/prompt_plus_NP_Validation/ppRef/$T
  bash run_DataSIGNAL_VS_MC.sh $T ppRef > $L/validation_${P}.log 2>&1 || stop "validation $T"
  bash run_DataSIGNAL_VS_MC.sh $T ppRef_nonPrompt '' '' 0 $O/nonprompt "ppRef B-enriched Signal" "MC np" 0 nonprompt $FR '' '' 0 > $L/validation_promptNP_${P}_nonprompt.log 2>&1 || stop "np validation $T nonprompt"
  bash run_DataSIGNAL_VS_MC.sh $T ppRef '' '' 0 $O/prompt "ppRef B-suppressed Signal" "MC" 0 prompt $FR $MIX h${H}_dataDriven_nonprompt_fraction_inclusive 0 > $L/validation_promptNP_${P}_prompt.log 2>&1 || stop "np validation $T prompt"
  bash run_DataSIGNAL_VS_MC.sh $T ppRef '' '' 0 $O/inclusive "ppRef Inclusive Signal" "MC" 0 '' $FR $MIX h${H}_dataDriven_nonprompt_fraction_inclusive 0 > $L/validation_promptNP_${P}_inclusive.log 2>&1 || stop "np validation $T inclusive"
  say "validation $T OK"
done

fi

if (( FROM <= 5 )); then
# 5. effER: inclusive maps read in the Bpt and nChargedTracks bins (resultER input), and the per-bin nChargedTracks maps
say "effER start"
cd $A/effER
for T in ntmix_X3872 ntmix_PSI2S; do
  (
    P=${T#ntmix_}
    run() { echo "$(date +%H:%M:%S) $1" >> $L/eff_${P}.log; root -l -b -q "$1" >> $L/eff_${P}.log 2>&1 || { say "effER $T FAIL: $1"; exit 1; }; }
    : > $L/eff_${P}.log
    C="\"$T\",\"ppRef\""
    for M in '"0D","raw"' '"1D","raw"' '"2D","raw"' '"2D","Prediction"'; do run "accXeff_MAPS.C($C,$M)"; done
    for V in Bpt nChargedTracks; do
      for R in '"sPlot","0D","raw"' '"sPlot","1D","raw"' '"sPlot","2D","raw"' '"mWindow","2D","raw"' '"sideband","2D","raw"' '"sPlot","2D","Prediction"'; do
        run "accXeff_READ.C($C,\"$V\",$R)"
      done
      run "accXeff_COMPARISONS.C($C,\"$V\",{{\"2D\",\"raw\",\"sPlot\"},{\"2D\",\"raw\",\"mWindow\"},{\"2D\",\"raw\",\"sideband\"}},\"METHODS_comparison\",true)"
      run "accXeff_COMPARISONS.C($C,\"$V\",{{\"2D\",\"raw\",\"sPlot\"},{\"2D\",\"Prediction\",\"sPlot\"}},\"DATA_MC_AGREEMENT_reweight_comparison\",true)"
      run "Closure_methods.C($C,\"$V\")"
    done
    say "effER $T OK"
    bash centMultBinned/run_centMultBinned.sh $T ppRef nChargedTracks > /dev/null 2>&1 && say "effER $T nChargedTracks binned OK" || say "effER $T nChargedTracks binned FAIL"
  ) &
done
wait
grep -q "effER .* FAIL:" <(sed -n '/effER start/,$p' $ST) && stop "after effER"

fi

if (( FROM <= 6 )); then
# 6. resultER: ratio-level uncertainties, then the X(3872)/psi(2S) ratio
cd $A/resultER
for V in Bpt nChargedTracks; do
  root -l -b -q "ntmix_UNCpropagator.C(\"ppRef\",\"$V\")" > $L/unc_${V}.log 2>&1 || stop "unc $V"
  root -l -b -q "Ratio_CorrectedYields.C(\"ppRef\",\"$V\")" > $L/ratio_${V}.log 2>&1 || stop "ratio $V"
  say "resultER $V OK"
done
fi

say "DONE"
