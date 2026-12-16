#!/usr/bin/env bash
# B-meson PbPb chain with the pThatXncoll MC weight (2026-11-23), one tree: combined fits -> validation -> effER.
# Usage: bash Bmeson_PbPb_chain_driver.sh <ntKp|ntKstar|ntphi>     status: resultER/logs/Bmeson_chain_status.txt
A=/eos/home-h/hmarques/Analysis_CODES
T=$1
ST=$A/resultER/logs/Bmeson_chain_status.txt
say() { echo "$(date +%m-%d_%H:%M) $T $*" >> $ST; }

# 1. combined fits (every year), the three fits in parallel
say "fits start"
cd $A/fitER/combinedANA
for F in inclusive Bpt CentBin; do
  ( bash doCombinedRoofit.sh $T $F > ../logs/combined_PbPb23242526_${T}_${F}.log 2>&1 && say "fit $F OK" || say "fit $F FAIL" ) &
done
wait
grep -q "fit .* FAIL" <(grep " $T " $ST) && { say "STOP after fits"; exit 1; }

# 2. validation of every year (inclusive + every Bpt and CentBin bin)
say "validation start"
bash $A/plotER/Validation/logs/Bmeson_driver.sh $T
grep -q "FAIL $T" $A/plotER/Validation/logs/Bmeson_status.txt && { say "STOP after validation"; exit 1; }
say "validation OK"

# 3. effER of every year: the Bpt chain (README_eff_chain.md) and the CentBin chain (centMultBinned)
cd $A/effER
mkdir -p logs/Bmeson
for Y in PbPb23 PbPb24 PbPb25 PbPb26; do
  (
    L=logs/Bmeson/${T}_${Y}.log; : > $L
    run() { echo "$(date +%H:%M:%S) $1" >> $L; root -l -b -q "$1" >> $L 2>&1 || { say "effER $Y FAIL: $1"; exit 1; }; }
    C="\"$T\",\"$Y\""
    for M in '"0D","raw"' '"1D","raw"' '"2D","raw"' '"2D","Prediction"'; do run "accXeff_MAPS.C($C,$M)"; done
    # the inclusive maps read in the bins of every binned fit
    for V in Bpt CentBin; do
      for R in '"sPlot","0D","raw"' '"sPlot","1D","raw"' '"sPlot","2D","raw"' '"mWindow","2D","raw"' '"sideband","2D","raw"' '"sPlot","2D","Prediction"'; do
        run "accXeff_READ.C($C,\"$V\",$R)"
      done
      run "accXeff_COMPARISONS.C($C,\"$V\",{{\"2D\",\"raw\",\"sPlot\"},{\"2D\",\"raw\",\"mWindow\"},{\"2D\",\"raw\",\"sideband\"}},\"METHODS_comparison\",true)"
      run "accXeff_COMPARISONS.C($C,\"$V\",{{\"2D\",\"raw\",\"sPlot\"},{\"2D\",\"Prediction\",\"sPlot\"}},\"DATA_MC_AGREEMENT_reweight_comparison\",true)"
      run "Closure_methods.C($C,\"$V\")"
      say "effER $Y $V (inclusive maps) OK"
    done
    bash centMultBinned/run_centMultBinned.sh $T $Y CentBin > /dev/null 2>&1 && say "effER $Y CentBin OK" || say "effER $Y CentBin FAIL"
  ) &
done
wait
# the nominal Acc x Eff of every year in one plot, per analysis variable
for V in Bpt CentBin; do root -l -b -q "accXeff_YEARS.C(\"$T\",\"$V\")" >> logs/Bmeson/${T}_YEARS.log 2>&1 || say "effER YEARS $V FAIL"; done
root -l -b -q "accXeff_YEARS.C(\"$T\",\"CentBin\",{\"PbPb23\",\"PbPb24\",\"PbPb25\",\"PbPb26\"},\"binned\")" >> logs/Bmeson/${T}_YEARS.log 2>&1 || say "effER YEARS CentBin binned FAIL"
say "DONE"
