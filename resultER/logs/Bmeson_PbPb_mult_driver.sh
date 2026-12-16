#!/usr/bin/env bash
# B-meson PbPb multiplicity chain (2026-11-24): efficiency-corrected nChargedTracks, PbPb23 + PbPb24 (the years with a
# tracking-efficiency table), bins 1000-2000-3000-4000-5000-6000 (fitER/fit_inputs.sh), MC weight pThatXncoll.
#   per tree, the three trees in parallel: combined fit -> validation of every multiplicity bin of each year ->
#   effER of each year (inclusive maps read in the multiplicity bins + per-bin maps, centMultBinned)
#   then: accXeff_YEARS (inclusive + binned maps), Bmeson_Ratios (inclusive + binned Acc x Eff)
# Usage: bash Bmeson_PbPb_mult_driver.sh      status: resultER/logs/Bmeson_mult_status.txt
A=/eos/home-h/hmarques/Analysis_CODES
ST=$A/resultER/logs/Bmeson_mult_status.txt
V=nChargedTracks
YEARS=(PbPb23 PbPb24)
say() { echo "$(date +%m-%d_%H:%M) $*" >> $ST; }

chain() {
  local T=$1 P MASS
  case $T in
    ntKp)    P=Bp; MASS="m_{J/#psi K^{+}} [GeV/c^{2}]" ;;
    ntphi)   P=Bs; MASS="m_{J/#psi K^{+} K^{-}} [GeV/c^{2}]" ;;
    ntKstar) P=B0; MASS="m_{J/#psi #pi^{+} K^{-}} [GeV/c^{2}]" ;;
  esac

  # 1. combined fit of PbPb23 + PbPb24
  say "$T fit start"
  cd $A/fitER/combinedANA
  bash doCombinedRoofit.sh $T $V > ../logs/combined_PbPb2324_${T}_${V}.log 2>&1 || { say "$T fit FAIL"; return 1; }
  say "$T fit OK"

  # 2. validation of every multiplicity bin of each year (the binned call of run_DataSIGNAL_VS_MC.sh; the nominal and
  #    the Bpt/CentBin bins are already validated)
  cd $A/plotER/Validation
  local VL=$A/plotER/Validation/logs/Bmeson_mult_${T}.log
  : > $VL
  for Y in "${YEARS[@]}"; do
    local M=$A/fitER/ROOTfiles/$Y/fitResults_${T}_${V}_${Y}.root
    local N=$(python3 -c "import ROOT; f = ROOT.TFile.Open('$M'); print(f.Get('analysisVarBins').GetNbinsX())" | tail -1)
    for B in $(seq 1 $N); do
      echo "$(date +%H:%M:%S) $Y bin $B/$N" >> $VL
      root -l -b -q "DataSIGNAL_VS_MC.C(\"$M\",$B,\"$T\",\"$T\",\"$MASS\",\"WEIGHTS/${T}_${Y}_${P}_weight.root\",\"\",\"$P\",\"$Y\",0,\"\",\"\",\"\",1,\"\",\"\",\"\",\"\",0)" >> $VL 2>&1 \
        || { say "$T validation $Y bin $B FAIL"; return 1; }
    done
  done
  say "$T validation OK"

  # 3. effER of each year, the years in parallel
  cd $A/effER
  mkdir -p logs/Bmeson
  for Y in "${YEARS[@]}"; do
    (
      L=logs/Bmeson/${T}_${Y}_${V}.log; : > $L
      run() { echo "$(date +%H:%M:%S) $1" >> $L; root -l -b -q "$1" >> $L 2>&1 || { say "$T effER $Y FAIL: $1"; exit 1; }; }
      C="\"$T\",\"$Y\""
      for R in '"sPlot","0D","raw"' '"sPlot","1D","raw"' '"sPlot","2D","raw"' '"mWindow","2D","raw"' '"sideband","2D","raw"' '"sPlot","2D","Prediction"'; do
        run "accXeff_READ.C($C,\"$V\",$R)"
      done
      run "accXeff_COMPARISONS.C($C,\"$V\",{{\"2D\",\"raw\",\"sPlot\"},{\"2D\",\"raw\",\"mWindow\"},{\"2D\",\"raw\",\"sideband\"}},\"METHODS_comparison\",true)"
      run "accXeff_COMPARISONS.C($C,\"$V\",{{\"2D\",\"raw\",\"sPlot\"},{\"2D\",\"Prediction\",\"sPlot\"}},\"DATA_MC_AGREEMENT_reweight_comparison\",true)"
      run "Closure_methods.C($C,\"$V\")"
      say "$T effER $Y (inclusive maps) OK"
      bash centMultBinned/run_centMultBinned.sh $T $Y $V > /dev/null 2>&1 && say "$T effER $Y (binned maps) OK" || say "$T effER $Y (binned maps) FAIL"
    ) &
  done
  wait
  local Y3="{\"PbPb23\",\"PbPb24\"}"
  root -l -b -q "accXeff_YEARS.C(\"$T\",\"$V\",$Y3)" >> logs/Bmeson/${T}_YEARS_${V}.log 2>&1 || say "$T effER YEARS FAIL"
  root -l -b -q "accXeff_YEARS.C(\"$T\",\"$V\",$Y3,\"binned\")" >> logs/Bmeson/${T}_YEARS_${V}.log 2>&1 || say "$T effER YEARS binned FAIL"
  say "$T DONE"
}

: > $ST
say "start"
for T in ntKp ntphi ntKstar; do chain $T & done
wait
grep -q "FAIL" $ST && { say "STOP before resultER"; exit 1; }

# 4. resultER: Bs/B+ and B0/B+ versus multiplicity, inclusive maps (nominal) and per-bin maps (check)
cd $A/resultER/Bmesons
root -l -b -q "Bmeson_Ratios.C({\"PbPb23\",\"PbPb24\"},\"$V\")" > $A/resultER/logs/Bmeson_ratios_${V}.log 2>&1 && say "ratios OK" || say "ratios FAIL"
root -l -b -q "Bmeson_Ratios.C({\"PbPb23\",\"PbPb24\"},\"$V\",\"binned\")" > $A/resultER/logs/Bmeson_ratios_${V}_binned.log 2>&1 && say "ratios binned OK" || say "ratios binned FAIL"
say "ALL DONE"
