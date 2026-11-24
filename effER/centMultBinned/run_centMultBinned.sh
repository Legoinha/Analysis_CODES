#!/usr/bin/env bash
set -euo pipefail
# The Acc x Eff chain of effER/ with the maps of the bins of an event variable (README.md), for one tree, year and variable:
#
#   bash run_centMultBinned.sh <TREE> <YEAR> <VAR>        VAR: CentBin (PbPb) or nChargedTracks
#   bash run_centMultBinned.sh ntKp PbPb23 CentBin
#   bash run_centMultBinned.sh ntmix_X3872 ppRef nChargedTracks
#   SKIP_MAPS=1 bash run_centMultBinned.sh ntKp PbPb23 CentBin     (the maps already made: reading, comparisons, closure)
#
# The macros are those of effER/ (accXeff_MAPS_binned.C, then accXeff_READ.C, accXeff_COMPARISONS.C and Closure_methods.C
# with MAPS "binned"/"integrated"); the outputs go to effER/centMultBinned/output/<TREE>/<YEAR>/.
# Needs the binned fit of VAR of the year (fitER/ROOTfiles/<YEAR>/fitResults_ and mcFitResults_<TREE>_<VAR>_<YEAR>.root),
# the validation sPlot of every VAR bin and, for the Prediction maps, the validation weights of the year
# (plotER/Validation/). Log: centMultBinned/logs/<TREE>_<YEAR>_<VAR>.log

TREE="${1:?Missing tree: ntmix_X3872 ntmix_PSI2S ntKp ntphi ntKstar}"
YEAR="${2:?Missing year: ppRef PbPb23 PbPb24 PbPb25 PbPb26}"
VAR="${3:?Missing variable: CentBin nChargedTracks}"

cd "$(dirname "${BASH_SOURCE[0]}")/.."
mkdir -p centMultBinned/logs
LOG="centMultBinned/logs/${TREE}_${YEAR}_${VAR}.log"
: > "$LOG"
run() {
  echo "$(date +%H:%M:%S) $1" | tee -a "$LOG"
  root -l -b -q "$1" >> "$LOG" 2>&1
}
C="\"${TREE}\",\"${YEAR}\",\"${VAR}\""

# 1. maps of every VAR bin and integrated over the bins
if [[ -z "${SKIP_MAPS:-}" ]]; then
  for M in '"0D","raw"' '"1D","raw"' '"2D","raw"' '"2D","Prediction"'; do
    run "accXeff_MAPS_binned.C(${C},${M})"
  done
fi

# 2. reading: as the main chain with the per-bin maps, and the nominal case with the integrated map
for R in '"sPlot","0D","raw","binned"' '"sPlot","1D","raw","binned"' '"sPlot","2D","raw","binned"' \
         '"mWindow","2D","raw","binned"' '"sideband","2D","raw","binned"' '"sPlot","2D","Prediction","binned"' \
         '"sPlot","2D","raw","integrated"'; do
  run "accXeff_READ.C(${C},${R})"
done

# 3. comparisons: methods, data/MC agreement (ML score), VAR dependence (per-bin against integrated maps)
run "accXeff_COMPARISONS.C(${C},{{\"2D\",\"raw\",\"sPlot\",\"binned\"},{\"2D\",\"raw\",\"mWindow\",\"binned\"},{\"2D\",\"raw\",\"sideband\",\"binned\"}},\"METHODS_comparison\",true)"
run "accXeff_COMPARISONS.C(${C},{{\"2D\",\"raw\",\"sPlot\",\"binned\"},{\"2D\",\"Prediction\",\"sPlot\",\"binned\"}},\"DATA_MC_AGREEMENT_reweight_comparison\",true)"
run "accXeff_COMPARISONS.C(${C},{{\"2D\",\"raw\",\"sPlot\",\"binned\"},{\"2D\",\"raw\",\"sPlot\",\"integrated\"}},\"VARBIN_DEPENDENCE_comparison\",true)"

# 4. MC closure with the per-bin maps
run "Closure_methods.C(${C},\"binned\")"

echo "$(date +%H:%M:%S) done ${TREE} ${YEAR} ${VAR}" | tee -a "$LOG"
grep -wE "Error|error:|runtime_error|nan|inf" "$LOG" | grep -v "Info in\|Required argument not present" | head -5 || true   # the xrootd "Required argument not present" of the EOS fit files is harmless (main chain too)
