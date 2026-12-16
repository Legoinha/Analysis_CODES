# The inputs of every fit, sourced by doRoofit.sh (one system) and combinedANA/doCombinedRoofit.sh (the PbPb years
# together): the same structure for every tree and system.
#
# read_record TREE SYSTEM sets, from the Punzi record of the tree in the system (selectionER/optimalCUT_X_punzi.C,
# selectionER/optimalCUT/<record tree>/<case>/<tag>/punzi_summary.root):
#   RECORD     the record
#   DATA, MC   its scored DATA and MC files (metadata data_file, mc_file), wherever they are
#   CUT        the selection: the pre-cut and pT range of the inclusive bin, with the working point of each pT bin of the
#              scan in that bin, "preCut && ((pT bin 1 && Prediction > WP1) || (pT bin 2 && Prediction > WP2) || ...)"
# The pT bins of the scan only set where the working point changes; the bins of the fits are defined here, apart.
# The record of each tree:
#   B mesons     optimalCUT/<tree>/<system>/xgb_external (the external XGBoost samples)
#   X(3872)      optimalCUT/ntmix/<system>_<phase space>/nn_auc, phase space pt7p5y24 (ppRef) or pt10y24_q20 (PbPb);
#   psi(2S)      the X(3872) record: the same DATA and selection, its MC next to the X(3872) one (_PSI2S for _X3872)
#   PbPb1826     PbPb 2018 + Run 3 merged: the psi(2S)-trained qsvm record of PbPb1826_15pt_y24_10chi2P_Q015_psi2s, whose
#                selection both trees take, the X(3872) with the X(3872) MC next to the psi(2S) one
#   <system>_nonPrompt  the record of <system>, the non-prompt MC next to the prompt one (_NONPROMPT) and the displaced
#                requirement BLxy*(Bmass/Bpt) > 0.015 added to the selection
# fit_bins TREE SYSTEM sets the bins of the fits, defined here and nowhere else (from the fit on, they are metadata:
# analysisVarBins, which validation and Acc x Eff read): FULL_BINS the pT range of the inclusive fit, PT_BINS the bins of
# the pT fit, MULT_BINS the bins of the multiplicity fit (nChargedTracks, the efficiency-corrected multiplicity: ppRef, and
# PbPb23/24 only, the PbPb years with a tracking-efficiency table; in PbPb25/26 nChargedTracks == nChargedTracks_UNCORR);
# CENT_BINS the bins of the centrality fit (PbPb).
# mc_weight SYSTEM VAR prints the MC weight of a fit (flatER/EventWeight.h): PbPb pThatXncoll; PbPb1826 pThatreweight (the
# merged files carry it normalized by luminosity and hold no ntEvent tree, so no Ncoll weights);
# ppRef pThatreweight,
# pThatXmult for the multiplicity fit.

SELECTIONER="/eos/user/h/hmarques/Analysis_CODES/selectionER"
CENT_BINS="0,10,20,30,40,50"     # CentBin in %

read_record() {
  local tree=$1 system=$2
  local base=${system%_nonPrompt}
  case "$tree" in
    ntKp|ntphi|ntKstar)
      RECORD="${SELECTIONER}/optimalCUT/${tree}/${base}/xgb_external/punzi_summary.root" ;;
    ntmix_X3872|ntmix_PSI2S)
      case "$base" in
        ppRef)    RECORD="${SELECTIONER}/optimalCUT/ntmix/ppRef_pt7p5y24/nn_auc/punzi_summary.root" ;;
        PbPb1826) RECORD="${SELECTIONER}/optimalCUT/ntmix/PbPb1826_15pt_y24_10chi2P_Q015_psi2s/qsvm_punzi/punzi_summary.root" ;;
        *)        RECORD="${SELECTIONER}/optimalCUT/ntmix/${base}_pt10y24_q20/nn_auc/punzi_summary.root" ;;
      esac ;;
  esac
  local lines
  mapfile -t lines < <(python3 -c "
import sys, ROOT
f = ROOT.TFile.Open(sys.argv[1])
rows = [(str(e.preCut), str(e.binCut), e.ptLow, e.ptHigh, e.workingPoint, bool(e.inclusive)) for e in f.Get('punziResults')]
inclusive = [r for r in rows if r[5]][0]
bins = sorted([r for r in rows if not r[5]], key=lambda r: r[2])
print(f.Get('metadata/data_file').GetString())
print(f.Get('metadata/mc_file').GetString())
print('(%s) && (%s)' % (inclusive[0], ' || '.join('((%s) && (Prediction > %g))' % (r[1], r[4]) for r in bins)))
" "$RECORD" | tail -3)
  DATA=${lines[0]}
  MC=${lines[1]/%_PSI2S.root/_X3872.root}
  MC=${MC/%_X3872.root/_${tree#ntmix_}.root}
  CUT=${lines[2]}
  if [[ "$system" == *_nonPrompt ]]; then
    MC=${MC/%.root/_NONPROMPT.root}
    CUT="(${CUT}) && (BLxy*(Bmass/Bpt) > 0.015)"
  fi
}

fit_bins() {
  local tree=$1 system=$2
  case "$tree" in
    ntKp|ntphi|ntKstar) FULL_BINS="7.5,50"; PT_BINS="7.5,12.5,17.5,22.5,50" ;;
    ntmix_X3872|ntmix_PSI2S)
      case "${system%_nonPrompt}" in
        ppRef)    FULL_BINS="7.5,50"; PT_BINS="7.5,10,15,25,50" ;;
        *)        FULL_BINS="15,50"; PT_BINS="15,25,50" ;;
      esac ;;
  esac
  case "$system" in
    PbPb*) MULT_BINS="1000,2000,3000,4000,5000,6000" ;;
    *)     MULT_BINS="0,20,30,50,100" ;;
  esac
}

mc_weight() {
  local system=$1 var=$2
  if [[ "$system" == PbPb1826* ]]; then echo "pThatreweight"
  elif [[ "$system" == PbPb* ]]; then echo "pThatXncoll"
  elif [[ "$var" == "nChargedTracks" ]]; then echo "pThatXmult"
  else echo "pThatreweight"
  fi
}
