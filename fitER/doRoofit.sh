#!/usr/bin/env bash
set -euo pipefail

# Single-year fit (roofitB.C) of one tree in one system: the fit of ppRef (and of ppRef_nonPrompt, the B-enriched
# X(3872) and psi(2S)) and the check of one PbPb year on its own (the PbPb years are fitted together by
# combinedANA/doCombinedRoofit.sh, whose per-year files have the same names and replace these).
#
#   bash doRoofit.sh <TREE> <SYSTEM> <FIT>   TREE:   ntmix_X3872 ntmix_PSI2S ntKp ntphi ntKstar
#                                            SYSTEM: ppRef, ppRef_nonPrompt, PbPb23 ... PbPb26
#                                            FIT:    inclusive       nominalFitModel_<TREE>_<SYSTEM>.root (validation)
#                                                    Bpt             fitResults_/mcFitResults_<TREE>_Bpt_<SYSTEM>.root
#                                                                    (Acc x Eff)
#                                                    nChargedTracks  multiplicity-binned fit (ppRef, PbPb23/24)
#                                                    CentBin         centrality-binned fit (PbPb)
# roofitB.C runs interpreted (no shared library): different trees and systems run in parallel; the fits of one tree in
# one system run one after the other (the inclusive and Bpt fits share the graph names of VAR = Bpt).
#
# Inputs and selection: the Punzi record of the tree in the system (fit_inputs.sh, read_record), as in the combined fit.
# Bins: fit_bins; MC weight: mc_weight (fit_inputs.sh). Products: ROOTfiles/<SYSTEM>/, results/<SYSTEM>/ (roofitB.C).

TREE="${1:?Missing tree: ntmix_X3872 ntmix_PSI2S ntKp ntphi ntKstar}"
SYSTEM="${2:?Missing system: ppRef ppRef_nonPrompt PbPb23 PbPb24 PbPb25 PbPb26}"
FIT="${3:?Missing fit: inclusive Bpt nChargedTracks CentBin}"

cd "$(dirname "${BASH_SOURCE[0]}")"
source fit_inputs.sh
read_record "$TREE" "$SYSTEM"
fit_bins "$TREE" "$SYSTEM"
echo "${TREE} ${SYSTEM}: ${CUT}"
echo "  record ${RECORD}"
echo "  DATA   ${DATA}"
echo "  MC     ${MC}"

# void roofitB(TString TREE, int FULL, TString INPUTDATA, TString INPUTMC, TString VAR, TString CUT, TString SYSTEM,
#              std::vector<double> VAR_BINS, TString MCWEIGHT)
case "$FIT" in
  inclusive)      FULL=1; VAR="Bpt"; BINS=${FULL_BINS} ;;
  Bpt)            FULL=0; VAR="Bpt"; BINS=${PT_BINS} ;;
  nChargedTracks) FULL=0; VAR="nChargedTracks"; BINS=${MULT_BINS} ;;
  CentBin)        FULL=0; VAR="CentBin"; BINS=${CENT_BINS} ;;
esac

mkdir -p ROOTfiles/
root -b -q "roofitB.C(\"${TREE}\", \
                      ${FULL}, \
                      \"${DATA}\", \
                      \"${MC}\", \
                      \"${VAR}\", \
                      \"${CUT}\", \
                      \"${SYSTEM}\", \
                      std::vector<double>{${BINS}}, \
                      \"$(mc_weight "$SYSTEM" "$VAR")\")"
