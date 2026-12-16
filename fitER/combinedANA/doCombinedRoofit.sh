#!/usr/bin/env bash
set -euo pipefail

# Combined (simultaneous) fit of the PbPb years of one tree, roofitCombined.C:
#
#   bash doCombinedRoofit.sh <TREE> <FIT>   TREE: ntmix_X3872 ntmix_PSI2S ntKp ntphi ntKstar
#                                            FIT:  inclusive  inclusive fit: nominalFitModel_<TREE>_<YEAR>.root (validation)
#                                                  Bpt        pT-binned fit: fitResults_/mcFitResults_<TREE>_Bpt_<YEAR>.root
#                                                             (Acc x Eff)
#                                                  CentBin    centrality-binned fit: fitResults_/mcFitResults_
#                                                             <TREE>_CentBin_<YEAR>.root, in the pT range of the inclusive
#                                                             fit (part of the selection)
#                                                  nChargedTracks  multiplicity-binned fit, the same in the efficiency-
#                                                             corrected multiplicity: PbPb23 and PbPb24 only (the years
#                                                             with a tracking-efficiency table)
# The fits write different files: run them in parallel, one tmux window each.
#
# Inputs of every year, as in every fit (../fit_inputs.sh, read_record): from the Punzi record of the tree in the year,
# its scored DATA and MC files, wherever they are, and its selection (the pre-cut and pT range of the inclusive bin, with
# the working point of each pT bin of the scan in that bin). The bins of the fits (fit_bins) and the MC weight (mc_weight:
# pThatXncoll) are defined there too, and recorded in the fit metadata.
# Common to the years: the signal mean and, for ntKp, the partially reconstructed B shape (its yield is per year).
# Products (README.md): every year gets the files of a single-year fit, under the same names, in
# fitER/ROOTfiles/<YEAR>/ (replacing the ones there), which validation, Acc x Eff and resultER read.

TREE="${1:?Missing tree: ntmix_X3872 ntmix_PSI2S ntKp ntphi ntKstar}"
FIT="${2:?Missing fit: inclusive Bpt CentBin nChargedTracks}"

SYST=1                # model variations of the binned fits: systematicFILES/ (resultER)
case "$TREE" in
  ntmix_X3872|ntmix_PSI2S) YEARS=(PbPb23 PbPb24 PbPb25) ;;
  ntKp|ntphi|ntKstar)      YEARS=(PbPb23 PbPb24 PbPb25 PbPb26) ;;
esac
# nChargedTracks is efficiency corrected in PbPb23/24 only (PbPb25/26: nChargedTracks == nChargedTracks_UNCORR)
[[ "$FIT" == "nChargedTracks" ]] && YEARS=(PbPb23 PbPb24)

cd "$(dirname "${BASH_SOURCE[0]}")"
source ../fit_inputs.sh
BUILD_DIR=$(mktemp -d)   # the compiled macro of this run: fits run in parallel without sharing it
trap 'rm -rf "$BUILD_DIR"' EXIT

YEARS_V=""
DATA_V=""
MC_V=""
SELECTIONS_V=""
for YEAR in "${YEARS[@]}"; do
  read_record "$TREE" "$YEAR"
  echo "${TREE} ${YEAR}: ${CUT}"
  echo "  record ${RECORD}"
  echo "  DATA   ${DATA}"
  echo "  MC     ${MC}"
  YEARS_V+="${YEARS_V:+,}\"${YEAR}\""
  DATA_V+="${DATA_V:+,}\"${DATA}\""
  MC_V+="${MC_V:+,}\"${MC}\""
  SELECTIONS_V+="${SELECTIONS_V:+,}\"${CUT}\""
done
fit_bins "$TREE" "${YEARS[0]}"

# void roofitCombined(TString TREE, int FULL, std::vector<TString> YEARS, std::vector<TString> INPUTDATA,
#                     std::vector<TString> INPUTMC, std::vector<TString> SELECTIONS, TString VAR,
#                     std::vector<double> VAR_BINS, int SYST, TString MCWEIGHT)
case "$FIT" in
  inclusive) FULL=1; VAR="Bpt"; BINS=${FULL_BINS}; SYST=0 ;;
  Bpt)       FULL=0; VAR="Bpt"; BINS=${PT_BINS} ;;
  CentBin)   FULL=0; VAR="CentBin"; BINS=${CENT_BINS} ;;
  nChargedTracks) FULL=0; VAR="nChargedTracks"; BINS=${MULT_BINS} ;;
esac

root -l -b -q -e "gSystem->SetBuildDir(\"${BUILD_DIR}\", true)" "roofitCombined.C+(\"${TREE}\", \
                      ${FULL}, \
                      std::vector<TString>{${YEARS_V}}, \
                      std::vector<TString>{${DATA_V}}, \
                      std::vector<TString>{${MC_V}}, \
                      std::vector<TString>{${SELECTIONS_V}}, \
                      \"${VAR}\", \
                      std::vector<double>{${BINS}}, \
                      ${SYST}, \
                      \"$(mc_weight "${YEARS[0]}" "$VAR")\")"
