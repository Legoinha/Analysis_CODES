#!/bin/bash
# PbPb26 X(3872) + psi(2S), prompt + nonprompt: REDO psi(2S) only (2026-12-10: inf event weights fixed): flatten the single 2026 private production (all pThat bins with gen
# candidate pT > 9.5 GeV), then the event weights (X3872, PSI2S) and the MC year comparisons. 2026-12-09
# MUST run with CMSSW_14_1_8 ROOT 6.30: lxplus9 system ROOT 6.40 gives nGen=0 (TChain offsets) and breaks the post steps.
#   tmux new -d -s flat26 "cmssw-el8 --command-to-run bash $0 > logs/run_PbPb26_merged.out 2>&1"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/home-h/hmarques/X3872/CMSSW_14_1_8/src && eval $(scramv1 runtime -sh)
F=/eos/home-h/hmarques/Analysis_CODES/flatER; B=/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872
cd $F; export FLAT_FILELIST_DIR=/tmp/hmarques/claude-146833/s/745220039575/scratchpad/flatlists   # 2026-12-10: lxplus926 FUSE showed filelists/MC empty (files fine on EOS)
echo "== flatten $(date), ROOT $(root-config --version) on $(hostname)"
for c in "_PSI2S ''" "_PSI2S _nonPrompt"; do
  set -- $c; p=$1; np=${2//\'/}
  ( nice -n 10 bash run_flat.sh PbPb26 MC ntmix $p "$np" _private > logs/flat_PbPb26${p}${np}_merged.log 2>&1; echo "flat PbPb26${p}${np} exit $? $(date)" ) &
done
wait
echo "== event weights + comparisons $(date)"
for p in PSI2S; do
  ( root -l -b -q "EventWeights.C(\"ntmix_$p\",\"PbPb26\",\"$B/PbPb26/flat_ntmix_PbPb26_DATA.root\",\"$B/PbPb26/flat_ntmix_PbPb26_MC_${p}_private.root\")" > logs/eventWeights_ntmix_${p}_PbPb26.log 2>&1; echo "eventWeights $p exit $?" ) &
done
( cd .. && root -l -b -q 'flatER/ComparePbPbMCYears.C()' > flatER/logs/ComparePbPbMCYears.log 2>&1; echo "ComparePbPbMCYears exit $?" ) &
wait
echo "== done $(date)"
