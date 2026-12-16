#!/bin/bash
# PbPb24 psi(2S) prompt/nonprompt: flatten the first private production + _enlarged (main + recovery + recovery2;
# lists *_enlarged_private.txt, CSV rows with gen_pt_min 9.5) into one file each, then the psi(2S) event weights and
# the MC comparisons. Remaining 2024 psi(2S) Bfinder jobs were killed 2026-12-11 ~07:20. 2026-12-11
# MUST run with CMSSW_14_1_8 ROOT 6.30 (lxplus9 system ROOT 6.40 breaks the TChain offsets).
#   tmux new -d -s flat24 "cmssw-el8 --command-to-run bash $0 > logs/run_PbPb24_PSI2S_merged.out 2>&1"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/home-h/hmarques/X3872/CMSSW_14_1_8/src && eval $(scramv1 runtime -sh)
F=/eos/home-h/hmarques/Analysis_CODES/flatER; B=/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872
cd $F
echo "== flatten $(date), ROOT $(root-config --version) on $(hostname)"
for np in "" "_nonPrompt"; do
  ( nice -n 10 bash run_flat.sh PbPb24 MC ntmix _PSI2S "$np" _private > logs/flat_PbPb24_PSI2S${np}_merged.log 2>&1; echo "flat PbPb24_PSI2S${np} exit $? $(date)" ) &
done
wait
echo "== event weights + comparisons $(date)"
( nice -n 10 root -l -b -q "EventWeights.C(\"ntmix_PSI2S\",\"PbPb24\",\"$B/PbPb24/flat_ntmix_PbPb24_DATA.root\",\"$B/PbPb24/flat_ntmix_PbPb24_MC_PSI2S_private.root\")" > logs/eventWeights_ntmix_PSI2S_PbPb24.log 2>&1; echo "eventWeights PSI2S exit $?" ) &
( cd .. && nice -n 10 taskset -c 0-3 root -l -b -q 'flatER/ComparePbPbMCYears.C()' > flatER/logs/ComparePbPbMCYears.log 2>&1; echo "ComparePbPbMCYears exit $?" ) &
wait
echo "== done $(date)"
