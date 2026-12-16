#!/bin/bash
# REDO prompt only (2026-12-13: first run died at 48% on lxplus953); PbPb23 psi(2S): flatten the first private production + _enlarged (main + recovery;
# lists *_enlarged_private.txt, CSV rows with gen_pt_min 9.5) into one file each, then the psi(2S) event weights and
# the MC comparisons. Remaining 2024 psi(2S) Bfinder jobs were killed 2026-12-12 (all ended). 2026-12-11
# MUST run with CMSSW_14_1_8 ROOT 6.30 (lxplus9 system ROOT 6.40 breaks the TChain offsets).
#   tmux new -d -s flat23 "cmssw-el8 --command-to-run bash $0 > logs/run_PbPb23_PSI2S_merged.out 2>&1"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/home-h/hmarques/X3872/CMSSW_14_1_8/src && eval $(scramv1 runtime -sh)
F=/eos/home-h/hmarques/Analysis_CODES/flatER; B=/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872
cd $F
echo "== flatten $(date), ROOT $(root-config --version) on $(hostname)"
for np in ""; do
  ( nice -n 10 bash run_flat.sh PbPb23 MC ntmix _PSI2S "$np" _private > logs/flat_PbPb23_PSI2S${np}_merged.log 2>&1; echo "flat PbPb23_PSI2S${np} exit $? $(date)" ) &
done
wait
echo "== event weights + comparisons $(date)"
( nice -n 10 root -l -b -q "EventWeights.C(\"ntmix_PSI2S\",\"PbPb23\",\"$B/PbPb23/flat_ntmix_PbPb23_DATA.root\",\"$B/PbPb23/flat_ntmix_PbPb23_MC_PSI2S_private.root\")" > logs/eventWeights_ntmix_PSI2S_PbPb23.log 2>&1; echo "eventWeights PSI2S exit $?" ) &
( cd .. && nice -n 10 taskset -c 0-3 root -l -b -q 'flatER/ComparePbPbMCYears.C()' > flatER/logs/ComparePbPbMCYears.log 2>&1; echo "ComparePbPbMCYears exit $?" ) &
wait
echo "== done $(date)"
