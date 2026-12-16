#!/bin/bash
# PbPb24 X(3872) prompt + nonprompt: flatten first private production + _enlarged (orig+recovery+recovery2) into one
# file each, then refresh the event weights and the MC year comparisons. 2026-12-04
# MUST run with CMSSW_14_1_8 ROOT 6.30: lxplus9 system ROOT 6.40 gives nGen=0 (TChain offsets) and breaks the post steps.
#   tmux new -d -s flat24 "cmssw-el8 --command-to-run bash $0 > logs/run_PbPb24_X3872_merged.out 2>&1"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/home-h/hmarques/X3872/CMSSW_14_1_8/src && eval $(scramv1 runtime -sh)
F=/eos/home-h/hmarques/Analysis_CODES/flatER; B=/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872
cd $F
echo "== flatten $(date), ROOT $(root-config --version) on $(hostname)"
( bash run_flat.sh PbPb24 MC ntmix _X3872 "" _private > logs/flat_PbPb24_X3872_merged.log 2>&1; echo "prompt flat exit $? $(date)" ) &
( bash run_flat.sh PbPb24 MC ntmix _X3872 _nonPrompt _private > logs/flat_PbPb24_X3872_nonPrompt_merged.log 2>&1; echo "nonprompt flat exit $? $(date)" ) &
wait
echo "== event weights + comparisons $(date)"
( root -l -b -q "EventWeights.C(\"ntmix_X3872\",\"PbPb24\",\"$B/PbPb24/flat_ntmix_PbPb24_DATA.root\",\"$B/PbPb24/flat_ntmix_PbPb24_MC_X3872_private.root\")" > logs/eventWeights_ntmix_X3872_PbPb24.log 2>&1; echo "eventWeights exit $?" ) &
( cd .. && root -l -b -q 'flatER/ComparePbPbMCYears.C()' > flatER/logs/ComparePbPbMCYears.log 2>&1; echo "ComparePbPbMCYears exit $?" ) &
wait
echo "== done $(date)"
