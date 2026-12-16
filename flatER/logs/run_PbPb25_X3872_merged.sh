#!/bin/bash
# PbPb25 prompt X(3872): flatten first private production + _enlarged (main+recovery) into one file, then refresh
# the event weights and the MC year comparisons (in parallel). 2026-12-01
set -e
F=/eos/home-h/hmarques/Analysis_CODES/flatER; B=/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872
cd $F
echo "== flatten $(date)"
bash run_flat.sh PbPb25 MC ntmix _X3872 "" _private
echo "== event weights + comparisons $(date)"
( root -l -b -q "EventWeights.C(\"ntmix_X3872\",\"PbPb25\",\"$B/PbPb25/flat_ntmix_PbPb25_DATA.root\",\"$B/PbPb25/flat_ntmix_PbPb25_MC_X3872_private.root\")" > logs/eventWeights_ntmix_X3872_PbPb25.log 2>&1; echo "eventWeights exit $?" ) &
( cd .. && root -l -b -q 'flatER/ComparePbPbMCYears.C()' > flatER/logs/ComparePbPbMCYears.log 2>&1; echo "ComparePbPbMCYears exit $?" ) &
wait
echo "== done $(date)"
