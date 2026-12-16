#!/bin/bash
# ppRef 2024 X(3872) + psi(2S), prompt + nonprompt: flatten the first private production + _enlarged (gen candidate
# pT > 5 GeV; lists *_enlarged_private.txt, CSV rows with gen_pt_min 5) into one file each, then the ppRef event
# weights (pThat X mult) for the four samples. 2026-12-13
# MUST run with CMSSW_14_1_8 ROOT 6.30 (lxplus9 system ROOT 6.40 breaks the TChain offsets).
#   tmux new -d -s flatpp "cmssw-el8 --command-to-run bash $0 > logs/run_ppRef_merged.out 2>&1"
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/home-h/hmarques/X3872/CMSSW_14_1_8/src && eval $(scramv1 runtime -sh)
F=/eos/home-h/hmarques/Analysis_CODES/flatER; B=/eos/user/h/hmarques/RUN3_Data_MC_sharing/X3872/ppRef24
cd $F
echo "== flatten $(date), ROOT $(root-config --version) on $(hostname)"
for c in "_X3872 ''" "_X3872 _nonPrompt" "_PSI2S ''" "_PSI2S _nonPrompt"; do
  set -- $c; p=$1; np=${2//\'/}
  ( nice -n 10 bash run_flat.sh ppRef MC ntmix $p "$np" _private > logs/flat_ppRef${p}${np}_merged.log 2>&1; echo "flat ppRef${p}${np} exit $? $(date)" ) &
done
wait
echo "== event weights $(date)"
for c in "X3872 ''" "X3872 _nonPrompt" "PSI2S ''" "PSI2S _nonPrompt"; do
  set -- $c; p=$1; np=${2//\'/}
  ( nice -n 10 root -l -b -q "EventWeights.C(\"ntmix_$p\",\"ppRef$np\",\"$B/flat_ntmix_ppRef_DATA.root\",\"$B/flat_ntmix_ppRef_MC_${p}${np}_private.root\")" > logs/eventWeights_ntmix_${p}_ppRef${np}.log 2>&1; echo "eventWeights ${p}${np} exit $?" ) &
done
wait
echo "== done $(date)"
