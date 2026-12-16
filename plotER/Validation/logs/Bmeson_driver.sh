#!/usr/bin/env bash
# B-meson validation, PbPb23-26: nominal (inclusive) + every Bpt and CentBin bin, one job per tree x year.
# Usage: bash logs/Bmeson_driver.sh <tree>   (waits until no combined fit of the tree is running: it rewrites the fit files)
cd /eos/home-h/hmarques/Analysis_CODES/plotER/Validation
t=$1
while pgrep -u hmarques -f "roofitCombined.C\+\(\"$t\"" >/dev/null; do sleep 60; done
for y in PbPb23 PbPb24 PbPb25 PbPb26; do
  bash run_DataSIGNAL_VS_MC.sh $t $y > logs/val_${t}_${y}.log 2>&1 && echo "OK   $t $y" >> logs/Bmeson_status.txt || echo "FAIL $t $y" >> logs/Bmeson_status.txt &
done
wait
echo "ALLDONE $t" >> logs/Bmeson_status.txt
