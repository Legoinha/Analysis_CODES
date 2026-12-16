#!/usr/bin/env bash
# every event-weights file of flatER/weights/, with the inputs it records (jobs.txt: TREE SYSTEM DATA MC)
cd /eos/home-h/hmarques/Analysis_CODES/flatER
xargs -P 8 -L 1 bash -c 'root -l -b -q "EventWeights.C(\"$0\",\"$1\",\"$2\",\"$3\")" > logs/eventWeights/$0_$1.log 2>&1 && echo "OK   $0 $1" || echo "FAIL $0 $1"' < logs/eventWeights/jobs.txt > logs/eventWeights/status.txt
echo ALLDONE >> logs/eventWeights/status.txt
