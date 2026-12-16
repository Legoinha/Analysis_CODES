#!/bin/bash
# Batch entry of the experts: python -m experts.<stage> <case> <strategy> <target> <expert>, in the LCG_109 view with
# the Qiskit venv ahead on PYTHONPATH (its stevedore is the one Qiskit's transpiler needs on Python 3.13).
# The view is sourced before "set -e": its setup script returns non-zero on batch nodes.
source /cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh
set -eo pipefail
ML=/eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection
VENV=/eos/user/h/hmarques/venvs/qml_lcg109
export PYTHONPATH=$VENV/lib/python3.13/site-packages:$PYTHONPATH
export MALLOC_MMAP_THRESHOLD_=65536 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
cd $ML
stage=$1
shift
exec python -m experts.$stage "$@"
