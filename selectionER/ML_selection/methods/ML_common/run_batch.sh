#!/bin/bash
# Launcher of every ML job: the LCG view with Qiskit from the venv QML_VENV ahead of it (its stevedore, which the Qiskit
# transpiler needs, replaces the view's), and the inputs read through XRootD.
# Usage: ./run_batch.sh <script>.py <arguments>

# Source before enabling errexit: the LCG setup runs `gnuplot --version | cut`, which fails on nodes without libreadline.so.8.
source "${LCG_VIEW:-/cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt}/setup.sh"
set -eo pipefail
QML_VENV=${QML_VENV:-/eos/user/h/hmarques/venvs/qml_lcg109}
export PYTHONPATH="${QML_VENV}/lib/python3.13/site-packages:${PYTHONPATH}"
export ML_USE_XROOTD=${ML_USE_XROOTD:-1} OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
# glibc raises its mmap threshold after every freed large block: the statevectors of a circuit then come from a heap fragmented
# by the small autograd nodes and are never returned. A fixed threshold keeps them mmapped.
export MALLOC_MMAP_THRESHOLD_=${MALLOC_MMAP_THRESHOLD_:-65536}

# A job of study.py gets its file of the scan folder next to the scripts.
for file in journal.log summary.json; do
  if [[ -f $file ]]; then mkdir -p scan; mv $file scan/; fi
done

exec python "$@"
