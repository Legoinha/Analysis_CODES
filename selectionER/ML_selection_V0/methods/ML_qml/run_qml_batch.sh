#!/bin/bash
# EOS-resident launcher of the ML_qml architectures (svm, qsvm, vqc): the LCG view of the NN, with Qiskit from the venv of
# README.md (QML_VENV) ahead of the view (its stevedore, which the Qiskit transpiler needs, replaces the view's).
# Usage: ./run_qml_batch.sh NN_train.py --case ntmix/PbPb25_15pt_y24_1chi2P_Q015 --fom punzi ...
# Override the LCG view with NN_LCG_VIEW, the venv with QML_VENV.

LCG_VIEW=${NN_LCG_VIEW:-/cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt}
QML_VENV=${QML_VENV:-/eos/user/h/hmarques/venvs/qml_lcg109}
# Source before enabling errexit: the LCG setup runs `gnuplot --version | cut`,
# which fails on nodes without libreadline.so.8 and would abort the launcher.
source "${LCG_VIEW}/setup.sh"
set -eo pipefail
source "${QML_VENV}/bin/activate"
export PYTHONPATH="${QML_VENV}/lib/python3.13/site-packages:${PYTHONPATH}"
export ML_USE_XROOTD=${ML_USE_XROOTD:-1}
export NN_BATCH_QUIET=${NN_BATCH_QUIET:-1}
export PYTHONDONTWRITEBYTECODE=1
# glibc raises its mmap threshold after every freed large block: the statevectors of a training circuit (1 MB a gate for
# 1024 candidates, 7 qubits) then come from a heap fragmented by the small autograd nodes and are never returned, 5.5 GB
# instead of 0.6 GB for the largest VQC (2026-12-07). A fixed threshold keeps them mmapped.
export MALLOC_MMAP_THRESHOLD_=${MALLOC_MMAP_THRESHOLD_:-65536}

exec python "$@"
