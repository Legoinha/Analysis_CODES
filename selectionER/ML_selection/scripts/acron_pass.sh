#!/bin/bash
# One feature_study.py pass from acron, CERN's cron (each call on a fresh lxplus login with its own Kerberos
# credentials), in place of a `feature_study.py run` loop that needs a login kept open:
#
#   acrontab -e
#   */15 * * * * lxplus.cern.ch /eos/user/h/hmarques/Analysis_CODES/selectionER/ML_selection/scripts/acron_pass.sh <log> <advance arguments>
#
# e.g. <log> = .../feature_study/ntmix/run_binned_pbpb23.log, <advance arguments> = --tree ntmix --year ... --ml-pt-bins 10,20,50.
# Passes never overlap: a pass still running (its lock folder <log>.lock, on EOS so every node sees it) makes the
# next one skip; a lock older than 3 h is a pass that died, and is taken over.
LOG=$1
shift
LOCK=$LOG.lock
if ! mkdir "$LOCK" 2>/dev/null; then
    [ $(( $(date +%s) - $(stat -c %Y "$LOCK") )) -lt 10800 ] && exit 0
    touch "$LOCK"
fi
trap 'rmdir "$LOCK"' EXIT
source /cvmfs/sft.cern.ch/lcg/views/LCG_109/x86_64-el9-gcc13-opt/setup.sh >/dev/null 2>&1
cd "$(dirname "$0")"
echo "=== pass $(date -u +%FT%TZ) on $(hostname)" >> "$LOG"
PYTHONUNBUFFERED=1 ./feature_study.py advance "$@" 2>&1 | grep -v Fontconfig >> "$LOG"
