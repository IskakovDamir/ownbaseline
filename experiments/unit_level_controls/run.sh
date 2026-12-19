#!/bin/bash
# run.sh: one stage of PREREG_unit_level_controls.md. The log stays on the internal disk, a copy goes to the data disk.
#
#   experiments/unit_level_controls/run.sh dry          first 1,500 cells, random labels; no lock, no real stage
#   experiments/unit_level_controls/run.sh analyse      after the plan is ratified and committed
#   experiments/unit_level_controls/run.sh cell-floor   after floor_all_sets has its result, if analyse ran before it
#
# PROCS sets the workers (default 4, dry 2). analyse waits for the machine's heavy slot; NO_SLOT=1 skips it.
# A stopped analyse goes on where it was when the same line is run again. FAR= keeps the copy of the log off the data disk.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
here=experiments/unit_level_controls
stage=${1:?dry, analyse or cell-floor}
slot=(); arg=$stage; procs=${PROCS:-4}
case $stage in
  dry) arg=--dry-run; procs=${PROCS:-2} ;;
  analyse) [ -x ~/dev/.heavy/heavy.sh ] && [ -z "${NO_SLOT:-}" ] && slot=(~/dev/.heavy/heavy.sh "ownbaseline-unit_level_controls" --) ;;
  cell-floor) ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
mkdir -p "$here/results"
log=$here/results/$stage.stdout
far=${FAR-/Volumes/Transcend/research-sprint-2026-12/ownbaseline/logs}
{ echo "== $(date '+%Y-%m-%d %H:%M:%S') $stage, commit $(git rev-parse --short HEAD), $procs workers"
  caffeinate -i ${slot[@]+"${slot[@]}"} python3 -u "$here/unit_level_controls.py" "$arg" --procs "$procs"
  code=$?; echo "== $(date '+%Y-%m-%d %H:%M:%S') exit $code"; exit $code
} 2>&1 | tee -a "$log"
code=$?
[ -d "$far" ] && cp "$log" "$far/unit_level_controls_$stage.log"
exit $code
