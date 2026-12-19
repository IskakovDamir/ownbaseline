#!/bin/bash
# run.sh: one stage of PREREG_floor_all_sets.md. The log stays on the internal disk, a copy goes to the data disk.
#
#   experiments/floor_all_sets/run.sh dry        first 1,500 cells, random labels; no lock, no real stage
#   experiments/floor_all_sets/run.sh blind      after the plan is ratified and committed; writes blind_manifest.json
#   experiments/floor_all_sets/run.sh analyse    after blind_manifest.json is committed
#
# PROCS sets the workers (default 8, dry 2). blind and analyse wait for the machine's heavy slot; NO_SLOT=1 skips it.
# A stopped stage goes on where it was when the same line is run again.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
here=experiments/floor_all_sets
stage=${1:?dry, blind or analyse}
slot=(); arg=$stage; procs=${PROCS:-8}
case $stage in
  dry) arg=--dry-run; procs=${PROCS:-2} ;;
  blind|analyse) [ -x ~/dev/.heavy/heavy.sh ] && [ -z "${NO_SLOT:-}" ] && slot=(~/dev/.heavy/heavy.sh "ownbaseline-floor_all_sets" --) ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
mkdir -p "$here/results"
log=$here/results/$stage.stdout
far=/Volumes/Transcend/research-sprint-2026-12/ownbaseline/logs
{ echo "== $(date '+%Y-%m-%d %H:%M:%S') $stage, commit $(git rev-parse --short HEAD), $procs workers"
  caffeinate -i ${slot[@]+"${slot[@]}"} python3 -u "$here/floor_all_sets.py" "$arg" --procs "$procs"
  code=$?; echo "== $(date '+%Y-%m-%d %H:%M:%S') exit $code"; exit $code
} 2>&1 | tee -a "$log"
code=$?
[ -d "$far" ] && cp "$log" "$far/floor_all_sets_$stage.log"
exit $code
