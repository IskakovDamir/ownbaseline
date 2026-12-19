#!/bin/bash
# run.sh: one stage of PREREG_equal_depth_controls.md. The log stays on the internal disk, a copy goes to the data disk.
#
#   experiments/equal_depth_controls/run.sh dry        first 1,500 cells, random labels; no lock, no real stage
#   experiments/equal_depth_controls/run.sh blind      after the plan is ratified and committed; writes blind_manifest.json
#   experiments/equal_depth_controls/run.sh analyse    after blind_manifest.json is committed
#
# PROCS sets the workers (default 8, dry 2, blind 4 because of the memory each one takes). blind and analyse wait for the machine's heavy slot; NO_SLOT=1 skips it.
# A stopped stage goes on where it was when the same line is run again.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
here=experiments/equal_depth_controls
stage=${1:?dry, blind or analyse}
slot=(); arg=$stage; procs=${PROCS:-8}
case $stage in
  dry) arg=--dry-run; procs=${PROCS:-2} ;;
  blind|analyse) [ $stage = blind ] && procs=${PROCS:-4}; [ -x ~/dev/.heavy/heavy.sh ] && [ -z "${NO_SLOT:-}" ] && slot=(~/dev/.heavy/heavy.sh "ownbaseline-equal_depth_controls" --) ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
mkdir -p "$here/results"
log=$here/results/$stage.stdout
far=/Volumes/Transcend/research-sprint-2026-12/ownbaseline/logs
{ echo "== $(date '+%Y-%m-%d %H:%M:%S') $stage, commit $(git rev-parse --short HEAD), $procs workers"
  caffeinate -i ${slot[@]+"${slot[@]}"} python3 -u "$here/equal_depth_controls.py" "$arg" --procs "$procs"
  code=$?; echo "== $(date '+%Y-%m-%d %H:%M:%S') exit $code"; exit $code
} 2>&1 | tee -a "$log"
code=$?
[ -d "$far" ] && cp "$log" "$far/equal_depth_controls_$stage.log"
exit $code
