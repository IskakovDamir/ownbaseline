#!/bin/bash
# run.sh: one stage of PREREG_equal_depth_scores_2.md. The log stays on the internal disk, a copy goes to the data disk.
#
#   experiments/equal_depth_scores_2/run.sh dry       first 1,500 cells, random labels, about 5 min; no lock, no real stage
#   experiments/equal_depth_scores_2/run.sh blind     ORIGINS in minutes, then two StemFinder runs of about 25 min and 7 GB each
#   experiments/equal_depth_scores_2/run.sh analyse   after both blind manifests, this one and equal_depth_controls', are committed
#
# PROCS sets the workers (default 4, dry 2). blind and analyse wait for the machine's heavy slot; NO_SLOT=1 skips it.
# After a stop run the same line again: finished files are kept, a stopped StemFinder run starts over.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
here=experiments/equal_depth_scores_2
stage=${1:?dry, blind or analyse}
slot=(); arg=$stage; procs=${PROCS:-4}
case $stage in
  dry) arg=--dry-run; procs=${PROCS:-2} ;;
  blind|analyse) [ -x ~/dev/.heavy/heavy.sh ] && [ -z "${NO_SLOT:-}" ] && slot=(~/dev/.heavy/heavy.sh "ownbaseline-equal_depth_scores_2" --) ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
mkdir -p "$here/results"
log=$here/results/$stage.stdout
far=/Volumes/Transcend/research-sprint-2026-12/ownbaseline/logs
{ echo "== $(date '+%Y-%m-%d %H:%M:%S') $stage, commit $(git rev-parse --short HEAD), $procs workers"
  caffeinate -i ${slot[@]+"${slot[@]}"} python3 -u "$here/equal_depth_scores_2.py" "$arg" --procs "$procs"
  code=$?; echo "== $(date '+%Y-%m-%d %H:%M:%S') exit $code"; exit $code
} 2>&1 | tee -a "$log"
code=$?
[ -d "$far" ] && cp "$log" "$far/equal_depth_scores_2_$stage.log"
exit $code
