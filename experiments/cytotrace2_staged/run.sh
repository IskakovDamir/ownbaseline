#!/bin/bash
# run.sh: one stage of PREREG_cytotrace2_staged.md. The log stays on the internal disk, a copy goes to the data disk.
#
#   experiments/cytotrace2_staged/run.sh dry        first 1,500 cells, random labels, made-up score; no lock, no real stage
#   experiments/cytotrace2_staged/run.sh blind      after plan and code are committed; writes blind_manifest.json
#   experiments/cytotrace2_staged/run.sh analyse    after blind_manifest.json is committed
#
# Further options go to the script: run.sh blind --series GSE169210. PROCS sets the chunks scored at a time (blind,
# default 1, about 7 GB each) or the workers (analyse 4, dry 2). blind and analyse wait for the machine's heavy slot;
# NO_SLOT=1 skips it. A stopped stage goes on where it was when the same line is run again.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
here=experiments/cytotrace2_staged
stage=${1:?dry, blind or analyse}; shift
slot=(); arg=$stage; procs=${PROCS:-4}
case $stage in
  dry) arg=--dry-run; procs=${PROCS:-2} ;;
  blind) procs=${PROCS:-1} ;;
  analyse) ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
[ "$stage" != dry ] && [ -x ~/dev/.heavy/heavy.sh ] && [ -z "${NO_SLOT:-}" ] && slot=(~/dev/.heavy/heavy.sh "ownbaseline-cytotrace2_staged" --)
mkdir -p "$here/results"
log=$here/results/$stage.stdout
far=/Volumes/Transcend/research-sprint-2026-12/ownbaseline/logs
{ echo "== $(date '+%Y-%m-%d %H:%M:%S') $stage, commit $(git rev-parse --short HEAD), $procs at a time"
  caffeinate -i ${slot[@]+"${slot[@]}"} python3 -u "$here/cytotrace2_staged.py" "$arg" --procs "$procs" "$@"
  code=$?; echo "== $(date '+%Y-%m-%d %H:%M:%S') exit $code"; exit $code
} 2>&1 | tee -a "$log"
code=$?
[ -d "$far" ] && cp "$log" "$far/cytotrace2_staged_$stage.log"
exit $code
