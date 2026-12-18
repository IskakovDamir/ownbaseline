#!/bin/bash
# sprint12_queue.sh: stages of the December 2026 plans, one after another, each holding the machine's heavy slot.
#
#   experiments/sprint12_queue.sh floor_all_sets:blind:0.1 floor_all_sets:analyse:8.5 ...
#
# An item is <plan>:<stage>:<hours expected>. After a blind stage the manifest is committed, because the
# analysis refuses to read a label before that. Every job gets a line in the shared log when it starts and
# its outcome when it ends. The queue stops at the first stage that fails; a finished stage is skipped, so
# the same line goes on after a stop.
set -uo pipefail
repo=${QUEUE_REPO:-$(cd "$(dirname "$0")/.." && pwd)}
heavy=${QUEUE_HEAVY-$HOME/dev/.heavy/heavy.sh}
shared=${QUEUE_LOG:-/Volumes/Transcend/research-sprint-2026-12/COMPUTE.md}
cd "$repo" || exit 1

if [ "${1:-}" = --job ]; then                       # runs inside the slot
  plan=$2 stage=$3 hours=$4 t=$(date '+%d %b %H:%M:%S')
  end=$(date -v+"$(awk -v h="$hours" 'BEGIN{printf "%d", h*60}')"M '+%d %b %H:%M')
  [ -w "$shared" ] && echo "| ownbaseline | $plan $stage | $t | $end (estimate) | RUNNING |" >> "$shared"
  NO_SLOT=1 "experiments/$plan/run.sh" "$stage"
  code=$?
  if [ "$code" = 0 ]; then state="DONE $(date '+%H:%M')"; else state="STOPPED $(date '+%H:%M'), exit $code"; fi
  [ -w "$shared" ] && sed -i '' "/^| ownbaseline | $plan $stage | $t |/s/| RUNNING |\$/| $state |/" "$shared"
  exit "$code"
fi

for item in "$@"; do
  IFS=: read -r plan stage hours <<< "$item"
  dir=experiments/$plan
  [ -x "$dir/run.sh" ] && [ -n "${hours:-}" ] || { echo "bad item $item"; exit 2; }
  case $stage in
    blind) done_file=$dir/blind_manifest.json ;;
    analyse) done_file=$dir/results/$plan.json ;;
    *) echo "bad stage in $item"; exit 2 ;;
  esac
  if [ -f "$done_file" ]; then
    echo "$(date '+%H:%M') $plan $stage: $done_file exists, skipped"
  else
    echo "$(date '+%H:%M') $plan $stage: waiting for the slot"
    if [ -n "$heavy" ]; then "$heavy" "ownbaseline-$plan" -- "$repo/experiments/sprint12_queue.sh" --job "$plan" "$stage" "$hours"
    else "$repo/experiments/sprint12_queue.sh" --job "$plan" "$stage" "$hours"; fi || { echo "$(date '+%H:%M') $plan $stage: stopped, the queue ends here"; exit 1; }
    [ -f "$done_file" ] || { echo "$plan $stage ended without $done_file"; exit 1; }
  fi
  if [ "$stage" = blind ] && [ -n "$(git status --porcelain -- "$done_file")" ]; then
    git add -- "$done_file" && git commit -q -m "feat($plan): manifest of the blind stage" -- "$done_file" || { echo "$plan: the manifest was not committed"; exit 1; }
    git push -q 2>/dev/null || echo "$plan: the manifest is committed and not pushed"
  fi
  echo "$(date '+%H:%M') $plan $stage: done"
done
