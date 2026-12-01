#!/bin/bash
# [Claude-authored] Progress of the arrays on Iridis: done / failed / pending per task file, and the jobs in the queue.
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/Tools/Iridis/config.sh"
for f in "$REPO"/Tools/Iridis/tasks_*.txt; do
  n=$(task_count "$f"); d=0; failed=""; pending=""
  for i in $(seq 1 "$n"); do
    t=$(task_tag "$(task_line "$i" "$f")")
    if [ -e "$WORK/status/$t.done" ]; then d=$((d+1))
    elif [ -e "$WORK/status/$t.failed" ]; then failed="$failed $t"
    else pending="$pending $t"; fi
  done
  echo "$(basename "$f" .txt): $d/$n done"
  [ -n "$failed" ] && echo "   failed:$failed"
  [ -n "$pending" ] && echo "   not finished:$pending"
done
squeue -u "$USER" -o "%.18i %.12j %.8T %.10M %.10l %R" 2>/dev/null | grep -E 'JOBID|pn_' || true
echo "failed tasks: the log is $WORK/logs/pn_<array>_<index>_<jobid>.out (index = line in the task file)"
