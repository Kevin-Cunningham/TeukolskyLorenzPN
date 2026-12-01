#!/bin/bash
# [Claude-authored] Submit the PN sweeps on Iridis. Run from anywhere inside the clone:
#   Tools/Iridis/submit.sh test           one quick 1PN mode, to check the kernel, licence and paclets (~1 min)
#   Tools/Iridis/submit.sh all            the four arrays below
#   Tools/Iridis/submit.sh n20|n24|kappa|fill  one array
# Finished tasks (a .done marker in $WORK/status) are skipped, so resubmitting reruns only what failed or timed out.
set -eu
REPO=$(cd "$(dirname "$0")/../.." && pwd); export REPO
source "$REPO/Tools/Iridis/config.sh"
mkdir -p "$WORK"/{cache,out,logs,status}
acct=${ACCOUNT:+--account=$ACCOUNT}

submit() {   # name taskfile mem time maxrun
  local n; n=$(task_count "$2")
  sbatch --parsable --job-name="pn_$1" --partition="$PARTITION" $acct --array="1-$n%$5" --mem="$3" --time="$4" \
    --output="$WORK/logs/%x_%a_%A.out" --export=ALL,REPO="$REPO" "$REPO/Tools/Iridis/array.sbatch" "$2" \
    | sed "s/^/$1: job /; s/\$/ ($n tasks, at most $5 at once, $3, $4)/"
}

case "${1:-}" in
  test)  submit test  "$REPO/Tools/Iridis/tasks_test.txt"  4G  0:30:00 1 ;;
  n20)   submit n20   "$REPO/Tools/Iridis/tasks_n20.txt"   8G  8:00:00  "$MAXRUN_N20" ;;
  n24)   submit n24   "$REPO/Tools/Iridis/tasks_n24.txt"   16G 48:00:00 "$MAXRUN_N24" ;;
  kappa) submit kappa "$REPO/Tools/Iridis/tasks_kappa.txt" 4G  12:00:00 "$MAXRUN_KAPPA" ;;
  fill)  submit fill  "$REPO/Tools/Iridis/tasks_fill.txt"  8G  4:00:00  "$MAXRUN_FILL" ;;
  h5pn)  submit h5pn  "$REPO/Tools/Iridis/tasks_h5PN.txt"  32G 72:00:00 "$MAXRUN_H5PN" ;;   # not part of "all"
  all)   "$0" n20; "$0" n24; "$0" kappa; "$0" fill ;;
  *) sed -n '2,6p' "$0"; exit 1 ;;
esac
