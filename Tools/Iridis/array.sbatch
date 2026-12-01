#!/bin/bash
# [Claude-authored] One task of a job array: line $SLURM_ARRAY_TASK_ID of the task file given as the first argument.
# Submitted by Tools/Iridis/submit.sh, which sets --array, --mem, --time, --output and exports REPO.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --job-name=lorenzpn

set -u
TASKFILE=$1
source "$REPO/Tools/Iridis/config.sh"
line=$(task_line "$SLURM_ARRAY_TASK_ID" "$TASKFILE")
tag=$(task_tag "$line")
mkdir -p "$WORK/status"
echo "task $SLURM_ARRAY_TASK_ID of $TASKFILE: $line  (tag $tag) on $SLURMD_NODENAME, $(date)"
if [ -e "$WORK/status/$tag.done" ]; then echo "already done"; exit 0; fi
rm -f "$WORK/status/$tag.failed"

set -- $line
case "$1" in
  amp) export KIND=amp S=$2 L=$3 M=$4 EXTRA=$5 PN=${6:-5PN} ;;
  kappa) export KIND=kappa L=$2 M=$3 P=$4 CHECK=1 ;;
  *) echo "unknown task kind: $1"; exit 2 ;;
esac
export CACHE="$WORK/cache" OUT="$WORK/out"
load_wolfram || exit 3
echo "kernel: $WOLFRAM_CMD ($(command -v ${WOLFRAM_CMD%% *}))  deps: $DEPS"

# the kernel's temporary files on node-local disk
export TMPDIR=${TMPDIR:-/tmp}
start=$(date +%s)
$WOLFRAM_CMD "$REPO/Tools/Iridis/run_task.wls"
rc=$?
echo "exit code $rc after $(( $(date +%s) - start )) s, $(date)"
command -v sstat >/dev/null && sstat -j "$SLURM_JOB_ID.batch" --format=MaxRSS -n 2>/dev/null | sed 's/^/MaxRSS so far: /'
if [ $rc -eq 0 ]; then touch "$WORK/status/$tag.done"; else echo "$rc" > "$WORK/status/$tag.failed"; fi
exit $rc
