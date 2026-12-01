# [Claude-authored] Settings shared by the Iridis scripts. Override any of them in the environment before calling
# submit.sh / setup.sh / status.sh, e.g.  MAXRUN_N24=8 Tools/Iridis/submit.sh n24
: "${WORK:=/scratch/$USER/lorenzpn}"          # cache, outputs, logs and status markers
: "${PACLETS:=$HOME/paclets}"                 # KerrGeodesics-*/ and SpinWeightedSpheroidalHarmonics-*/ copied from the laptop
: "${MATH_MODULE:=mathematica}"               # module that provides the Wolfram kernel ("none" to skip module load)
: "${PARTITION:=batch}"
: "${ACCOUNT:=}"                              # Slurm account, if Iridis asks for one
: "${MAXRUN_N20:=20}"                          # tasks of each array running at once: their sum is the number of
: "${MAXRUN_N24:=26}"                          # Mathematica kernels (licences) in use at the same time (limit 64)
: "${MAXRUN_KAPPA:=2}"
: "${MAXRUN_H5PN:=64}"                         # the later 5PN h_ab inputs, run on their own
: "${MAXRUN_FILL:=16}"                         # 20 + 26 + 2 + 16 = 64
DEPS=$(ls -d "$PACLETS"/KerrGeodesics* "$PACLETS"/SpinWeightedSpheroidalHarmonics* 2>/dev/null | paste -sd: -)
export WORK PACLETS MATH_MODULE PARTITION ACCOUNT DEPS

load_wolfram() {
  if [ "$MATH_MODULE" != "none" ] && command -v module >/dev/null 2>&1; then
    module load "$MATH_MODULE" || echo "module load $MATH_MODULE failed" >&2
  fi
  # the plain batch kernel first: wolframscript may want a separate activation on clusters
  if [ -n "${WOLFRAM_CMD:-}" ]; then :
  elif command -v wolfram >/dev/null 2>&1; then WOLFRAM_CMD="wolfram -script"
  elif command -v math >/dev/null 2>&1; then WOLFRAM_CMD="math -script"
  elif command -v WolframKernel >/dev/null 2>&1; then WOLFRAM_CMD="WolframKernel -script"
  elif command -v wolframscript >/dev/null 2>&1; then WOLFRAM_CMD="wolframscript -file"
  else echo "no Wolfram kernel found (module $MATH_MODULE)" >&2; return 1; fi
  export WOLFRAM_CMD
}

# line $1 (1-based) of task file $2, comments and blank lines skipped
task_line() { grep -v -E '^[[:space:]]*(#|$)' "$2" | sed -n "${1}p"; }
task_count() { grep -c -v -E '^[[:space:]]*(#|$)' "$1"; }
task_tag() {
  set -- $1
  case "$1" in
    amp) echo "amp_s$2_l$3_m$4_x$5${6:+_$6}" ;;
    kappa) echo "kappa_l$2_m$3_P$4" ;;
  esac
}
