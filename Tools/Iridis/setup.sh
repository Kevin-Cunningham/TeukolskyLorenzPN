#!/bin/bash
# [Claude-authored] One-time setup on Iridis (login node): working directories on scratch, the radial series already
# computed (Results/LorenzPN/RadialSeriesCache) as the starting cache, and a check of the kernel and the paclets.
set -u
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/Tools/Iridis/config.sh"
mkdir -p "$WORK"/{cache,out,logs,status}
cp -n "$REPO"/Results/LorenzPN/RadialSeriesCache/*.wxf "$WORK/cache/" && echo "cache: $(ls "$WORK/cache" | wc -l) radial series in $WORK/cache"
[ -n "$DEPS" ] && echo "paclets: $DEPS" || echo "MISSING: KerrGeodesics and SpinWeightedSpheroidalHarmonics in $PACLETS (see README)"
if load_wolfram; then
  echo "kernel: $WOLFRAM_CMD ($(command -v ${WOLFRAM_CMD%% *}))"
  echo 'Print["Mathematica ", $Version]' > "$WORK/version.wl"; $WOLFRAM_CMD "$WORK/version.wl"
fi
