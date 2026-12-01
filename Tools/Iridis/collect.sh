#!/bin/bash
# [Claude-authored] Run on the laptop, from the clone: copy the Iridis results into the repository.
#   radial series   -> Results/LorenzPN/RadialSeriesCache/  (new files only)
#   amplitude files -> Results/LorenzPN/5PN/ and 5PN_extra3/ (new files only)
#   kappa modes     -> Prototypes/KappaPN_results/
#   logs, status    -> Tools/Iridis/logs/ (not tracked by git)
# Then, to use the new radial series locally:  cp -n Results/LorenzPN/RadialSeriesCache/*.wxf \
#   "$HOME/Library/Wolfram/ApplicationData/Teukolsky/LorenzPN/"   ($LorenzPNCacheDirectory on the laptop)
set -eu
HOST=${IRIDIS:-koc1e25@iridis6.soton.ac.uk}
WORK=${WORK:-/scratch/koc1e25/lorenzpn}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
rsync -av --ignore-existing --include='*.wxf' --exclude='*' "$HOST:$WORK/cache/" "$REPO/Results/LorenzPN/RadialSeriesCache/"
rsync -av --ignore-existing --include='5PN*/' --include='5PN*/*.m' --exclude='*' "$HOST:$WORK/out/" "$REPO/Results/LorenzPN/"
rsync -av --include='*.m' --exclude='*' "$HOST:$WORK/out/kappa/" "$REPO/Prototypes/KappaPN_results/" || true
mkdir -p "$REPO/Tools/Iridis/logs"
rsync -a "$HOST:$WORK/logs/" "$HOST:$WORK/status" "$REPO/Tools/Iridis/logs/"
echo "logs in $REPO/Tools/Iridis/logs; failed tasks: $(ls "$REPO/Tools/Iridis/logs/status" | grep -c failed || true)"
