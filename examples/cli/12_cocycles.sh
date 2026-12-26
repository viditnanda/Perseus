#!/bin/sh
# Representative cocycles: a cocycle for every bar, integer-valued over Q. As text, as JSON, or in <prefix>_cocycles.json.
#   sh examples/cli/12_cocycles.sh
PERSEUS=${PERSEUS:-perseus}
DATA="$(dirname "$0")/../data"

echo "== the edges [i j] crossing a cut of the long loop of 100 noisy points on a circle"
"$PERSEUS" points "$DATA/circle.txt" --maxdim 1 --cocycles --cycle-min-length 0.5 | sed -n '/cocycles in degree 1/,$p'
