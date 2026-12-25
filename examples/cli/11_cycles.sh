#!/bin/sh
# Representative cycles: a cycle for every bar, as text, as JSON, or in <prefix>_cycles.json.
#   sh examples/cli/11_cycles.sh
PERSEUS=${PERSEUS:-perseus}
DATA="$(dirname "$0")/../data"

echo "== the loop behind the long H1 bar of 100 noisy points on a circle: edges [i j] with integer coefficients"
"$PERSEUS" points "$DATA/circle.txt" --maxdim 1 --cycles --cycle-min-length 0.5

echo "== RP^2: over Q nothing survives in degree 1; over F_2 there is a loop and a fundamental class"
"$PERSEUS" simplices "$DATA/rp2_simplices.txt" --cycles --coeff 2
