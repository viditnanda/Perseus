#!/bin/sh
# Cech / alpha persistence of points in R^3. Run:  sh examples/cli/10_cech.sh
set -e
P=${PERSEUS:-perseus}
cd "$(dirname "$0")/../data"

echo "== 2000 points near a torus: the Cech filtration, H0-H2 over Q (certified), radius values"
echo "   (two long H1 bars: the tube closes at r ~ 0.35, the hole at r ~ 0.65; one long H2 bar)"
"$P" points torus_3d.txt --filtration cech --print json --stats | python3 -c "
import json, sys
j = json.load(sys.stdin)
for k, bars in enumerate(j['barcode']):
    long = sorted((b for b in bars if b[1] is not None), key=lambda b: b[0] - b[1])
    print(f'  H{k}: {len(bars)} intervals; longest: ' + ', '.join(f'[{b:.3f}, {d:.3f})' for b, d in long[:2]))
print('  proved:', j['proof'], '| bad primes:', [b['p'] for b in j['bad_primes']] or 'none')"

echo
echo "== the same filtration in GUDHI's alpha convention (squared radii), H0-H1 only, over F_2"
"$P" points torus_3d.txt --filtration alpha --scale squared --maxdim 1 --coeff 2 --print none torus3d_out
head -3 torus3d_out_1.txt; rm -f torus3d_out_*
