"""make_complex.py N SEED OUT.cells [--doubled]

A random Q-acyclic 2-complex K on N vertices (full 1-skeleton; triangles in random order, kept iff they
raise the rank of d_2 mod 2^31-1, until H_1(K; Q) = 0), written in Perseus `cells` format. H_1(K; Z) is
finite and usually huge and cyclic. With --doubled, the complex X_K = S^{N-1} cap (union of coordinate
subspaces R^sigma, sigma in K), triangulated by signing every vertex: same torsion, many more cells.
Needs gen/hypertree (g++ -O3 -march=native gen/hypertree.cpp -o gen/hypertree)."""
import itertools, subprocess, sys, os
n, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
tri = [tuple(map(int, l.split())) for l in subprocess.run([os.path.join(here, "hypertree"), str(n), str(seed)],
       capture_output=True, text=True, check=True).stdout.split("\n") if l]
assert len(tri) == (n - 1) * (n - 2) // 2
K = tri + list(itertools.combinations(range(n), 2))
if "--doubled" in sys.argv:
    K = [tuple(sorted(2 * v + e for v, e in zip(s, sg))) for s in K for sg in itertools.product((0, 1), repeat=len(s))]
S = [set() for _ in range(3)]
for s in K:
    for k in range(1, len(s) + 1):
        S[k - 1].update(itertools.combinations(s, k))
idx = {}
with open(out, "w") as o:
    for d in range(3):
        for s in sorted(S[d]):
            idx[s] = len(idx)
            o.write(f"{d} 0" + "".join(f" {idx[s[:i] + s[i+1:]]} {(-1)**i}" for i in range(len(s)) if d) + "\n")
print(out, len(idx), "cells")
