"""Cech (= alpha) persistence of a point cloud in R^3.

2000 noisy points near a torus with radii 1 and 0.35. In the Cech filtration the balls around the points
first cover the surface; then the tube fills (H1 dies at r ~ 0.35), then the hole closes (r ~ 0.65), and the
cavity of the solid torus is an H2 class in between. In R^3 the Cech and alpha filtrations have the same
barcode; perseus.alpha is the same function. Run from anywhere:  python3 examples/python/10_cech.py
"""
import os

import numpy as np
import perseus

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
X = np.loadtxt(os.path.join(DATA, "torus_3d.txt"))

r = perseus.cech(X)                       # H0-H2 over Q with a proved certificate; values are radii
for k, bars in enumerate(r["barcode"]):
    finite = bars[np.isfinite(bars[:, 1])]
    longest = finite[np.argsort(finite[:, 0] - finite[:, 1])[:2]]
    print(f"H{k}: {len(bars)} intervals; longest: " + ", ".join(f"[{b:.3f}, {d:.3f})" for b, d in longest))
print("proved:", r["certificate"]["proof"], "| bad primes:", perseus.bad_primes(r) or "none")

# What was computed: the Morse complex of the Cech radius function (critical cells only).
c = r["cech"]
print(f"{c['delaunay_tetrahedra']} Delaunay tetrahedra; critical cells per dimension {c['critical_cells']}")

# GUDHI's alpha convention (squared radii), H0-H1 only, over F_2:
r2 = perseus.alpha(X, maxdim=1, scale="squared", coeff=2)
print("H1 in squared radii, longest:", r2["barcode"][1][np.argmax(r2["barcode"][1][:, 1] - r2["barcode"][1][:, 0])])
