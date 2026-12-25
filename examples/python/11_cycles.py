"""Representative cycles: which points make the hole behind a bar?

`cycles=True` adds r["cycles"][k], one cycle per bar of degree k in the order of the barcode. Run:
    python3 examples/python/11_cycles.py
"""
import numpy as np
import perseus

# 1. Two noisy circles. Ask only for the long H1 bars and read off the points on each loop.
rng = np.random.default_rng(0)
a = rng.uniform(0, 2 * np.pi, 120)
centre = np.where(np.arange(120)[:, None] < 60, [0.0, 0.0], [4.0, 0.0])
X = centre + np.c_[np.cos(a), np.sin(a)] + 0.05 * rng.normal(size=(120, 2))
r = perseus.rips(X, maxdim=1, cycles=True, cycle_min_length=0.5)
for z in r["cycles"][1]:
    points = np.unique(z["cells"])               # the edges of the cycle are the rows of z["cells"]
    print(f"bar [{z['birth']:.2f}, {z['death']:.2f}): {len(z['cells'])} edges, points centred at {X[points].mean(0).round(1)}")
    assert set(points < 60) in ({True}, {False})  # each loop stays on one circle

# 2. Any chain complex over Z. One vertex, a loop e, a disc wrapped 12 times around it: over Q the loop dies at time 2.
#    The integer cycle e also represents the bar over F_p for every p that is not a candidate, i.e. not 2 or 3.
cells = [(0, 0.0, []), (1, 1.0, []), (2, 2.0, [(1, 12)])]
r = perseus.cells(cells, cycles=True)
z = r["cycles"][1][0]
print("Moore space:", z["cells"].tolist(), z["coefficients"].tolist(), "dies at", z["death"], "- not valid mod", r["certificate"]["candidates"])
print("  over F_2 the loop never dies:", [(z["birth"], z["death"]) for z in perseus.cells(cells, coeff=2, cycles=True)["cycles"][1]])
