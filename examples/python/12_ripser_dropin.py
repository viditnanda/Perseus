"""Perseus in place of ripser.py, and circular coordinates from an integer cocycle.

The only change to code written for ripser.py is the import. Run:
    python3 examples/python/12_ripser_dropin.py
"""
import numpy as np
from perseus.ripser import ripser                    # instead of: from ripser import ripser

# 1. A noisy circle, called as ripser.py is.
rng = np.random.default_rng(0)
angle = np.sort(rng.uniform(0, 2 * np.pi, 80))
X = np.c_[np.cos(angle), np.sin(angle)] + 0.05 * rng.normal(size=(80, 2))
r = ripser(X, maxdim=1, coeff="Q", do_cocycles=True)  # coeff=47 would do as in ripser.py; "Q" gives integer values
longest = int(np.argmax(np.diff(r["dgms"][1], axis=1)))
birth, death = r["dgms"][1][longest]
cocycle = r["cocycles"][1][longest]                   # rows (i, j, value), i > j
print(f"longest H1 bar [{birth:.2f}, {death:.2f}), a cocycle on {len(cocycle)} edges with values {sorted(set(cocycle[:, 2].tolist()))}")

# 2. Circular coordinates (de Silva, Morozov, Vejdemo-Johansson): the harmonic smoothing of the cocycle on the edges shorter
#    than a scale inside the bar is the differential of a map from the points to the circle.
D = r["dperm2all"]
scale = 0.5 * (birth + death)
i, j = np.nonzero(np.tril(D <= scale, -1))
value = np.zeros((80, 80)); value[cocycle[:, 0], cocycle[:, 1]] = cocycle[:, 2]
d = np.zeros((len(i), 80)); d[np.arange(len(i)), i] = -1; d[np.arange(len(i)), j] = 1      # the coboundary of a function on points
f = np.linalg.lstsq(d, -value[i, j], rcond=None)[0]
theta = 2 * np.pi * (f % 1)
agreement = max(abs(np.mean(np.exp(1j * (theta - s * angle)))) for s in (1, -1))   # up to a rotation and the direction
print(f"agreement of the recovered coordinate with the true angle (1 = perfect): {agreement:.3f}")
assert agreement > 0.97
