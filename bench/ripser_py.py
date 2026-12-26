#!/usr/bin/env python3
"""perseus.compat against ripser.py, called in the same way on the same input, with and without cocycles, over F_2.

Times are in-process, best over at least half a second, everything included (for points, also the distances). Diagrams are
compared as multisets: exactly for distance matrices, to 1e-5 for points, whose distances the two programs round differently.

usage: python3 bench/ripser_py.py [out.json]      needs perseus, ripser, scipy"""
import json, os, sys, time, warnings
import numpy as np
from scipy.sparse.csgraph import shortest_path
from ripser import ripser as other
from perseus.compat import ripser as ours
warnings.simplefilter("ignore")
rng = np.random.default_rng(2)

def dist(X): return np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0))
def circle(n): a = rng.uniform(0, 2 * np.pi, n); return np.c_[np.cos(a), np.sin(a)] + rng.normal(0, 0.1, (n, 2))
def torus(n): a, b = rng.uniform(0, 2 * np.pi, (2, n)); return np.c_[(2 + np.cos(a)) * np.cos(b), (2 + np.cos(a)) * np.sin(b), np.sin(a)]
def sphere(n): x = rng.normal(size=(n, 3)); return x / np.linalg.norm(x, axis=1)[:, None]
def cube(d): return lambda n: rng.random((n, d))
def noise(n): M = np.triu(rng.random((n, n)), 1); return M + M.T
def correlations(n): D = 1 - np.corrcoef(rng.normal(size=(n, 50))); np.fill_diagonal(D, 0); return np.maximum((D + D.T) / 2, 0)
def graph(n): A = np.triu(rng.random((n, n)) < 4 / n, 1); return shortest_path(A + A.T, unweighted=True)
def hamming(n): X = rng.integers(0, 2, (n, 12)); return np.abs(X[:, None] - X[None]).sum(-1).astype(float)
def grid(n): m = int(round(n ** 0.5)); return dist(np.array([(i, j) for i in range(m) for j in range(m)], float))
def clusters(n): c = rng.normal(size=(8, 5)) * 10; return dist(c[rng.integers(0, 8, n)] + rng.normal(size=(n, 5)))

CASES = [("noisy circle", circle, 0, 1, (20, 50, 100, 200, 400, 800)), ("torus in R^3", torus, 0, 1, (100, 400, 1000, 2000)), ("cube in R^10", cube(10), 0, 1, (100, 400, 1000)),
         ("random distances", noise, 1, 1, (50, 100, 200)), ("correlations of noise", correlations, 1, 1, (50, 100, 200)), ("random graph, path lengths", graph, 1, 1, (100, 300)),
         ("square grid", grid, 1, 1, (100, 400)), ("8 clusters in R^5", clusters, 1, 1, (200, 800)),
         ("sphere", sphere, 0, 2, (20, 30, 60, 120, 200)), ("torus in R^3", torus, 0, 2, (100, 200)), ("cube in R^6", cube(6), 0, 2, (50, 100, 200)), ("random distances", noise, 1, 2, (20, 40, 60, 100)),
         ("correlations of noise", correlations, 1, 2, (30, 60, 90)), ("random graph, path lengths", graph, 1, 2, (50, 100)), ("Hamming, 12 bits", hamming, 1, 2, (50, 100)), ("square grid", grid, 1, 2, (49, 100)),
         ("8 clusters in R^5", clusters, 1, 2, (80, 160)), ("sphere", sphere, 0, 3, (20, 50))]

def best(f, budget=0.5):
    t = []; start = time.perf_counter()
    while not t or time.perf_counter() - start < budget:
        a = time.perf_counter(); r = f(); t.append(time.perf_counter() - a)
    return min(t), r
rows = lambda d: sorted(map(tuple, d.tolist()))
out = []
for name, make, matrix, k, sizes in CASES:
    for n in sizes:
        X = make(n); kw = dict(maxdim=k, distance_matrix=bool(matrix)); row = dict(case=name, maxdim=k, points=len(X), agree=True)
        for key, c in (("", False), ("_cocycles", True)):
            row["ripser_py" + key], a = best(lambda: other(X, do_cocycles=c, **kw)); row["perseus" + key], b = best(lambda: ours(X, do_cocycles=c, **kw))
            for u, v in zip(a["dgms"], b["dgms"]):
                row["agree"] &= rows(u) == rows(v) if matrix else u.shape == v.shape and np.allclose(rows(u), rows(v), atol=1e-5) if len(u) or len(v) else True
        out.append(row)
        print(f"{name:27} H<={k} {len(X):5} | ripser.py {row['ripser_py'] * 1e3:9.2f} ms, perseus {row['perseus'] * 1e3:8.2f} ms, {row['ripser_py'] / row['perseus']:6.1f}x"
              f" | cocycles {row['ripser_py_cocycles'] * 1e3:9.2f}, {row['perseus_cocycles'] * 1e3:8.2f}, {row['ripser_py_cocycles'] / row['perseus_cocycles']:6.1f}x | agree {bool(row['agree'])}", flush=True)
q = [r["ripser_py" + k] / r["perseus" + k] for r in out for k in ("", "_cocycles")]
print(f"{len(out)} inputs, all agree: {all(r['agree'] for r in out)}; slowest {min(q):.1f}x, median {np.median(q):.1f}x, fastest {max(q):.0f}x")
for r in out: r["agree"] = bool(r["agree"])
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else os.path.splitext(os.path.abspath(__file__))[0] + ".json", "w"), indent=1)
