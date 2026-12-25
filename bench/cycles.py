#!/usr/bin/env python3
"""Cost of --cycles (README, "Representative cycles"): whole runs with and without it, and the two parts of the stage.
Inputs are generated deterministically into /tmp/cycles_bench. PERSEUS=path of the binary."""
import os, re, subprocess, time
import numpy as np
P = os.environ.get("PERSEUS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "perseus"))
T = "/tmp/cycles_bench"; os.makedirs(T, exist_ok=True)
def torus(n, r):
    u, v = r.random((2, n)) * 2 * np.pi; return np.c_[(2 + np.cos(v)) * np.cos(u), (2 + np.cos(v)) * np.sin(u), np.sin(v)]
def sphere(n, r): x = r.normal(size=(n, 3)); return x / np.linalg.norm(x, axis=1)[:, None] + 0.05 * r.normal(size=(n, 3))
def cube(n, r): return r.random((n, 3))
def run(a):
    best = None
    for _ in range(3):
        t = time.perf_counter(); q = subprocess.run([P, *a, "--print", "none", "--stats"], capture_output=True, text=True, check=True); t = time.perf_counter() - t
        m = re.search(r"F_\d+ ([\d.]+) s, cycles ([\d.]+) s", q.stderr)
        if best is None or t < best[0]: best = (t, m and (float(m[1]), float(m[2])))
    return best
for name, f, n, d in (("torus", torus, 1000, 1), ("torus", torus, 2000, 1), ("cube", cube, 2000, 1), ("noisy sphere", sphere, 300, 2), ("torus", torus, 500, 2)):
    p = f"{T}/{name.replace(' ', '_')}{n}.txt"; np.savetxt(p, f(n, np.random.default_rng(1)))
    a = ["points", p, "--maxdim", str(d)]; x = run(a); y = run(a + ["--cycles"])
    print(f"| {name}, {n} points, H≤{d} | {x[0]:.2f} s | {y[0]:.2f} s | {y[1][0]:.3f} s | {y[1][1]:.3f} s |", flush=True)
