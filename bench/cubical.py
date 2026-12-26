#!/usr/bin/env python3
"""Cubical (T-construction) race in 3D and 4D, over F_2: Perseus's gradient engine against CubicalRipser and GUDHI.

Like with like: every tool is timed around its in-process Python call, after its imports, with the array in memory, each run in a
fresh process started by a small wrapper (Linux keeps a process's peak RSS across exec, so a process forked from a large parent
would report the parent's memory). Memory is the process's peak RSS right after the call. Perseus and CubicalRipser run with one
and with two threads; GUDHI's CubicalPersistence with n_jobs=1. Barcodes are compared as multisets of positive-length intervals.

usage: bench/cubical.py [out.json] [--cases=a,b,...] [--tools=perseus1,perseus2,perseusQ,cripser1,cripser2,gudhi] [--repeat=n]
  --repeat=n: best of n runs (GUDHI always runs once). PERSEUS_PY: directory to put first on sys.path for the perseus module.
"""
import json, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("CUBDATA", "/tmp/cubical_bench")
PYPATH = os.environ.get("PERSEUS_PY", "")
os.makedirs(DATA, exist_ok=True)

def make(name):
    from scipy.ndimage import gaussian_filter
    kind, size = name.split("_"); n, d = map(int, size.split("x"))
    path = f"{DATA}/{name}.npy"
    if not os.path.exists(path):
        rng = np.random.default_rng(1000 * d + n + (0 if kind == "noise" else 7))
        A = rng.random((n,) * d)
        if kind == "smooth": A = gaussian_filter(A, {2: 4, 3: 2, 4: 1.5}[d])
        np.save(path, A)
    return path

CASES = ["smooth_96x3", "noise_96x3", "smooth_192x3", "noise_192x3", "smooth_24x4", "noise_24x4", "smooth_32x4", "noise_32x4", "smooth_48x4", "noise_48x4"]
TOOLS = ["perseus1", "perseus2", "perseusQ", "cripser1", "cripser2", "gudhi"]
WRAP = "import subprocess,sys; r=subprocess.run(sys.argv[1:], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); print(r.returncode)"
INPROC = r'''
import sys, time, resource, numpy as np
which, path, res, pypath = sys.argv[1:5]
if pypath: sys.path.insert(0, pypath)
A = np.load(path); d = A.ndim
if which.startswith("perseus"): import perseus
elif which.startswith("cripser"): import cripser
else: from gudhi.sklearn.cubical_persistence import CubicalPersistence
t = time.perf_counter()
if which == "perseusQ": out = perseus.cubical(A, threads=2)
elif which.startswith("perseus"): out = perseus.cubical(A, coeff=2, threads=int(which[-1]))
elif which.startswith("cripser"): out = cripser.compute_ph(A, maxdim=d, filtration="T", location="none", n_threads=int(which[-1]))
else: out = CubicalPersistence(homology_dimensions=list(range(d)), homology_coeff_field=2, n_jobs=1).fit_transform([A])[0]
dt = time.perf_counter() - t; peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
if which.startswith("perseus"): parts = list(enumerate(out["barcode"]))
elif which.startswith("cripser"):
    out = np.asarray(out); dth = np.where(out[:, 2] >= 1.7e308, np.inf, out[:, 2]); parts = [(k, np.column_stack([out[out[:, 0] == k, 1], dth[out[:, 0] == k]])) for k in range(d + 1)]
else: parts = list(enumerate(out))
B = np.concatenate([np.column_stack([np.full(len(a), k, dtype=float), np.asarray(a, dtype=float).reshape(-1, 2)]) for k, a in parts])
B = B[B[:, 2] > B[:, 1]]; B = B[np.lexsort((B[:, 2], B[:, 1], B[:, 0]))]
import hashlib
open(res, "w").write(f"{dt} {peak} {len(B)} {hashlib.sha256((B + 0.0).tobytes()).hexdigest()}")
'''

def run(which, path):
    res = f"{DATA}/_timing.txt"
    if os.path.exists(res): os.remove(res)
    w = subprocess.run([sys.executable, "-c", WRAP, sys.executable, "-c", INPROC, which, path, res, PYPATH], capture_output=True, text=True).stdout.split()
    if not os.path.exists(res) or int(w[0]) != 0: return None
    dt, peak, n, h = open(res).read().split()
    return float(dt), int(peak) / 1024, int(n), h

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = args[0] if args else os.path.join(HERE, "cubical.json")
    cases, tools, rep = CASES, TOOLS, 3
    for a in sys.argv:
        if a.startswith("--cases="): cases = a.split("=", 1)[1].split(",")
        if a.startswith("--tools="): tools = a.split("=", 1)[1].split(",")
        if a.startswith("--repeat="): rep = int(a.split("=", 1)[1])
    rows = []
    for name in cases:
        path = make(name); row = {"case": name}; seen = {}
        for t in tools:
            runs = [r for r in (run(t, path) for _ in range(1 if t == "gudhi" else rep)) if r]
            if not runs: row[t] = None; continue
            b = min(runs); row[t] = {"s": b[0], "MB": b[1]}; row["intervals"] = b[2]; seen[t] = b[3] if t != "perseusQ" else None
        row["agree"] = len({h for h in seen.values() if h}) == 1; row["finished"] = list(seen)
        rows.append(row); print(json.dumps(row), flush=True); json.dump(rows, open(out, "w"), indent=1)
