#!/usr/bin/env python3
"""Čech / alpha persistence in R^3: Perseus vs GUDHI.

Every tool runs in its own process (single thread, 6.5 GB address-space cap), on the same in-memory
points, and reports its own compute time (generating the input is excluded):
  * Perseus, Python module: perseus.cech(points, maxdim, coeff=...) -- the default Q (proved certificate,
    bad primes) and F_2,
  * GUDHI Python: AlphaComplex(points).create_simplex_tree() + compute_persistence(homology_coeff_field=2),
    default precision 'safe' (for H0-H1 the tree is pruned to its 2-skeleton before persistence),
  * GUDHI C++ Alpha_complex_3d (FAST, float filtration values) through the driver GUDHI3D (optional;
    build it from bench/gudhi3d.cpp against the GUDHI and CGAL headers).
The barcode check compares Perseus over F_2 with GUDHI's *exact* mode (AlphaComplex(precision='exact')) in every
degree computed; values are matched to 1e-9 relative (GUDHI prints rounded doubles). GUDHI is run over F_2. Over Q
the barcode can differ: each row records how many Q bars are not F_2 bars, and the bad primes Perseus certifies.

    python bench/vs_gudhi_cech.py [--only perseus] [--no-exact-check] [--out bench/vs_gudhi_cech.json]
"""
import json, os, re, subprocess, sys, time, itertools, resource, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GUDHI3D = os.environ.get("GUDHI3D", "")
MEMCAP = int(6.5 * 2**30)

def dataset(kind, n):
    rng = np.random.default_rng(0 if kind == "uniform" else 7)
    if kind == "uniform": return rng.random((n, 3))
    if kind == "torus":
        u, v = rng.random(n) * 2 * np.pi, rng.random(n) * 2 * np.pi; R, r = 1.0, 0.35
        return np.c_[(R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u), r * np.sin(v)] + 1e-3 * rng.standard_normal((n, 3))
    if kind == "sphere":
        X = rng.standard_normal((n, 3)); X /= np.linalg.norm(X, axis=1)[:, None]; return X + 1e-3 * rng.standard_normal((n, 3))
    if kind == "clusters":
        C = rng.random((50, 3)); return C[rng.integers(0, 50, n)] + 0.01 * rng.standard_normal((n, 3))
    if kind == "grid":
        m = round(n ** (1 / 3)); g = np.arange(m, dtype=float); return np.array(np.meshgrid(g, g, g)).reshape(3, -1).T.copy()
    if kind == "fcc":
        m = round((n / 4) ** (1 / 3)); L = np.array(list(itertools.product(range(m), repeat=3)), float)
        return np.unique(np.r_[L, L + [.5, .5, 0], L + [.5, 0, .5], L + [0, .5, .5]], axis=0)
    raise ValueError(kind)

PLAN = [("uniform", 100000, 3, 3), ("clusters", 100000, 3, 3), ("sphere", 100000, 3, 3), ("torus", 100000, 3, 3),
        ("grid", 97336, 3, 3), ("fcc", 97556, 3, 3),
        ("uniform", 300000, 3, 1), ("clusters", 300000, 3, 1), ("sphere", 300000, 3, 1), ("torus", 300000, 3, 1),
        ("uniform", 1000000, 3, 1)]

WORKER = r'''
import sys, time, json, numpy as np
fn, tool, maxdim, coeff, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
X = np.load(fn)
if tool == "perseus":
    import perseus
    t = time.perf_counter(); r = perseus.cech(X, maxdim=maxdim, scale="squared", coeff=(coeff if coeff == "Q" else int(coeff)), threads=1)
    dt = time.perf_counter() - t
    bars = [np.asarray(b) for b in r["barcode"]]
    extra = {"proof": r.get("certificate", {}).get("proof"), "bad_primes": [str(p) for p in r.get("certificate", {}).get("bad_primes", {})]}
else:
    import gudhi
    prec = "exact" if tool == "gudhi_exact" else "safe"
    t = time.perf_counter(); st = gudhi.AlphaComplex(points=X, precision=prec).create_simplex_tree()
    if maxdim < 2: st.prune_above_dimension(2)
    st.compute_persistence(homology_coeff_field=2); dt = time.perf_counter() - t
    bars = [np.array(st.persistence_intervals_in_dimension(k)).reshape(-1, 2) for k in range(maxdim + 1)]
    extra = {}
if out != "-":
    np.savez(out, *bars)
print(json.dumps(dict(time=dt, **extra)))
'''

def run_isolated(cmd, timeout=900):
    wrap = r'''
import json, resource, subprocess, sys
cmd = json.loads(sys.argv[1]); cap = int(sys.argv[2]); to = float(sys.argv[3])
def lim(): resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, preexec_fn=lim,
                     env=dict(__import__("os").environ, OMP_NUM_THREADS="1"))
try: out, err = p.communicate(timeout=to); st = "ok" if p.returncode == 0 else "failed"
except subprocess.TimeoutExpired: p.kill(); out, err = p.communicate(); st = "timeout"
print(json.dumps({"status": st, "rc": p.returncode, "out": out[-3000:], "err": err[-3000:], "rss_gb": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6}))
'''
    r = subprocess.run([sys.executable, "-c", wrap, json.dumps(cmd), str(MEMCAP), str(timeout)], capture_output=True, text=True)
    res = json.loads(r.stdout)
    if res["status"] == "failed":
        low = (res["err"] + res["out"]).lower()
        if "memory" in low or "bad_alloc" in low or res["rc"] in (-9, -6, 134, 137): res["status"] = "out of memory"
    return res

def canon_same(A, B):
    from collections import Counter
    A = np.asarray(A, float).reshape(-1, 2); B = np.asarray(B, float).reshape(-1, 2)
    A = A[~(A[:, 1] <= A[:, 0])]; B = B[~(B[:, 1] <= B[:, 0])]
    if len(A) != len(B): return False
    vals = np.sort(np.concatenate([A[np.isfinite(A)], B[np.isfinite(B)]])); rep = {}; cur = None
    for x in vals:
        if cur is None or abs(x - cur) > 1e-9 * max(abs(x), 1e-300): cur = x
        rep[x] = cur
    f = lambda x: rep[x] if np.isfinite(x) else x
    return Counter((f(a), f(b)) for a, b in A) == Counter((f(a), f(b)) for a, b in B)

def bars_differing(A, B):
    """number of bars of A (with multiplicity, positive length) that are not bars of B, values matched to 1e-9"""
    from collections import Counter
    A = np.asarray(A, float).reshape(-1, 2); B = np.asarray(B, float).reshape(-1, 2)
    A = A[~(A[:, 1] <= A[:, 0])]; B = B[~(B[:, 1] <= B[:, 0])]
    vals = np.sort(np.concatenate([A[np.isfinite(A)], B[np.isfinite(B)]])); rep = {}; cur = None
    for x in vals:
        if cur is None or abs(x - cur) > 1e-9 * max(abs(x), 1e-300): cur = x
        rep[x] = cur
    f = lambda x: rep[x] if np.isfinite(x) else x
    return int(sum((Counter((f(a), f(b)) for a, b in A) - Counter((f(a), f(b)) for a, b in B)).values()))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only", default=""); ap.add_argument("--no-exact-check", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "vs_gudhi_cech.json")); ap.add_argument("--tmp", default="/tmp/vs_gudhi_cech")
    a = ap.parse_args(); os.makedirs(a.tmp, exist_ok=True)
    R = json.load(open(a.out)) if os.path.exists(a.out) else {}
    tools = [("perseus_Q", "perseus", "Q"), ("perseus_F2", "perseus", "2"), ("gudhi_py", "gudhi", "2")] + ([("gudhi_cpp", "gudhi_cpp", "2")] if GUDHI3D else [])
    if a.only: tools = [t for t in tools if t[0].startswith(a.only)]
    for kind, n, reps_p, reps_g in PLAN:
        X = dataset(kind, n); fn = f"{a.tmp}/{kind}_{len(X)}.npy"; np.save(fn, X)
        fbin = f"{a.tmp}/{kind}_{len(X)}.bin"             # the C++ driver reads int64 n, then n*3 doubles
        with open(fbin, "wb") as fb: fb.write(np.int64(len(X)).tobytes()); fb.write(np.ascontiguousarray(X, dtype=np.float64).tobytes())
        for maxdim in (1, 2):
            key = f"{kind}|{len(X)}|H0-H{maxdim}"; row = R.setdefault(key, {"dataset": kind, "n": len(X), "maxdim": maxdim})
            for name, tool, coeff in tools:
                reps = reps_p if tool == "perseus" else reps_g; runs = []
                for _ in range(reps):
                    if tool == "gudhi_cpp":
                        res = run_isolated([GUDHI3D, fbin, "fast", "-"] + (["full"] if maxdim == 2 else []))
                        if res["status"] == "ok": res["time"] = float(re.search(r"TOTAL ([0-9.]+)", res["err"]).group(1))
                    else:
                        out = f"{a.tmp}/bars_{name}" if name in ("perseus_Q", "perseus_F2") else "-"
                        res = run_isolated([sys.executable, "-c", WORKER, fn, tool, str(maxdim), coeff, out])
                        if res["status"] == "ok": res.update(json.loads(res["out"].strip().splitlines()[-1]))
                    runs.append({k: res.get(k) for k in ("status", "time", "rss_gb", "proof", "bad_primes")})
                    if res["status"] != "ok": break
                ok = [r["time"] for r in runs if r["status"] == "ok"]
                row[name] = {"status": runs[-1]["status"], "median_s": float(np.median(ok)) if len(ok) == len(runs) else None,
                             "rss_gb": max(r["rss_gb"] or 0 for r in runs), "runs": runs}
                print(key, name, row[name]["status"], row[name]["median_s"], flush=True)
            have = lambda nm: row.get(nm, {}).get("status") == "ok" and os.path.exists(f"{a.tmp}/bars_{nm}.npz")
            if have("perseus_Q") and have("perseus_F2"):
                # field dependence: bars of the Q barcode that are not in the F_2 barcode (Perseus names the bad primes)
                Q = np.load(f"{a.tmp}/bars_perseus_Q.npz"); F = np.load(f"{a.tmp}/bars_perseus_F2.npz")
                row["Q_bars_differing_from_F2"] = [bars_differing(Q[f"arr_{k}"], F[f"arr_{k}"]) for k in range(maxdim + 1)]
                row["Q_bad_primes"] = row["perseus_Q"]["runs"][-1].get("bad_primes")
            if not a.no_exact_check and len(X) <= 300000 and have("perseus_F2"):
                # GUDHI computes over F_2, so the reference is Perseus over F_2
                res = run_isolated([sys.executable, "-c", WORKER, fn, "gudhi_exact", str(maxdim), "2", f"{a.tmp}/bars_exact"], timeout=3000)
                if res["status"] == "ok":
                    P = np.load(f"{a.tmp}/bars_perseus_F2.npz"); G = np.load(f"{a.tmp}/bars_exact.npz")
                    row["identical_to_gudhi_exact"] = all(canon_same(P[f"arr_{k}"], G[f"arr_{k}"]) for k in range(maxdim + 1))
                else: row["identical_to_gudhi_exact"] = None
                print(key, "F_2 identical to GUDHI exact:", row["identical_to_gudhi_exact"], "| Q bars differing from F_2:", row.get("Q_bars_differing_from_F2"), flush=True)
            for nm in ("perseus_Q", "perseus_F2"):
                if os.path.exists(f"{a.tmp}/bars_{nm}.npz"): os.remove(f"{a.tmp}/bars_{nm}.npz")
            json.dump(R, open(a.out, "w"), indent=1)

if __name__ == "__main__":
    main()
