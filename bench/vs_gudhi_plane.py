# python3 vs_gudhi_plane.py [kind,n ...] : Čech (= alpha) persistence in the plane, Perseus vs GUDHI's alpha complex.
# In-process times around the calls (points already in memory), each run in its own process, one thread, medians of 3.
# GUDHI: AlphaComplex(points, precision="safe").create_simplex_tree() and compute_persistence over F_2; its
# precision="exact" barcode is the reference, compared bar for bar (1e-9 relative).
import sys, os, json, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); JS = os.path.join(HERE, 'vs_gudhi_plane.json')
def data(kind, n):
    r = np.random.default_rng(1)
    if kind == 'uniform': return r.random((n, 2))
    if kind == 'clusters': c = r.random((50, 2)); return c[r.integers(0, 50, n)] + 0.02 * r.normal(size=(n, 2))
    if kind == 'circle': a = r.random(n) * 2 * np.pi; return np.c_[np.cos(a), np.sin(a)] + 0.05 * r.normal(size=(n, 2))
    if kind == 'grid': m = round(n ** 0.5); return np.indices([m, m]).reshape(2, -1).T.astype(float)
    if kind == 'tenths': m = round(n ** 0.5); return 0.1 * np.indices([m, m]).reshape(2, -1).T       # a grid that is not exact in binary
def one(which, kind, n, out):
    import time, resource; X = data(kind, n)
    if which.startswith('gudhi'):
        import gudhi; t = time.perf_counter(); st = gudhi.AlphaComplex(points=X, precision=which[6:]).create_simplex_tree(); st.compute_persistence(homology_coeff_field=2); t = time.perf_counter() - t
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6; B = [st.persistence_intervals_in_dimension(k) for k in (0, 1)]
    else:
        import perseus; kw = dict(coeff=2) if which == 'F2' else {}; t = time.perf_counter(); r = perseus.cech(X, maxdim=1, scale='squared', threads=1, **kw); t = time.perf_counter() - t
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6; B = [np.array(b, dtype=float).reshape(-1, 2) for b in r['barcode']]
    if out: np.savez(out, *[b[b[:, 1] > b[:, 0]] for b in B])
    print(t, rss)
def same(f, g):
    A, B = np.load(f), np.load(g)
    for k in A.files:
        a, b = A[k], B[k]
        if len(a) != len(b): return False
        v = np.unique(np.concatenate([a.ravel(), b.ravel()])); w = v[np.isfinite(v)]; lab = np.cumsum(np.r_[0, np.diff(w) > 1e-9 * np.abs(w[1:])])
        q = lambda M: np.sort(np.where(np.isfinite(M), lab[np.minimum(np.searchsorted(w, M), len(w) - 1)], -1) @ np.array([len(w) + 2, 1]))
        if not np.array_equal(q(a), q(b)): return False
    return True
if len(sys.argv) > 1 and sys.argv[1] == '--one': one(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5] if len(sys.argv) > 5 else ''); sys.exit()
res = json.load(open(JS)) if os.path.exists(JS) else {}
for spec in sys.argv[1:] or ['uniform,100000', 'clusters,100000', 'circle,100000', 'grid,100000', 'tenths,100000', 'uniform,1000000']:
    kind, n = spec.split(','); row = {}
    for w in ('Q', 'F2', 'gudhi safe', 'gudhi exact'):
        R = []
        for i in range(1 if w == 'gudhi exact' else 3):
            p = subprocess.run([sys.executable, os.path.abspath(__file__), '--one', w, kind, n, f'/tmp/plane_{w[-5:].strip()}.npz' if i == 0 else ''], capture_output=True, text=True)
            if p.returncode: R = None; break
            R.append(tuple(map(float, p.stdout.split()[-2:])))
        row[w] = 'failed' if R is None else (sorted(r[0] for r in R)[len(R) // 2], max(r[1] for r in R))
    row['Perseus = GUDHI exact'] = same('/tmp/plane_F2.npz', '/tmp/plane_exact.npz') if row['gudhi exact'] != 'failed' else None
    row['GUDHI safe = exact'] = same('/tmp/plane_safe.npz', '/tmp/plane_exact.npz') if row['gudhi exact'] != 'failed' and row['gudhi safe'] != 'failed' else None
    res[spec] = row; print(spec, json.dumps(row), flush=True); json.dump(res, open(JS, 'w'), indent=1)
