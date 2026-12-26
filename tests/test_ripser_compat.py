#!/usr/bin/env python3
"""perseus.ripser against the package ripser (ripser.py): the same calls, the same answers.

Diagrams must be identical bit for bit, and row by row where no two bars of a degree are born together. Cocycles are checked
against the definition, in ripser.py's own format, by code that shares nothing with either program. Besides, when the
edges have distinct lengths and no other bar of degree 1 dies with a bar, its cocycle is the only one the standard reduction
can give on the edges shorter than its death (docs/CERTIFICATE.md, section 9), so there it must equal ripser.py's.

Usage: test_ripser_compat.py [scale]    needs perseus, ripser, scipy, scikit-learn."""
import inspect, itertools, sys, warnings
from collections import Counter
import numpy as np
import scipy.sparse as sp
import ripser as R
import perseus.ripser as P

SCALE = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
rng = np.random.default_rng(20261226); results = Counter(); failures = []; section = ""
def N(n): return max(1, int(n * SCALE))
def check(name, ok, detail=""):
    results[section, bool(ok)] += 1
    if not ok: failures.append(name); print("FAIL", section, name, str(detail)[:400], flush=True)
def rows(d): return sorted(map(tuple, np.asarray(d).tolist()))
def dist(X): return np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
def sym(M): M = np.triu(M, 1); return M + M.T

def cocycle_ok(D, bar, c, k, p, vb=None):
    """c is a cocycle on the simplices of diameter < death, vanishes before the birth, is not zero at it, and is not closed at death"""
    D = np.asarray(D, np.float32); b, d = bar; val = {}
    diam = lambda s: max([D[i, j] for i, j in itertools.combinations(s, 2)] + ([vb[i] for i in s] if vb is not None else []))
    for r in c.tolist():
        s = tuple(r[:-1])
        if len(s) != k + 1 or any(x <= y for x, y in zip(s, s[1:])): return f"vertices not decreasing: {s}"
        if not 0 < r[-1] < p or s in val: return "bad coefficient or repeated simplex"
        val[s] = r[-1]
    if not val or min(map(diam, val)) != b: return "not born with its bar"
    first = np.inf
    for t in itertools.combinations(range(len(D) - 1, -1, -1), k + 2):
        x = sum((-1) ** i * val.get(t[:i] + t[i + 1:], 0) for i in range(k + 2)) % p
        if x: first = min(first, diam(t))
    return "" if first == d else f"closed up to {first}, not {d}"

def compare(name, X, ties=False, cocycles=True, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = R.ripser(X, do_cocycles=cocycles, **kw); b = P.ripser(X, do_cocycles=cocycles, **kw)
    check(name + " keys", list(a) == list(b), list(b))
    check(name + " degrees", len(a["dgms"]) == len(b["dgms"]) and len(a["cocycles"]) == len(b["cocycles"]))
    points = not kw.get("distance_matrix") and kw.get("metric") != "precomputed"
    for k, (x, y) in enumerate(zip(a["dgms"], b["dgms"])):
        check(f"{name} H{k} shape", y.shape == x.shape and y.dtype == x.dtype, (x.shape, y.shape))
        if x.shape != y.shape: continue
        if points: ok = np.allclose(rows(x), rows(y), rtol=1e-6, atol=1e-6) if len(x) else True      # distances rounded differently
        else: ok = np.array_equal(x, y) or (rows(x) == rows(y) and (ties or (len(set(x[:, 0])) < len(x) and np.array_equal(x[:, 0], y[:, 0]))))
        check(f"{name} H{k}", ok, (x[:4], y[:4]))
    if not points: check(name + " num_edges", a["num_edges"] == b["num_edges"], (a["num_edges"], b["num_edges"]))
    check(name + " idx_perm", np.array_equal(a["idx_perm"], b["idx_perm"]))
    check(name + " r_cover", np.isclose(a["r_cover"], b["r_cover"]))
    if not sp.issparse(a["dperm2all"]): check(name + " dperm2all", np.allclose(a["dperm2all"], b["dperm2all"], atol=1e-7), (a["dperm2all"], b["dperm2all"]))
    return a, b
def compare_cocycles(name, D, b, p, vb=None):
    for k in range(1, len(b["dgms"])):
        check(f"{name} H^{k} parallel", len(b["cocycles"][k]) == len(b["dgms"][k]))
        for i, c in enumerate(b["cocycles"][k]):
            e = cocycle_ok(D, b["dgms"][k][i], c, k, p, vb); check(f"{name} H^{k} #{i}", c.dtype == np.int64 and not e, e)
    check(name + " H^0 empty", b["cocycles"][0] == [])

section = "signatures"
for f in ("ripser", "lower_star_img", "correlation_to_distance"):
    check(f, inspect.signature(getattr(P, f)) == inspect.signature(getattr(R, f)))
check("Rips", inspect.signature(P.Rips.__init__) == inspect.signature(R.Rips.__init__))

section = "distance matrices"
def matrices():
    for t in range(N(12)): n = int(rng.integers(5, 45)); yield f"cloud {n}", dist(rng.random((n, int(rng.integers(1, 5))))), False
    for t in range(N(8)): n = int(rng.integers(5, 28)); yield f"noise {n}", sym(rng.random((n, n))), False
    for t in range(N(8)): n = int(rng.integers(5, 24)); yield f"tied {n}", sym(rng.integers(1, 6, (n, n)).astype(float)), True
    G = np.array(list(itertools.product(range(5), range(5))), float); yield "grid", dist(G), True
    for n in (8, 13): i = np.arange(n); d = np.abs(i[:, None] - i[None]); yield f"cycle {n}", np.minimum(d, n - d).astype(float), True
    M = sym(rng.random((12, 12))); M[:6, 6:] = M[6:, :6] = np.inf; yield "infinite distances", M, True
    X = rng.random((8, 2)); yield "repeated points", dist(np.r_[X, X, X[:3]]), True
    yield "integers", sym(rng.integers(1, 9, (9, 9))), True
    yield "one point", np.zeros((1, 1)), True
    yield "two points", np.array([[0, 1.5], [1.5, 0]]), True
    yield "all zero", np.zeros((5, 5)), True
    yield "float32", sym(rng.random((20, 20))).astype(np.float32), False
    M = np.triu(rng.random((9, 9)), 1) + np.tril(rng.random((9, 9)), -1); yield "asymmetric", M, False
for nm, D, ties in matrices():
    n = len(D); fin = np.sort(D[np.triu_indices(n, 1)]) if n > 1 else np.array([1.0]); fin = fin[np.isfinite(fin)]
    for md in (0, 1, 2):
        for th in (np.inf, float(fin[len(fin) // 2]), float(fin[len(fin) // 5]) * 0.9999, 0.0):
            p = int(rng.choice([2, 3, 5, 47, 251]))
            a, b = compare(f"{nm} H<={md} thresh {th:.3g} F_{p}", D, ties, distance_matrix=True, maxdim=md, thresh=th, coeff=p)
            U = np.triu(D, 1) + np.triu(D, 1).T
            if n <= 24 and md: compare_cocycles(f"{nm} H<={md} thresh {th:.3g} F_{p}", np.where(np.asarray(U, np.float32) <= np.float32(th), U, np.inf), b, p)
D = dist(rng.random((14, 3))); compare("degree 3", D, distance_matrix=True, maxdim=3)
D = dist(rng.random((150, 3))); compare("150 points", D, distance_matrix=True, maxdim=2, coeff=3)      # edge collapse, above 130 points

section = "same cocycles as ripser.py"
for t in range(N(40)):
    n = int(rng.integers(8, 26)); D = sym(rng.random((n, n))) if t % 2 else dist(rng.random((n, 2))); p = int(rng.choice([2, 3, 47])); F = D.astype(np.float32)
    a, b = compare(f"#{t}", D, distance_matrix=True, coeff=p); compare_cocycles(f"#{t}", D, b, p); deaths = Counter(a["dgms"][1][:, 1])
    for bar, x, y in zip(a["dgms"][1], a["cocycles"][1], b["cocycles"][1]):
        if deaths[bar[1]] == 1: check(f"#{t} {bar}", rows([r for r in x if F[r[0], r[1]] < bar[1]]) == rows([r for r in y if F[r[0], r[1]] < bar[1]]), (x, y))

section = "point clouds"
for t in range(N(10)):
    X = rng.normal(size=(int(rng.integers(12, 60)), int(rng.integers(1, 9)))) * 10.0 ** rng.integers(-3, 4) + rng.choice([0, 100.0])
    for m in ("euclidean", "manhattan", "cosine", "l1", "l2", "cityblock", "chebyshev", "braycurtis", lambda u, v: float(np.abs(u - v).max())):
        compare(f"#{t} {m if isinstance(m, str) else 'function'}", X, metric=m, maxdim=1)
    compare(f"#{t} n_perm", X, n_perm=int(rng.integers(2, len(X) + 1)), maxdim=1)
    compare(f"#{t} float32", X.astype(np.float32), maxdim=1)
X = rng.random((300, 40)); compare("300 x 40", X); D = dist(rng.random((40, 2)))
compare("precomputed", D, metric="precomputed"); compare("integers", rng.integers(0, 50, (30, 3)))
a, b = compare("n_perm, distance matrix", D, distance_matrix=True, n_perm=17)
idx = b["idx_perm"]
for bar, c in zip(b["dgms"][1], b["cocycles"][1]):
    inv = {int(v): i for i, v in enumerate(idx)}; z = c.copy()       # back to positions in the subsample, decreasing
    for r in z:
        q = [inv[int(v)] for v in r[:-1]]; r[:-1] = q
    e = cocycle_ok(D[np.ix_(idx, idx)], bar, z, 1, 2); check("n_perm cocycle in the original indices", not e, e)

section = "sparse and vertex births"
for t in range(N(25)):
    n = int(rng.integers(6, 22)); M = sym(rng.random((n, n)) + 0.01) * sym((rng.random((n, n)) < 0.6).astype(float))
    p = int(rng.choice([2, 3])); kw = dict(distance_matrix=True, maxdim=int(rng.integers(0, 3)), coeff=p)
    f = [sp.coo_matrix, sp.csr_matrix, sp.csc_matrix, sp.coo_array][t % 4](M)
    a, b = compare(f"sparse #{t}", f, True, **kw); compare(f"sparse #{t} thresh", f, True, thresh=0.6, **kw)
    F = np.where(M == 0, np.inf, M); np.fill_diagonal(F, 0); compare_cocycles(f"sparse #{t}", F, b, p)
    vb = rng.random(n) - 0.5; W = np.maximum(sym(rng.random((n, n))), np.maximum(vb[:, None], vb[None])); np.fill_diagonal(W, vb)
    if np.any(W == 0): continue
    a, b = compare(f"births #{t}", W, True, **kw); compare(f"births #{t} thresh", W, True, thresh=0.7, **kw)
    compare_cocycles(f"births #{t}", np.where(np.eye(n) > 0, 0, W), b, p, vb.astype(np.float32))
for t in range(N(6)):                                                # large enough for the neighbour lists
    n = int(rng.integers(900, 2600)); X = rng.random((n, 2 + t % 2)); D = dist(X); r = np.quantile(D[0], 7 / n) if t % 2 else np.quantile(D[0], 8 / n); q = np.triu(D <= r, 1)
    if t % 3 == 2: D = np.ceil(D * 200) / 200
    i, j = np.nonzero(q); vb = rng.random(n) * r if t % 2 else np.zeros(n); w = np.maximum(D[i, j], np.maximum(vb[i], vb[j]))
    S = sp.coo_matrix((np.r_[w, vb[vb > 0]], (np.r_[i, np.nonzero(vb)[0]], np.r_[j, np.nonzero(vb)[0]])), shape=(n, n)); p = int(rng.choice([2, 3]))
    a, b = compare(f"graph on {n} vertices, {len(i)} edges", S, True, distance_matrix=True, maxdim=2, coeff=p)
    if not t % 2: compare(f"{n} points, threshold", X if t % 3 else D, maxdim=1, thresh=float(r), distance_matrix=t % 3 == 0, ties=True)
n = 6000; i = rng.integers(0, n, 60000); j = rng.integers(0, n, 60000); q = i != j                       # a large sparse graph, H0
S = sp.coo_matrix((rng.random(q.sum()), (np.minimum(i, j)[q], np.maximum(i, j)[q])), shape=(n, n)).tocsr(); compare("6000 vertices", S, True, distance_matrix=True, maxdim=0)

section = "images and correlations"
for t in range(N(12)):
    I = rng.integers(-3, 9, (7, 9)).astype(float) if t % 2 else rng.normal(size=(int(rng.integers(2, 25)), int(rng.integers(2, 25))))
    if np.any(I == 0): I = I + 0.5                                   # ripser.py passes the pixels through a sparse matrix
    check(f"lower_star_img #{t}", rows(R.lower_star_img(I)) == rows(P.lower_star_img(I)))
    C = np.corrcoef(rng.normal(size=(12, 30))); check(f"correlation #{t}", np.allclose(R.correlation_to_distance(C), P.correlation_to_distance(C)))

section = "class, errors, warnings"
D = dist(rng.random((30, 2)))
for kw in (dict(), dict(maxdim=2, coeff=3), dict(do_cocycles=True), dict(n_perm=12), dict(thresh=0.4)):
    a = R.Rips(verbose=False, **kw); b = P.Rips(verbose=False, **kw)
    x, y = a.fit_transform(D, distance_matrix=True), b.fit_transform(D, distance_matrix=True)
    check(f"Rips {kw}", all(rows(u) == rows(v) for u, v in zip(x, y)) and b.dgms_ is y and a.num_edges_ == b.num_edges_ and set(vars(a)) == set(vars(b)), set(vars(a)) ^ set(vars(b)))
b = P.Rips(verbose=False, maxdim=2); check("get_params, set_params, fit", b.get_params()["maxdim"] == 2 and b.set_params(maxdim=0).maxdim == 0 and len(b.fit(rng.random((9, 2))).dgms_) == 1)
X = rng.random((10, 2))
for nm, args, kw in (("composite coeff", (X,), dict(coeff=4)), ("coeff 1", (X,), dict(coeff=1)), ("coeff True", (X,), dict(coeff=True)), ("not square", (X,), dict(distance_matrix=True)),
                     ("n_perm too large", (X,), dict(n_perm=11)), ("n_perm negative", (X,), dict(n_perm=-1)), ("n_perm sparse", (sp.csr_matrix(D),), dict(distance_matrix=True, n_perm=3)), ("NaN", (np.full((4, 2), np.nan),), {})):
    got = []
    for f in (R.ripser, P.ripser):
        try: f(*args, **kw); got.append(None)
        except Exception as e: got.append(type(e))
    check(nm, got == [ValueError, ValueError], got)
for nm, X, kw in (("square points", rng.random((5, 5)), {}), ("wide points", rng.random((4, 7)), {})):
    got = []
    for f in (R.ripser, P.ripser):
        with warnings.catch_warnings(record=True) as w: warnings.simplefilter("always"); f(X, **kw); got.append(len(w))
    check(nm + " warn", got == [1, 1], got)

section = "beyond ripser.py"
t = np.linspace(0, 2 * np.pi, 24, endpoint=False); X = np.c_[np.cos(t), np.sin(t)] + rng.normal(0, 0.03, (24, 2)); D = dist(X)
r = P.ripser(D, distance_matrix=True, coeff="Q", do_cocycles=True); q = P.ripser(D, distance_matrix=True, coeff=(1 << 61) - 1, do_cocycles=True)
check("Q diagrams", rows(r["dgms"][1]) == rows(R.ripser(D, distance_matrix=True)["dgms"][1]) == rows(q["dgms"][1]))
i = int(np.argmax(np.diff(r["dgms"][1], axis=1))); c = r["cocycles"][1][i]; b, d = r["dgms"][1][i]; F = np.zeros((24, 24), int)
for u, v, x in c: F[u, v] = x; F[v, u] = -x
ok = all(F[u, v] + F[v, w] + F[w, u] == 0 for u, v, w in itertools.combinations(range(24), 3) if max(np.float32(D[u, v]), np.float32(D[v, w]), np.float32(D[u, w])) < d)
wind = sum(F[v, (v + 1) % 24] for v in range(24)); check("integer cocycle, winding number 1", ok and abs(wind) == 1, (ok, wind))

for s in dict.fromkeys(k for k, _ in results): print(f"{s}: {results[s, True]} passed, {results[s, False]} failed")
sys.exit(1 if failures else 0)
