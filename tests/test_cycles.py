#!/usr/bin/env python3
"""Representative cycles and cocycles against a definition-level check that shares no code with Perseus.

The complex is built here by brute force, and the cycles z_i of the bars [b_i, d_i) in degree k are accepted iff
  (1) z_i is a cycle supported on cells born by b_i, some of them at b_i exactly;
  (2) at EVERY filtration value t the z_i with b_i <= t < d_i are a basis of H_k(K_t);
  (3) every z_i with d_i finite is a boundary in K_{d_i}.
Together these say that the z_i give an isomorphism from the sum of interval modules to H_k(K). No total order of the cells,
no pairing and no pivot enters. Dually, the cochains c_i are accepted as cocycles of the bars iff
  (1) c_i vanishes on the cells born before b_i, and not on all cells born at b_i;
  (2) at every filtration value t the restrictions to K_t of the c_i with b_i <= t < d_i are cocycles and a basis of H^k(K_t);
  (3) the restriction of c_i to K_{d_i} is not a cocycle. Ranks are computed over Q with Fractions, or over F_p.

Usage: test_cycles.py [scale]    needs the Python module; PERSEUS=path of the command line (section CLI)."""
import itertools, json, os, random, subprocess, sys, tempfile
from collections import Counter
from fractions import Fraction
from math import gcd, inf, lcm
import numpy as np
import perseus

HERE = os.path.dirname(os.path.abspath(__file__))
PERSEUS = os.environ.get("PERSEUS", os.path.join(HERE, "..", "perseus"))
SCALE = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
results = Counter(); skipped = Counter(); failures = []; section = ""

def check(name, ok, detail=""):
    results[section, bool(ok)] += 1
    if not ok:
        failures.append(name); print("FAIL", section, name, str(detail)[:300], flush=True)

# ---- linear algebra over Q (p = 0) or F_p, vectors as dicts ----
def norm(v, p): return {k: x for k, x in ((k, (x % p if p else Fraction(x))) for k, x in v.items()) if x}
class Span:
    def __init__(self, p): self.p = p; self.piv = {}
    def reduce(self, v):
        v = norm(v, self.p); p = self.p; done = {}
        while v:
            k = min(v); q = self.piv.get(k)
            if q is None: done[k] = v.pop(k); continue
            f = v[k]
            for j, y in q.items():
                x = v.get(j, 0) - f * y
                if p: x %= p
                if x: v[j] = x
                else: v.pop(j, None)
        return done
    def add(self, v):
        r = self.reduce(v)
        if not r: return False
        k = min(r); c = pow(r[k], -1, self.p) if self.p else 1 / r[k]
        self.piv[k] = {j: (x * c % self.p if self.p else x * c) for j, x in r.items()}
        return True

class Complex:
    """cells[k] = {key: birth}; boundary[k][key] = {face key: integer}"""
    def __init__(self): self.cells = {}; self.boundary = {}
    def add(self, k, key, birth, bd): self.cells.setdefault(k, {})[key] = birth; self.boundary.setdefault(k, {})[key] = bd
def simplicial(simplices):                      # {sorted tuple: birth}, closed under faces
    X = Complex()
    for s, b in simplices.items():
        X.add(len(s) - 1, s, b, {s[:i] + s[i + 1:]: (-1) ** i for i in range(len(s))} if len(s) > 1 else {})
    return X
def rips_complex(D, maxdim, thr):
    n = len(D); S = {(i,): 0.0 for i in range(n)}
    for k in range(2, maxdim + 3):
        for s in itertools.combinations(range(n), k):
            d = max(D[i][j] for i, j in itertools.combinations(s, 2))
            if d <= thr: S[s] = d
    return simplicial(S)

def verify(X, k, cyc, p):
    """'' if cyc = [(birth, death, {cell: coefficient})] represents H_k of X over F_p (Q for p = 0), else the reason"""
    C = X.cells.get(k, {}); bk = X.boundary.get(k, {}); up = X.boundary.get(k + 1, {}); Cu = X.cells.get(k + 1, {})
    for b, d, z in cyc:
        z = norm(z, p)
        if not z: return "zero chain"
        if any(c not in C for c in z): return "unknown cell"
        if max(C[c] for c in z) != b: return "support not born with the bar"
        dz = {}
        for c, x in z.items():
            for f, y in bk[c].items(): dz[f] = dz.get(f, 0) + x * y
        if norm(dz, p): return "not a cycle"
    Z = Span(p); B = Span(p); nz = 0
    ck = sorted(C, key=C.get); cu = sorted(Cu, key=Cu.get); i = j = 0
    for t in sorted(set(C.values()) | set(Cu.values()) | {d for _, d, _ in cyc if d < inf}):
        while i < len(ck) and C[ck[i]] <= t: nz += not Z.add(bk[ck[i]]); i += 1
        while j < len(cu) and Cu[cu[j]] <= t: B.add(up[cu[j]]); j += 1
        alive = [z for b, d, z in cyc if b <= t < d]
        if len(alive) != nz - len(B.piv): return f"{len(alive)} cycles alive at {t}, Betti number {nz - len(B.piv)}"
        E = Span(p); E.piv = dict(B.piv)
        if not all([E.add(z) for z in alive]): return f"dependent in homology at {t}"
        if any(B.reduce(z) for b, d, z in cyc if d == t): return f"does not bound at its death {t}"
    return ""

def coverify(X, k, coc, p):
    """the same for cochains; on a large complex, at up to 12 filtration values besides births and deaths of long bars"""
    C = X.cells.get(k, {}); Cd = X.cells.get(k - 1, {}); bk = X.boundary.get(k, {}); up = X.boundary.get(k + 1, {}); Cu = X.cells.get(k + 1, {})
    cob = {}                                     # coboundaries of the (k-1)-cells
    for c, bd in bk.items():
        for f, y in bd.items(): cob.setdefault(f, {})[c] = y
    zs = []
    for b, d, z in coc:
        z = norm(z, p)
        if not z: return "zero cochain"
        if any(c not in C for c in z): return "unknown cell"
        if min(C[c] for c in z) != b: return "support not born with the bar"
        # the first value at which it fails to be a cocycle
        t = min((Cu[u] for u, bd in up.items() if norm({0: sum(z.get(f, 0) * y for f, y in bd.items())}, p)), default=inf)
        if t != d: return f"a cocycle up to {t}, not {d}"
        zs.append((b, d, z))
    ts = sorted(set(C.values()) | set(Cu.values()))
    if len(C) * len(ts) > 3000: ts = sorted(rng2.sample(ts, min(12, len(ts))))
    B2 = Span(p); cu = sorted(Cu, key=Cu.get); j = 0
    for t in ts:
        while j < len(cu) and Cu[cu[j]] <= t: B2.add(up[cu[j]]); j += 1
        cut = lambda v: {c: x for c, x in v.items() if C[c] <= t}
        E = Span(p)
        for e, b in Cd.items():
            if b <= t: E.add(cut(cob.get(e, {})))
        betti = sum(b <= t for b in C.values()) - len(E.piv) - len(B2.piv); alive = [z for b, d, z in zs if b <= t < d]
        if len(alive) != betti: return f"{len(alive)} cocycles alive at {t}, Betti number {betti}"
        if not all([E.add(cut(z)) for z in alive]): return f"dependent in cohomology at {t}"
    return ""

def unpack(r, k, what="cycles"):                                # [(birth, death, {cell: coefficient})]
    out = []
    for z in r[what][k]:
        cells = z["cells"]; keys = [tuple(int(v) for v in c) for c in cells] if cells.ndim == 2 else [int(c) for c in cells]
        d = dict(zip(keys, (int(x) for x in z["coefficients"])))
        assert len(d) == len(keys) and all(d.values())
        out.append((z["birth"], z["death"], d))
    return out
def positive(bars): return [(b, d) for b, d in bars if d > b]

def full_check(name, X, run, maxdim, fields=("Q", 2, 3), good_primes=(2, 3, 5, 7, 101)):
    for f in fields:
        r = run(coeff=f, cycles=True); p = 0 if f == "Q" else f
        full_cocheck(name, X, run, maxdim, f, good_primes, r)
        for k in range(min(maxdim + 1, len(r["cycles"]))):
            cyc = unpack(r, k)
            check(f"{name} {f} H{k} order", [c[:2] for c in cyc] == positive(r["barcode"][k]))
            e = verify(X, k, cyc, p); check(f"{name} {f} H{k}", not e, e)
            if f == "Q":
                check(f"{name} H{k} primitive", all(gcd(*z.values()) == 1 for _, _, z in cyc))
                cand = set(r["certificate"]["candidates"])
                for q in good_primes:              # the same integer cycles over every F_q, q not a candidate
                    if q in cand: skipped[q] += 1; continue
                    e = verify(X, k, cyc, q); check(f"{name} Q cycles mod {q} H{k}", not e, e)

def full_cocheck(name, X, run, maxdim, f, good_primes, cyc_run):
    r = run(coeff=f, cocycles=True); p = 0 if f == "Q" else f
    for k in range(min(maxdim + 1, len(r["cocycles"]))):
        coc = unpack(r, k, "cocycles")
        check(f"{name} {f} H^{k} order", [c[:2] for c in coc] == positive(r["barcode"][k]) == positive(cyc_run["barcode"][k]))
        e = coverify(X, k, coc, p); check(f"{name} {f} H^{k}", not e, e)
        if f != "Q": check(f"{name} {f} H^{k} leading 1", all(next(iter(z.values())) == 1 for _, _, z in coc)); continue
        check(f"{name} H^{k} primitive", all(gcd(*z.values()) == 1 for _, _, z in coc))
        for q in good_primes:
            if q not in r["certificate"]["candidates"]: e = coverify(X, k, coc, q); check(f"{name} Q cocycles mod {q} H^{k}", not e, e)

rng2 = random.Random(1)
rng = random.Random(20261225); npr = np.random.default_rng(20261225)
def N(n): return max(1, int(n * SCALE))

# ---- random filtered chain complexes over Z with non-unit entries ----
def nullspace(rows, n):                          # integer basis of {x: rows x = 0}
    rows = [[Fraction(x) for x in r] for r in rows]; piv = []; r = 0
    for c in range(n):
        q = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if q is None: continue
        rows[r], rows[q] = rows[q], rows[r]; f = rows[r][c]; rows[r] = [x / f for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]: g = rows[i][c]; rows[i] = [x - g * y for x, y in zip(rows[i], rows[r])]
        piv.append(c); r += 1
    out = []
    for c in range(n):
        if c in piv: continue
        v = [Fraction(0)] * n; v[c] = Fraction(1)
        for i, q in enumerate(piv): v[q] = -rows[i][c]
        m = lcm(*[x.denominator for x in v]); out.append([int(x * m) for x in v])
    return out
def random_chain_complex(a, b, c, tied):
    D1 = [[rng.choice([0, 0, 0, 1, -1, 2, -2, 3]) for _ in range(b)] for _ in range(a)]
    D2 = []; ns = nullspace(D1, b)
    for _ in range(c):
        w = [0] * b
        for v in rng.sample(ns, min(len(ns), 2)):
            m = rng.choice([1, -1, 2]); w = [x + m * y for x, y in zip(w, v)]
        D2.append(w)
    rnd = (lambda: float(rng.randint(0, 3))) if tied else rng.random
    cells = [(0, rnd(), []) for _ in range(a)]
    for j in range(b):
        f = [(i, D1[i][j]) for i in range(a) if D1[i][j]]; cells.append((1, max([cells[i][1] for i, _ in f] + [0]) + rnd() / 2, f))
    for j in range(c):
        f = [(a + i, D2[j][i]) for i in range(b) if D2[j][i]]; cells.append((2, max([cells[i][1] for i, _ in f] + [0]) + rnd() / 2, f))
    return cells
def from_cells(cells):
    X = Complex()
    for i, (k, b, f) in enumerate(cells): X.add(k, i, b, dict(f))
    return X

section = "chain complexes"
hard = cohard = None
for t in range(N(120)):
    cells = random_chain_complex(rng.randint(3, 8), rng.randint(6, 13), rng.randint(2, 8), t % 3 == 0); X = from_cells(cells)
    full_check(f"#{t}", X, lambda **a: perseus.cells(cells, **a), 2, fields=("Q", 2, 3, 5))
    if hard is None:                             # the condition on p is needed: find a candidate prime that breaks
        r = perseus.cells(cells, cycles=True)
        for q in r["certificate"]["candidates"]:
            if q < 50 and any(verify(X, k, unpack(r, k), q) for k in range(3)): hard = (t, q)
    if cohard is None:
        r = perseus.cells(cells, cocycles=True)
        for q in r["certificate"]["candidates"]:
            if q < 50 and any(coverify(X, k, unpack(r, k, "cocycles"), q) for k in range(3)): cohard = (t, q)
check("some candidate prime really fails", hard is not None and cohard is not None)

section = "tiny, tied, unit pairs"               # cancelling unit pairs first would change the pivots, and so the primes
def tiny():
    yield [(0, 0.0, []), (1, 0.0, [(0, 2)]), (1, 0.0, [(0, 1)]), (2, 1.0, [(1, 1), (2, -2)])]
    for _ in range(N(1500)):
        c = random_chain_complex(rng.randint(1, 4), rng.randint(5, 7), rng.randint(1, 5), True); yield [(k, float(b > 1), f) for k, b, f in c]
for t, cells in enumerate(tiny()): full_check(f"#{t}", from_cells(cells), lambda **a: perseus.cells(cells, **a), 2, fields=("Q",), good_primes=(2, 3, 5, 7))
r = perseus.cells(cells, cycles=True, integral=True, image=(0, 1), torsion=True); s = perseus.cells(cells, integral=True, image=(0, 1))
check("with integral outputs", r["integral"]["homology"] == s["integral"]["homology"] and r["integral"]["image"] == s["integral"]["image"] and "torsion" in r)

section = "simplicial, torsion"
RP2 = [(0, 1, 4), (0, 1, 5), (0, 2, 3), (0, 2, 5), (0, 3, 4), (1, 2, 3), (1, 2, 4), (1, 3, 5), (2, 4, 5), (3, 4, 5)]
TORUS = [tuple(sorted(((i) % 7, (i + a) % 7, (i + 3) % 7))) for i in range(7) for a in (1, 2)]
def closure(tops):                               # {simplex: birth}, births of faces = min over the tops containing them
    S = {}
    for s, b in tops:
        s = tuple(sorted(s))
        for m in range(1, len(s) + 1):
            for f in itertools.combinations(s, m): S[f] = min(S.get(f, inf), b)
    return S
for t in range(N(8)):
    for nm, T in (("RP2", RP2), ("torus", TORUS), ("RP2 v RP2", RP2 + [tuple(v + 5 for v in s) for s in RP2])):
        off = rng.choice([0, 10, -4]); tops = [(tuple(v * 3 + off for v in s), 0.0 if t == 0 else rng.random()) for s in T]   # labels with gaps
        full_check(f"{nm} #{t}", simplicial(closure(tops)), lambda **a: perseus.simplices(tops, **a), 2)
for t in range(N(10)):                           # Linial-Meshulam: complete graph, then triangles one by one
    n = rng.randint(8, 11); tri = list(itertools.combinations(range(n), 3)); rng.shuffle(tri)
    tops = [(e, 0.0) for e in itertools.combinations(range(n), 2)] + [(s, float(i + 1)) for i, s in enumerate(tri[: len(tri) * 2 // 3])]
    full_check(f"LM n={n}", simplicial(closure(tops)), lambda **a: perseus.simplices(tops, **a), 2)
S = [(0, 0, []), (1, 0, [0, 0]), (2, 1, [1, (0, [0]), 1])]                # RP^2 with one cell per dimension
X = Complex(); X.add(0, 0, 0, {}); X.add(1, 1, 0, {}); X.add(2, 2, 1, {1: 2})
full_check("simplicial set RP2", X, lambda **a: perseus.simplicial_set(S, **a), 2)

section = "big rationals"                        # int64 overflows: products of 40-bit entries along a chain
for t in range(N(6)):
    m = 6; q = [rng.randrange(1 << 39, 1 << 40) | 1 for _ in range(2 * m)]
    cells = [(1, float(i), []) for i in range(m + 1)] + [(2, 20.0 + i, [(i, q[2 * i]), (i + 1, q[2 * i + 1])]) for i in range(m)] + [(2, 40.0, [(m, 1), (0, 1)])]
    r = perseus.cells(cells, cycles=True)
    q = perseus.cells(cells, cocycles=True); check("big rationals used, cocycles", "big rationals" in q["cocycles_info"]["arithmetic"], q["cocycles_info"])
    check("big rationals used", "big rationals" in r["cycles_info"]["arithmetic"], r["cycles_info"])
    full_check(f"#{t}", from_cells(cells), lambda **a: perseus.cells(cells, **a), 2, fields=("Q", 2, 1000003))

section = "Rips"
def metrics():
    for t in range(N(6)):
        n = rng.randint(9, 14); P = npr.random((n, rng.randint(2, 4))); yield f"cloud {n}", np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    for t in range(N(6)):
        n = rng.randint(8, 13); M = np.triu(npr.random((n, n)), 1); yield f"random metric {n}", M + M.T
    for t in range(N(6)):
        n = rng.randint(8, 13); M = np.triu(npr.integers(1, 5, (n, n)).astype(float), 1); yield f"tied {n}", M + M.T
    for a, b in ((3, 4), (4, 4)):
        G = np.array(list(itertools.product(range(a), range(b))), float); yield f"grid {a}x{b}", np.abs(G[:, None] - G[None]).sum(-1)
    for n in (9, 12):                            # cycle graphs: essential classes for thresholds, long bars
        yield f"C{n}", np.array([[min((i - j) % n, (j - i) % n) for j in range(n)] for i in range(n)], float)
    G = np.array(list(itertools.product((0, 1), repeat=3)), float); yield "cube graph", np.abs(G[:, None] - G[None]).sum(-1)
    G = np.array([(s * (i == a)) for a in range(3) for s in (1, -1) for i in range(3)], float).reshape(6, 3); yield "octahedron", ((G[:, None] - G[None]) ** 2).sum(-1)
    A = npr.random((6, 2)); B = np.r_[A, A + 50]; yield "two clusters", np.sqrt(((B[:, None] - B[None]) ** 2).sum(-1))
for nm, D in metrics():
    enc = D.max(1).min()
    for thr in (None, float(np.quantile(D[D > 0], 0.45))):
        for md in (1, 2):
            X = rips_complex(D, md, enc if thr is None else thr)
            variants = [dict(engine="implicit", collapse="off"), dict(engine="lists"), dict(engine="sparse")] + ([dict(engine="implicit", collapse="on")] if md == 2 else [])
            for v in variants:
                full_check(f"{nm} thr={thr and round(thr, 3)} H<={md} {v}", X, lambda **a: perseus.rips(distances=D, maxdim=md, threshold=thr, **v, **a), md, good_primes=(2, 5))
for t in range(N(3)):                            # degree 3
    P = npr.normal(size=(10, 4)); P /= np.linalg.norm(P, axis=1)[:, None]; D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    full_check(f"S^3 cloud #{t}", rips_complex(D, 3, D.max(1).min()), lambda **a: perseus.rips(distances=D, maxdim=3, engine="implicit", **a), 3, fields=("Q", 2), good_primes=(3,))
G = np.array(list(itertools.product((0, 1), repeat=4)), float)[:8]; O4 = np.array([[0.0 if i == j else (2.0 if i // 2 == j // 2 else 1.0) for j in range(8)] for i in range(8)])
full_check("cross-polytope, S^3", rips_complex(O4, 3, 1.0), lambda **a: perseus.rips(distances=O4, maxdim=3, threshold=1.0, engine="implicit", **a), 3)
for t in range(N(4)):                            # vertex births
    n = 9; vb = [round(rng.random(), 2) for _ in range(n)]
    E = [(i, j, max(vb[i], vb[j]) + rng.random()) for i, j in itertools.combinations(range(n), 2) if rng.random() < 0.8]
    w = {(i, j): x for i, j, x in E}; S = {(i,): vb[i] for i in range(n)}
    for m in range(2, 5):
        for s in itertools.combinations(range(n), m):
            es = list(itertools.combinations(s, 2))
            if all(e in w for e in es): S[s] = max(w[e] for e in es)
    for eng in ("implicit", "lists", "sparse"): full_check(f"flag, vertex births, {eng} #{t}", simplicial(S), lambda **a: perseus.flag(E, vb, maxdim=2, engine=eng, **a), 2)

for t in range(N(3)):                            # degree 3 on neighbour lists
    P = npr.normal(size=(10, 4)); P /= np.linalg.norm(P, axis=1)[:, None]; D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); thr = 1.4
    full_check(f"S^3 cloud, lists #{t}", rips_complex(D, 3, thr), lambda **a: perseus.rips(distances=D, maxdim=3, threshold=thr, engine="lists", **a), 3, fields=("Q", 3), good_primes=(2,))

# ---- Čech and alpha: the full Čech complex by brute force, with exact smallest enclosing balls ----
section = "Cech"
def solve_exact(G, b):                            # None if singular
    n = len(G); M = [[Fraction(x) for x in r] + [Fraction(y)] for r, y in zip(G, b)]
    for c in range(n):
        q = next((i for i in range(c, n) if M[i][c]), None)
        if q is None: return None
        M[c], M[q] = M[q], M[c]; f = M[c][c]; M[c] = [x / f for x in M[c]]
        for i in range(n):
            if i != c and M[i][c]: g = M[i][c]; M[i] = [x - g * y for x, y in zip(M[i], M[c])]
    return [r[-1] for r in M]
def enclosing(P):                                 # squared radius: the least circumball of a subset that holds all
    dot = lambda u, v: sum(a * b for a, b in zip(u, v)); best = None
    for w in range(1, min(len(P), len(P[0]) + 1) + 1):
        for S in itertools.combinations(P, w):
            U = [[a - b for a, b in zip(q, S[0])] for q in S[1:]]
            x = solve_exact([[2 * dot(u, v) for v in U] for u in U], [dot(u, u) for u in U])
            if x is None: continue
            c = [S[0][i] + sum(l * u[i] for l, u in zip(x, U)) for i in range(len(S[0]))]; r = sum((a - b) ** 2 for a, b in zip(c, S[0]))
            if (best is None or r < best) and all(sum((a - b) ** 2 for a, b in zip(c, q)) <= r for q in P): best = r
    return best
def cech_complex(P, maxdim):                      # duplicates: the engines keep the first copy
    Q = [[Fraction(float(x)) for x in p] for p in P]; ids = [i for i in range(len(Q)) if Q[i] not in Q[:i]]
    return simplicial({s: float(enclosing([Q[i] for i in s])) for k in range(1, maxdim + 3) for s in itertools.combinations(ids, k)})
def cech_check(name, P, maxdim, engine):
    X = cech_complex(P, maxdim); vals = np.array(sorted({b for c in X.cells.values() for b in c.values()}))
    def snap(x):
        if x == inf: return x
        v = float(vals[np.argmin(np.abs(vals - x))]); assert abs(v - x) <= 1e-9 * max(v, 1e-300), (name, x, v); return v
    for f in ("Q", 2, 3):
        r = perseus.cech(P, maxdim=maxdim, scale="squared", engine=engine, coeff=f, cycles=True); plain = perseus.cech(P, maxdim=maxdim, scale="squared", engine=engine, coeff=f)
        for k in range(len(r["cycles"])):
            cyc = unpack(r, k); close = lambda A, B: len(A) == len(B) and all(a == b or abs(a - b) <= 1e-9 * abs(b) for u, v in zip(A, B) for a, b in zip(u, v))
            check(f"{name} {engine} {f} H{k} bars", [c[:2] for c in cyc] == positive(r["barcode"][k]) and close(sorted(map(tuple, positive(r["barcode"][k]))), sorted(map(tuple, positive(plain["barcode"][k])))))
            cyc = [(snap(b), snap(d), z) for b, d, z in cyc]
            for q in (0, 2, 3, 5) if f == "Q" else (f,):
                if q and f == "Q" and q in r["certificate"]["candidates"]: skipped[q] += 1; continue
                e = verify(X, k, cyc, q); check(f"{name} {engine} {f} mod {q} H{k}", not e, e)
            check(f"{name} {engine} {f} H{k} normal", all(next(iter(z.values())) > 0 and (gcd(*z.values()) == 1 if f == "Q" else next(iter(z.values())) == 1) for _, _, z in cyc))
def cloud(kind, n, d):
    if kind == "uniform": return npr.random((n, d))
    if kind == "grid": return npr.integers(0, 3, (n, d)).astype(float)          # ties, duplicates, cospherical points
    t = npr.random(n) * 2 * np.pi; Y = npr.normal(size=(n, d)) * 0.02; Y[:, 0] += np.cos(t); Y[:, 1] += np.sin(t); return Y
for rep in range(N(3)):
    for kind in ("uniform", "grid", "circle"):
        for d, md, n, engines in ((2, 1, 9, ("auto", "plane", "edges", "delaunay", "explicit")), (3, 2, 8, ("auto", "edges", "delaunay", "explicit")), (4, 3, 7, ("auto", "delaunay", "explicit")),
                                  (5, 1, 9, ("auto", "delaunay")), (6, 2, 8, ("auto", "lazy")), (8, 3, 7, ("auto",))):
            P = cloud(kind, n, d)
            for e in engines:
                m = 1 if e == "edges" else md
                try: cech_check(f"{kind} {n} R^{d} #{rep}", P, m, e)
                except RuntimeError as ex:
                    if "affinely span" not in str(ex): raise
# torsion: points whose Čech complex passes through a projective plane (the certificate names 2; the cycles stay right)
RPV = np.array([[1, 1, 0, 0, 0, 0], [0, 1, 1, 0, 0, 0], [0, 0, 1, 1, 0, 0], [0, 0, 0, 1, 1, 0], [0, 0, 0, 0, 1, 1], [1, 0, 0, 0, 0, 1]], float)
cech_check("octahedral", RPV, 2, "auto")
# larger clouds: every cycle closes and is born with its bar, all engines agree on the bars
def closes(z, k):
    dz = Counter()
    for s, x in z.items():
        for i in range(len(s)): dz[s[:i] + s[i + 1:]] += (-1) ** i * x
    return k == 0 or not any(dz.values())
for kind, n, d, md in (("uniform", 400, 2, 1), ("uniform", 200, 3, 2), ("circle", 300, 6, 1), ("uniform", 60, 4, 3), ("uniform", 30, 7, 2)):
    P = cloud(kind, n, d); r = perseus.cech(P, maxdim=md, cycles=True); Q = [[Fraction(float(x)) for x in p] for p in P]
    for k in range(md + 1):
        cyc = unpack(r, k); check(f"{kind} {n} R^{d} H{k} closes", all(closes(z, k) for _, _, z in cyc))
        some = rng.sample(cyc, min(8, len(cyc)))
        check(f"{kind} {n} R^{d} H{k} birth", all(abs(max(enclosing([Q[i] for i in s]) for s in z) - Fraction(b) ** 2) <= 1e-9 * b * b for b, _, z in some))
r = perseus.cech(cloud("circle", 200, 5), maxdim=1, cycles=[1], cycle_min_length=0.3); check("one long loop", len(r["cycles"][1]) == 1 and not r["cycles"][0])
try: perseus.cech(cloud("circle", 20, 5), cocycles=True); check("cocycles refused", False)
except ValueError: check("cocycles refused", True)

section = "interface"
P = npr.random((40, 2)); D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
r = perseus.rips(P, maxdim=1, cycles=True, cycle_min_length=0.05); full = positive(r["barcode"][1])
check("min length", [c[:2] for c in unpack(r, 1)] == [x for x in full if x[1] - x[0] >= 0.05])
check("off by default", "cycles" not in perseus.rips(P, maxdim=1))
base = perseus.rips(P, maxdim=2); r = perseus.rips(P, maxdim=2, cycles=True)
check("barcode unchanged", all(np.array_equal(a, b) for a, b in zip(base["barcode"], r["barcode"])))
for bad in (dict(mode="fast"), dict(cycle_min_length=-1.0)):
    try: perseus.rips(P, cycles=True, **bad); check(f"rejects {bad}", False)
    except ValueError: check(f"rejects {bad}", True)
r = perseus.cells([], cycles=True); check("empty complex", all(len(x) == 0 for x in r["cycles"]))
r = perseus.rips(np.zeros((1, 2)), cycles=True); check("one point", [z for z in unpack(r, 0)] == [(0.0, inf, {(0,): 1})])

section = "the checker rejects wrong cycles"
killed = Counter()
for t in range(N(30)):
    n = 10; M = np.triu(npr.random((n, n)), 1); M = M + M.T; X = rips_complex(M, 1, M.max(1).min())
    cyc = unpack(perseus.rips(distances=M, maxdim=1, cycles=True), 1)
    if len(cyc) < 2: continue
    assert not verify(X, 1, cyc, 0)
    i, j = rng.sample(range(len(cyc)), 2); b, d, z = cyc[i]; e = rng.choice(sorted(z))
    def without(z, e): return {k: v for k, v in z.items() if k != e}
    muts = {"dropped cell": (b, d, without(z, e)), "wrong sign": (b, d, {**z, e: -z[e]}), "another bar's cycle": (b, d, cyc[j][2]),
            "born too late": (b * 0.999, d, z), "wrong death": (b, d + 1e-6, z), "zero": (b, d, {})}
    for nm, m in muts.items(): killed[nm, bool(verify(X, 1, cyc[:i] + [m] + cyc[i + 1:], 0))] += 1
for (nm, k), c in sorted(killed.items()): check(f"{nm}: {c}", k)

if os.path.exists(PERSEUS) and "--cycles" in subprocess.run([PERSEUS, "--help"], capture_output=True, text=True).stdout:
    section = "command line"
    T = tempfile.mkdtemp(prefix="p6cyc_")
    def cli(*a, what="cycles"):
        q = subprocess.run([PERSEUS, *a, "--" + what, "--print", "json"], capture_output=True, text=True, timeout=300)
        assert q.returncode == 0, q.stderr
        return json.loads(q.stdout)
    def same(name, j, r, what="cycles"):
        a = [[(z["birth"], inf if z["death"] is None else z["death"], [tuple(c) if isinstance(c, list) else c for c in z["cells"]], z["coefficients"]) for z in d] for d in j[what]]
        b = [[(z["birth"], z["death"], [tuple(map(int, c)) if np.ndim(c) else int(c) for c in z["cells"]], [int(x) for x in z["coefficients"]]) for z in d] for d in r[what]]
        close = lambda x, y: x == y or abs(x - y) <= 1e-8 * max(1, abs(x))
        check(name, len(a) == len(b) and all(len(x) == len(y) and all(close(u[0], v[0]) and close(u[1], v[1]) and u[2:] == v[2:] for u, v in zip(x, y)) for x, y in zip(a, b)))
    np.savetxt(T + "/p.txt", P, fmt="%.17g")
    for md in ("1", "2"):
        for c in ("Q", "3"): same(f"points H<={md} {c}", cli("points", T + "/p.txt", "--maxdim", md, "--coeff", c), perseus.rips(P, maxdim=int(md), coeff=c, cycles=True))
        for c in ("Q", "3"): same(f"points H^<={md} {c}", cli("points", T + "/p.txt", "--maxdim", md, "--coeff", c, what="cocycles"), perseus.rips(P, maxdim=int(md), coeff=c, cocycles=True), "cocycles")
    with open(T + "/s.txt", "w") as fh:
        for i, s in enumerate(RP2): fh.write(" ".join("abcdef"[v] for v in s) + f" {i}\n")
    j = cli("simplices", T + "/s.txt"); r = perseus.simplices([(s, float(i)) for i, s in enumerate(RP2)], cycles=True)
    lab = "abcdef"
    for k in range(3):
        cyc = [(z["birth"], inf if z["death"] is None else z["death"], {}) for z in j["cycles"][k]]
        for (b, d, v), z in zip(cyc, j["cycles"][k]):
            for c, x in zip(z["cells"], z["coefficients"]):
                # the file names vertices in order of appearance; the sign follows the order written
                w = [lab.index(q) for q in c]; sg = 1
                for a1, b1 in itertools.combinations(range(len(w)), 2): sg = -sg if w[a1] > w[b1] else sg
                v[tuple(sorted(w))] = sg * x
        e = verify(simplicial(closure([(s, float(i)) for i, s in enumerate(RP2)])), k, cyc, 0); check(f"simplices with names H{k}", not e, e)
    for md, e in (("1", "auto"), ("2", "auto"), ("1", "edges")):
        for c in ("Q", "3"): same(f"cech H<={md} {c} {e}", cli("points", T + "/p.txt", "--filtration", "cech", "--maxdim", md, "--coeff", c, "--engine", e), perseus.cech(P, maxdim=int(md), coeff=c, cycles=True, engine=e))
    q = subprocess.run([PERSEUS, "points", T + "/p.txt", "--cocycles", "--filtration", "cech"], capture_output=True, text=True)
    check("cech cocycles: refused", q.returncode != 0 and "--cocycles" in q.stderr, q.stderr)
    q = subprocess.run([PERSEUS, "points", T + "/p.txt", "--cycles"], capture_output=True, text=True); check("text output", "cycles in degree 1" in q.stdout)

for s in dict.fromkeys(k for k, _ in results): print(f"{s}: {results[s, True]} passed, {results[s, False]} failed")
print("primes skipped as candidates:", dict(skipped))
print("rejected mutants:", dict(Counter({nm: c for (nm, k), c in killed.items() if k})))
sys.exit(1 if failures else 0)
