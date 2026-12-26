# python3 vs_velocech.py VELOCECH_DIR "kind n d maxdim" ... : Perseus vs Veločech (Bjerkevik, Giunti, Schenfisch,
# Scolamiero; github.com/bjerkevik/velocech) on Čech persistence. Whole commands, process start and files included,
# one thread each (BENCH_THREADS=N: N each), medians of 3 runs (one run above 60 s), a 6.5 GB address-space cap. The F_2 barcodes are compared bar for bar.
# VELOCECH_DIR holds the programs 'velocech' and 'velocech_all_degrees', built with g++ -O3 -march=native -fopenmp;
# on Linux their type 'index' clashes with index() of <strings.h> and has to be renamed first:
#   sed -i -E 's/\bindex\b/velo_index/g' *.cpp *.h
import sys, os, subprocess, json, time, resource
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gen import data
PERSEUS = os.path.join(HERE, '..', '..', 'perseus'); V = sys.argv[1]; CAP = int(6.5 * (1 << 30)); LIMIT = 600
THREADS = os.environ.get('BENCH_THREADS', '1')     # for both programs; rows with more than one go to vs_velocech_t<N>.json
def points(kind, n, d):
    if kind == 'sphere2':                 # a 2-sphere in R^3, rotated into R^d, noise 0.005: one long bar in H2
        r = np.random.default_rng(1); s = r.normal(size=(n, 3)); s /= np.linalg.norm(s, axis=1)[:, None]
        X = np.c_[s, np.zeros((n, d - 3))]; Q, _ = np.linalg.qr(r.normal(size=(d, d))); return X @ Q + 0.005 * r.normal(size=(n, d))
    if kind != 'torus3': return data(kind, n, d)
    # the setting of the Veločech paper: a torus in R^3, padded to R^d and rotated, noise 0.05 in every coordinate
    r = np.random.default_rng(1); a, b = r.random((2, n)) * 2 * np.pi; X = np.zeros((n, d))
    X[:, 0], X[:, 1], X[:, 2] = (2 + np.cos(b)) * np.cos(a), (2 + np.cos(b)) * np.sin(a), np.sin(b)
    Q, _ = np.linalg.qr(r.normal(size=(d, d))); return X @ Q + 0.05 * r.normal(size=(n, d))
def once(cmd):
    t = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=dict(os.environ, OMP_NUM_THREADS=THREADS), preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP)))
    while True:
        pid, st, ru = os.wait4(p.pid, os.WNOHANG)
        if pid: p.returncode = st; return time.perf_counter() - t, ru.ru_maxrss / 1e6, st
        if time.perf_counter() - t > LIMIT: p.kill(); os.wait4(p.pid, 0); return None, None, -1
        time.sleep(0.001)
def run(cmd):
    R = []
    for _ in range(3):
        R.append(once(cmd))
        if R[-1][2] != 0: return ('over %d s' % LIMIT if R[-1][0] is None else 'failed'), None
        if R[-1][0] > 60: break
    return sorted(r[0] for r in R)[len(R) // 2], max(r[1] for r in R)
def arr(rows): M = np.array(rows, dtype=float).reshape(-1, 2); M = M[M[:, 1] > M[:, 0]]; return M
def same(A, B):                       # equal as multisets up to 1e-9 relative
    if len(A) != len(B): return False
    if not len(A): return True
    order = lambda M: M[np.lexsort((M[:, 1], M[:, 0]))]
    A, B = order(A), order(B)
    if np.all((A == B) | (np.abs(A - B) <= 1e-9 * np.abs(B))): return True
    from collections import Counter
    v = np.unique(np.concatenate([A.ravel(), B.ravel()])); f = np.isfinite(v); w = v[f]; lab = np.cumsum(np.r_[0, np.diff(w) > 1e-9 * np.abs(w[1:])]); m = dict(zip(w, lab)); m[np.inf] = -1
    return Counter((m[a], m[b]) for a, b in A) == Counter((m[a], m[b]) for a, b in B)
JS = os.path.join(HERE, 'vs_velocech.json' if THREADS == '1' else f'vs_velocech_t{THREADS}.json'); out = json.load(open(JS)) if os.path.exists(JS) else {}
for spec in sys.argv[2:]:
    kind, n, d, md = spec.split(); n, d, md = int(n), int(d), int(md); X = points(kind, n, d)
    f = '/tmp/vv.txt'; np.savetxt(f, X, fmt='%.17g'); open(f + 'v', 'w').write(f'{d}\n' + open(f).read())
    base = [PERSEUS, 'points', f, '/tmp/vvp', '--filtration', 'cech', '--scale', 'squared', '--maxdim', str(md), '--threads', THREADS]
    q = run(base); f2 = run(base + ['--coeff', '2'])
    ve = run([os.path.join(V, 'velocech'), f + 'v', '/tmp/vvv'] if md == 1 else [os.path.join(V, 'velocech_all_degrees'), f + 'v', '/tmp/vvv', '--maxdim', str(md)])
    ok = None
    if ve[1] is not None and f2[1] is not None:
        L = [l.split() for l in open('/tmp/vvv')]; ok = True
        for k in range(1, md + 1):
            B = arr([(float(w[-2]) / 4, float(w[-1]) / 4) for w in L if md == 1 or int(w[0]) == k])
            A = arr([(float(w[0]), float('inf') if w[1] in ('inf', '-1') else float(w[1])) for w in (l.split() for l in open(f'/tmp/vvp_{k}.txt'))])
            ok = ok and same(A, B)
    out[spec] = dict(perseus_Q=q, perseus_F2=f2, velocech=ve, same_barcode=ok); print(spec, json.dumps(out[spec]), flush=True)
    json.dump(out, open(JS, 'w'), indent=1)
