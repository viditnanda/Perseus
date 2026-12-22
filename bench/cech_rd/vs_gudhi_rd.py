# python3 vs_gudhi_rd.py "kind n d maxdim" ... : Perseus (command line) vs GUDHI's alpha complex in R^d.
# Each run in its own process with a 6.5 GB address-space cap, one thread. GUDHI is timed in-process
# (AlphaComplex + simplex tree + persistence, F_2); Perseus as a command (process start and reading the
# file included), over F_2 and over Q (proved certificate, the default). The F_2 barcodes are compared with
# GUDHI's exact mode where that finishes.
import numpy as np, sys, os, time, subprocess, json, resource
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gen import data
PERSEUS = os.path.join(HERE, '..', '..', 'perseus')
CAP = int(6.5 * (1 << 30))
def limited(): resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))
GUDHI = r'''
import sys, time, numpy as np, gudhi, resource
X = np.loadtxt(sys.argv[1]); md = int(sys.argv[2]); prec = sys.argv[3]
t0 = time.perf_counter(); st = gudhi.AlphaComplex(points=X, precision=prec).create_simplex_tree()
if md + 1 < X.shape[1]: st.prune_above_dimension(md + 1)
st.compute_persistence(homology_coeff_field=2); t = time.perf_counter() - t0
with open(sys.argv[4], 'w') as f:
    for k in range(md + 1):
        for b, d in st.persistence_intervals_in_dimension(k): f.write(f"{k} {float(b)!r} {float(d)!r}\n")
print(f"{t:.3f} {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f}")
'''
def run(cmd, timeout=1800):
    t0 = time.perf_counter()
    try: p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, preexec_fn=limited)
    except subprocess.TimeoutExpired: return None, 'timeout'
    return p, time.perf_counter() - t0
def gudhi_run(txt, md, prec):
    p, t = run([sys.executable, '-c', GUDHI, txt, str(md), prec, f'/tmp/vgr_g_{prec}.txt'])
    if p is None: return 'timeout', None
    if p.returncode != 0: return ('out of memory' if 'MemoryError' in p.stderr or p.returncode < 0 or 'bad_alloc' in p.stderr else 'failed'), None
    secs, gb = p.stdout.split()
    bars = {}
    for l in open(f'/tmp/vgr_g_{prec}.txt'):
        k, b, d = l.split(); bars.setdefault(int(k), []).append((float(b), float(d)))
    return f"{float(secs):.2f} s / {float(gb):.2f} GB", bars
def perseus_run(txt, md, coeff):
    cmd = [PERSEUS, 'points', txt, '/tmp/vgr_p', '--filtration', 'cech', '--scale', 'squared', '--maxdim', str(md), '--threads', '1', '--stats']
    if coeff != 'Q': cmd += ['--coeff', coeff]
    p, t = run(['/usr/bin/env', 'bash', '-c', 'exec "$@"', '_'] + cmd)
    if p is None: return 'timeout', None, ''
    if p.returncode != 0: return 'failed', None, p.stderr[-200:]
    import re
    eng = ' -> '.join(re.findall(r'engine (delaunay|lazy|explicit)', p.stderr))
    bars = {}
    for k in range(md + 1):
        fn = f'/tmp/vgr_p_{k}.txt'
        if os.path.exists(fn):
            for l in open(fn):
                b, d = l.split()[:2]; bars.setdefault(k, []).append((float(b), float('inf') if d in ('inf', '-1') else float(d)))
    return f"{t:.2f} s", bars, eng
def same(A, B, md):
    for k in range(md + 1):
        a = [x for x in A.get(k, []) if not x[1] <= x[0]]; b = [x for x in B.get(k, []) if not x[1] <= x[0]]
        vals = sorted(set(v for x in a + b for v in x if np.isfinite(v))); rep = {}; cur = None
        for v in vals:
            if cur is None or v - cur > 1e-9 * max(abs(v), 1e-300): cur = v
            rep[v] = cur
        f = lambda v: rep[v] if np.isfinite(v) else v
        if Counter((f(x), f(y)) for x, y in a) != Counter((f(x), f(y)) for x, y in b): return False
    return True
out = {}
for spec in sys.argv[1:]:
    kind, n, d, md = spec.split(); n, d, md = int(n), int(d), int(md)
    X = data(kind, n, d); txt = f'/tmp/vgr_{kind}_{n}_{d}.txt'; np.savetxt(txt, X, fmt='%.17g')
    row = {}
    GB = {}
    for prec in ('fast', 'safe', 'exact'): row['gudhi ' + prec], GB[prec] = gudhi_run(txt, md, prec)
    G = GB['exact']
    for prec in ('fast', 'safe'):
        if G is not None and GB[prec] is not None: row[f'GUDHI {prec} = exact'] = 'yes' if same(GB[prec], G, md) else 'NO'
    row['perseus Q'], _, eng = perseus_run(txt, md, 'Q')
    row['perseus F2'], P, _ = perseus_run(txt, md, '2')
    row['engine'] = eng
    row['F2 = GUDHI exact'] = 'not checked' if G is None or P is None else ('yes' if same(P, G, md) else 'NO')
    out[spec] = row; print(spec, row, flush=True)
json.dump(out, open('/tmp/vs_gudhi_rd.json', 'w'), indent=1)
