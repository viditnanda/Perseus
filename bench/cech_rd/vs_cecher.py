# python3 vs_cecher.py : Perseus (lazy / explicit / Delaunay routes) vs Cecher, same rounded inputs, F_2
import numpy as np, sys, os, time, subprocess, re, json, resource
from collections import Counter
sys.path.insert(0, '/home/claude/protod'); from gen import data, write
CECHER = '/home/claude/ext/cecher/build_native/cecher'
P = '/home/claude/protod'
def run(cmd, timeout):
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (6 << 30, 6 << 30)))
    try: out, err = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        p.kill(); p.communicate(); return None
    _, status, ru = os.wait4(p.pid, 0) if False else (None, p.returncode, resource.getrusage(resource.RUSAGE_CHILDREN))
    return dict(secs=time.perf_counter() - t0, rc=p.returncode, out=out, err=err)
def peak():
    return resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6
def cecher_bars(out, md):
    bars = {k: [] for k in range(md + 1)}; k = None
    for line in out.splitlines():
        m = re.search(r'intervals in dim (\d+)', line)
        if m: k = int(m.group(1)); continue
        m = re.match(r'\s*\[([^,]+),([^)]*)\)', line)
        if m and k is not None and k <= md:
            b = float(m.group(1)); e = m.group(2).strip(); e = float('inf') if e == '' else float(e)
            bars[k].append((b, e))
    return bars
def our_bars(prefix, md):
    out = {}
    for k in range(md + 1):
        fn = f"{prefix}_{k}.txt"
        A = [] if not (os.path.exists(fn) and os.path.getsize(fn)) else [tuple((float('inf') if v in ('inf', '-1') else float(v)) for v in l.split()[:2]) for l in open(fn) if l.strip() and not l.startswith('#')]
        out[k] = [(a, b) for a, b in A if not b <= a]
    return out
def same(A, B, tol=6e-6):
    # bar-by-bar matching: each bar of A to an unused bar of B whose birth and death agree to 'tol'
    import bisect
    A = sorted(x for x in A if x[1] > x[0]); B = sorted(x for x in B if x[1] > x[0])
    close = lambda u, v: (u == v) if not (np.isfinite(u) and np.isfinite(v)) else abs(u - v) <= tol * max(abs(u), abs(v)) + 1e-7
    births = [b[0] for b in B]; used = [False] * len(B); miss = 0
    for a in A:
        lo = bisect.bisect_left(births, a[0] - tol * abs(a[0]) - 1e-7); hit = False
        best = -1; bd = None
        for j in range(lo, len(B)):
            if B[j][0] > a[0] + tol * abs(a[0]) + 1e-7: break
            if not used[j] and close(a[1], B[j][1]):
                dd = 0 if not np.isfinite(a[1]) else abs(a[1] - B[j][1])
                if bd is None or dd < bd: best, bd = j, dd
        if best >= 0: used[best] = True; hit = True
        miss += (not hit) and not (np.isfinite(a[1]) and a[1] - a[0] <= 2 * tol * max(abs(a[0]), 1e-12) + 1e-7)
    return miss == 0 and all(used), miss, used.count(False)
specs = [s.split() for s in sys.argv[1:]]
res = json.load(open('/tmp/vs_cecher.json')) if os.path.exists('/tmp/vs_cecher.json') else {}
for kind, n, d, md in specs:
    n, d, md = int(n), int(d), int(md); key = f"{kind}|{n}|{d}|H{md}"
    X = np.round(data(kind, n, d), 6); txt = f"/tmp/vc_{kind}_{n}_{d}.txt"; np.savetxt(txt, X, fmt='%.6f'); fb = txt.replace('.txt', '.bin'); write(fb, X)
    row = {}
    cfile = f"/tmp/vc_cecher_{kind}_{n}_{d}_{md}.out"
    if os.path.exists(cfile) and key in res and 'cecher' in res[key]:      # reuse an earlier Cecher run
        row['cecher'] = res[key]['cecher']; out = open(cfile).read(); cb = cecher_bars(out, md) if out else None
    else:
        r = run([CECHER, txt, '--dim', str(md)], 900)
        row['cecher'] = 'timeout' if r is None else (f"{r['secs']:.2f}" if r['rc'] == 0 else f"failed rc={r['rc']}")
        cb = cecher_bars(r['out'], md) if r and r['rc'] == 0 else None
        open(cfile, 'w').write(r['out'] if r and r['rc'] == 0 else '')
    PB = '/home/claude/perseus/perseus'
    engines = [('perseus F2', [PB, 'points', txt, '/tmp/vc_a', '--filtration', 'cech', '--maxdim', str(md), '--coeff', '2', '--stats', '--threads', '1']),
               ('perseus Q', [PB, 'points', txt, '/tmp/vc_q', '--filtration', 'cech', '--maxdim', str(md), '--stats', '--threads', '1'])]
    for name, cmd in engines:
        pre = cmd[3]
        for k in range(md + 1):
            fn = f"{pre}_{k}.txt"
            if os.path.exists(fn): os.remove(fn)
        r = run(cmd, 900)
        if r is None: row[name] = 'timeout'; continue
        if r['rc'] != 0: row[name] = f"failed rc={r['rc']}"; continue
        ob = our_bars(pre, md); s = f"{r['secs']:.2f}"
        if cb is not None and 'F2' in name:
            chk = [same(ob[k], cb[k]) for k in range(md + 1)]; ok = all(c[0] for c in chk); s += '' if ok else ' (DIFFERS ' + ';'.join(f'H{k}:{len(ob[k])}/{len(cb[k])} miss {c[1]},{c[2]}' for k, c in enumerate(chk)) + ')'
        m = re.findall(r'engine (delaunay|lazy|explicit)', r['err']); row[name] = s + (' [' + ' -> '.join(m) + ']' if m else '')
    res[key] = row; json.dump(res, open('/tmp/vs_cecher.json', 'w'), indent=1)
    print(key, row, flush=True)
