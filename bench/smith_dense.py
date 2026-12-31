"""Dense integral Smith forms: Perseus (zlin::invariant_factors, smith.hpp) against FLINT (python-flint).

  python3 bench/smith_dense.py [--out bench/smith_dense.json] [--old PATH]

1. Blocks. bench/smith/T*_d2.txt.gz are the d_2 blocks that Perseus's algebraic Morse reduction leaves on random
   Q-acyclic 2-complexes (bench/smith/make_complex.py): square, full rank, entries of 23-33 bits, one huge invariant
   factor. Perseus's time (best of 3, one thread) against FLINT's fmpz_mat_snf, its determinant and one rational
   solve (best of 3 each); the invariant factors must agree exactly, or the script fails.
2. Command line. `perseus cells K.cells --integral` on complexes from make_complex.py (seed 1), where every cell is
   born at 0, so the barcodes and bad primes are derived from the Smith forms. With --old PATH, the same run of
   another perseus executable (say the one before this change) is timed too and its output must agree.

Needs ./perseus (make), g++, pip install python-flint.
"""
import gzip, json, os, subprocess, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
PERSEUS = os.environ.get("PERSEUS", os.path.join(ROOT, "perseus"))
TMP = tempfile.mkdtemp()
args = sys.argv[1:]
OUT = args[args.index("--out") + 1] if "--out" in args else os.path.join(HERE, "smith_dense.json")
OLD = args[args.index("--old") + 1] if "--old" in args else None

import flint

def best(f, reps=3):
    t = 1e30
    for _ in range(reps):
        t0 = time.perf_counter(); r = f(); t = min(t, time.perf_counter() - t0)
    return r, t

drv = os.path.join(TMP, "smith_dense")
subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-I" + os.path.join(ROOT, "include"), os.path.join(HERE, "smith_dense.cpp"), "-o", drv], check=True)

rows = []
for name in ["T80", "T100", "T120", "T150"]:
    txt = gzip.open(os.path.join(HERE, "smith", name + "_d2.txt.gz"), "rt").read()
    path = os.path.join(TMP, name + ".txt"); open(path, "w").write(txt)
    P = json.loads(subprocess.run([drv, path, "3"], capture_output=True, text=True, check=True).stdout)
    lines = [list(map(int, l.split())) for l in txt.split("\n")[1:] if l.strip()]
    A = flint.fmpz_mat(lines)
    S, ts = best(A.snf)
    F = [str(abs(int(S[i, i]))) for i in range(min(A.nrows(), A.ncols())) if abs(int(S[i, i])) > 1]
    _, td = best(A.det)
    b = flint.fmpz_mat([[(7 * i + 3) % 199 - 99] for i in range(A.nrows())])
    _, tx = best(lambda: A.solve(b))
    if F != P["factors"]:
        sys.exit(f"{name}: invariant factors differ: perseus {P['factors']} flint {F}")
    row = {"block": name, "size": f"{P['m']}x{P['n']}", "torsion_bits": [int(x).bit_length() for x in F],
           "perseus_s": round(P["seconds"], 4), "flint_snf_s": round(ts, 4), "flint_det_s": round(td, 4), "flint_solve_s": round(tx, 4),
           "speedup_vs_flint_snf": round(ts / P["seconds"], 1), "perseus_stages": P["stages"]}
    rows.append(row)
    print(json.dumps(row), flush=True)

cli = []
gen = os.path.join(TMP, "hypertree")
subprocess.run(["g++", "-O3", "-march=native", os.path.join(HERE, "smith", "hypertree.cpp"), "-o", gen], check=True)
for N in [80, 100, 120, 150]:
    cells = os.path.join(TMP, f"K{N}.cells")
    # make_complex.py looks for hypertree next to itself: run a copy from the temporary directory
    mk = os.path.join(TMP, "make_complex.py")
    open(mk, "w").write(open(os.path.join(HERE, "smith", "make_complex.py")).read())
    subprocess.run([sys.executable, "-I", mk, str(N), "1", cells], check=True, capture_output=True)
    def run(exe):
        t0 = time.perf_counter()
        r = subprocess.run([exe, "cells", cells, "--integral", "--print", "json"], capture_output=True, text=True, check=True)
        return json.loads(r.stdout), time.perf_counter() - t0
    J, t = run(PERSEUS)
    row = {"complex": f"make_complex.py {N} 1", "cells": sum(1 for _ in open(cells)), "torsion_bits": [int(x).bit_length() for g in J["integral_homology"] for x in g["torsion"]],
           "bad_primes": len(J["bad_primes"]), "perseus_s": round(t, 3)}
    if OLD:
        J0, t0 = run(OLD)
        keys = ["barcode", "integral_homology", "bad_prime_barcodes", "proof", "complete"]
        bp = lambda j: [(x["p"], x["first_degree"], x.get("every_prime_factor_of", False), x["only_over_Fp"], x["only_over_Q"]) for x in j["bad_primes"]]
        if any(J[k] != J0[k] for k in keys) or bp(J) != bp(J0):
            sys.exit(f"K{N}: output differs from {OLD}")
        row["old_s"] = round(t0, 3)
    cli.append(row)
    print(json.dumps(row), flush=True)

json.dump({"blocks": rows, "command_line": cli, "threads": 1,
           "machine": open("/proc/cpuinfo").read().split("model name")[1].split("\n")[0].strip(": ") if os.path.exists("/proc/cpuinfo") else ""},
          open(OUT, "w"), indent=1)
print("wrote", OUT)
