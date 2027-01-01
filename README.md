# Perseus 6

Persistent homology **over Q, with a certificate of every prime p for which the F_p barcode is different**, or over any prime field.

One run gives you:

* the rational barcode,
* the complete list of *bad primes* — the p for which F_p coefficients give a different barcode — and, for each, exactly which intervals change,
* the exact rational values of all non-unit pivots, which explain where the torsion lives.

Beyond simplicial and cubical complexes, Perseus 6 takes filtered simplicial sets, nerves of finite categories and arbitrary filtered chain complexes over Z, and returns integral information: the torsion of the homology, the image of H_*(K_s; Z) → H_*(K_t; Z), the F_p barcode of every bad prime, and the torsion of H_q(K_t; Z) at every step of a filtration (for instance along a Linial–Meshulam process; see [Torsion along a filtration](#torsion-along-a-filtration)). It computes magnitude homology of graphs over Z, torsion included, and handles chain complexes over the Laurent ring Z[t, t^-1] (infinite cyclic covers, Novikov homology). For point clouds in R³ it computes Čech and alpha persistence (in R³ the two have the same barcode) from its own exact Delaunay triangulation, with the Q certificate. The Čech barcode depends on the field more often than one might guess: for 100,000 uniform random points in the unit cube, 2 is a bad prime (three H1 bars change). See [Čech and alpha persistence of point clouds](#čech-and-alpha-persistence-of-point-clouds). For finite solvable groups it computes H_*(G; Z) exactly and the mod-p cohomology ring (dimensions, minimal generators, products) from a polycyclic presentation, through the Anick resolution rather than the bar construction. See [Chain complexes over Z and beyond](#chain-complexes-over-z-and-beyond).

The Q reduction is exact, so the certificate is a proof: int64 arithmetic while it fits, at about the cost of an F_p run, and exact big rationals in degrees where it overflows, as on torsion-heavy inputs. `--mode fast` runs modulo random 62-bit primes instead and reports a rigorous bound on the probability of error; it is not a proof, and says so. See [docs/CERTIFICATE.md](docs/CERTIFICATE.md).

Perseus 6 is a rewrite from scratch. It does not read the old Perseus 4/5 input formats directly; `tools/convert_legacy.py` turns old files into new ones (see [Old Perseus files](#old-perseus-files)).

**New to Perseus?** [`examples/`](examples/README.md) has twelve short examples, each as a shell script and as a Python script, from point clouds and images to integral homology, magnitude homology and finite groups. What changed since 6.0 is in [CHANGELOG.md](CHANGELOG.md).

## Install

Executables for Linux, macOS and Windows are attached to each [GitHub release](https://github.com/viditnanda/perseus/releases); the Python module is `pip install perseus-tda` (Linux, macOS and Windows; no compiler needed). Then try `sh examples/cli/01_point_cloud.sh` or `python3 examples/python/01_point_cloud.py`.

## Build

```
make                 # builds ./perseus (C++17 with 128-bit integers: g++ or clang; MinGW-w64 on Windows)
make test            # differential tests (needs Ripser / Perseus 5 / p2ref; skips what is missing)
make test-chain      # chain complexes over Z, simplicial sets, magnitude homology, Laurent coefficients
make test-pcgroup    # finite groups: integral homology and mod-p cohomology rings (pc groups and the Sylow route)
make test-cech       # Čech / alpha in R^3 and R^d against a brute-force Čech complex, degenerate inputs included
make examples        # runs every example in examples/ (the Python ones need the module)
cd python && pip install --no-build-isolation .   # Python module `perseus` (needs pybind11, numpy, 2.5 GB of memory; PERSEUS_BUILD_JOBS=1 if it runs out)
```

## Quick start

```
perseus points cloud.txt --maxdim 2                  # Rips over Q + bad-prime certificate (stdout: Ripser style)
perseus points cloud.txt --maxdim 2 --coeff 2        # just F_2
perseus points cloud.txt --filtration cech           # Čech (= alpha) persistence of a point cloud in R^d, H<=2
perseus bin32 dist.bin --maxdim 3 --threshold 1.8 out   # writes out_k.txt, out_betti.txt, out_cert.json
perseus simplices complex.txt --fp 2,3               # also print the F_2 and F_3 barcodes
perseus npy image.npy --periodic 0                  # cubical complex of an image, periodic in axis 0
```

On stderr you get a summary line:

```
Q barcode: proved (exact arithmetic: int64)
bad primes: 2  (2 non-unit pivots)
```

For example, 1024 random points of O(3) (Ripser's `o3_1024`, H≤3, threshold 1.8): O(3) is two copies of SO(3) ≅ RP³, at distance 2, so at this threshold they are two components. Perseus finds two pivots, −2 and 2, one in each copy. Each sits on one H1 interval:

* over Q: H1 has the finite bars [0.657, 1.288) and [0.690, 1.307);
* over F_2: those two H1 bars are infinite, and H2 gains [1.288, ∞) and [1.307, ∞).

## What is certified

Run the reduction over Q and look at the pivots. If a prime p divides no numerator and no denominator of a pivot value, then the same run reduced mod p is a valid F_p reduction with the same pivots. So the F_p barcode equals the Q barcode, and the bad primes are among the prime factors of the pivot values. Pivot values are invariants of the filtered matrix (ratios of minors), whichever reduction computes them. Perseus 6:

1. **Reduces over Q, exactly.** By default (`--mode proved`; `--mode auto` is the same) the reduction runs in exact rational arithmetic: int64 numerators and denominators with every operation overflow-checked, and, in a degree where they overflow, rationals that stay in int64 while they fit and become big integers only where they must. The barcode and the pivot values are exact, so the certificate is a proof. `--mode fast` reduces modulo K random primes from [2^61, 2^62) instead and reports a bound on the probability of error that holds for every input (default below 2^-64; `--target`). It is not a proof, and every output says so: a warning on stderr, `"proof": false` and a `"warning"` entry in the JSON, and a Python warning. The bound is over a fresh 256-bit seed; `--seed` reproduces a run but does not certify it.
2. **Reconstructs** non-unit pivot values in fast mode, by Wang reconstruction checked against two independent primes.
3. **Factors** the pivot values: trial division, division by primes already found, Pollard–Brent rho, and gcds between leftovers. Large primes and unsplit composites N are not factored further.
4. **Settles every candidate.** Primes below 2^63 are rerun over F_p, in parallel. On explicit complexes (simplices, cells, simplicial sets) they can instead be packed into 62-bit moduli and settled by one sweep per modulus over Z/m in Howell form, which gives every packed prime's F_p barcode at once. By default a timed sample of reruns decides which is cheaper for the input at hand (`--classify-by auto|sweep|rerun`). Each remaining N is settled by one run modulo N. Either the run splits N, or every prime factor of N gives the same barcode. Then the certificate states the answer for all of them at once, e.g. "every prime factor of N is bad", without knowing the factors.

The output states what is guaranteed about the barcode (`proved`, or `probabilistic` with the bound), and whether the description of the bad primes is complete. Field dependence of persistence is governed by torsion in the relative homology H_q(X_n, X_m; Z) (Obayashi–Yoshiwaki): p is bad in degree q exactly when some H_q(K_j, K_i; Z) or H_{q−1}(K_i; Z) has p-torsion (`docs/CERTIFICATE.md` §7, Theorem 4). The pivots above are where that torsion is detected.

## Torsion along a filtration

For explicit complexes, `--torsion` (Python: `torsion=True`) adds the torsion of H_q(K_t; Z) at every value t where it changes: its invariant factors and, for each prime, the exponents of its p-primary part. Nothing is sampled. The trajectory comes from sweeps of the boundary matrices modulo p, p^2, … for the bad primes, batched into 62-bit words, with big integers for larger primes and for composites that could not be factored (`docs/CERTIFICATE.md` §7). This is what studies of torsion in random complexes look at (Kahle–Lutz–Newman–Parsons), at every step of the process. On a Linial–Meshulam process near the threshold (`bench/certify_lm.py`, n = 90; all edges at time 1, then triangles one by one):

```
$ perseus simplices lm90_4000.txt --torsion --print none
...
torsion of H_1(K_t; Z), where it changes:
  t = 3564: Z/2
  t = 3565: Z/109384485698954982065478566306368771057679577324100
  t = 3568: 0
```

The big cyclic group is 2^2 · 5^2 · 479 · 22303 · 1157339 · p with p a 117-bit prime. These are exactly the bad primes, as Theorem 4 predicts when the whole 1-skeleton comes first. d-dimensional processes work the same way (complete (d−1)-skeleton, then d-simplices; torsion in H_{d−1}), as does any filtration of a simplicial complex, simplicial set or chain complex over Z, with ties or without. The results were checked against FLINT Smith forms at every t on small processes and random chain complexes, and at 194 values in the torsion windows of the two benchmark processes.

## Inputs

| format | contents |
|---|---|
| `points` | one point per line, whitespace or comma separated (Euclidean Rips; with `--filtration cech` or `alpha`, Čech persistence of points in R^d, values by `--scale radius` (default), `squared` (GUDHI's alpha values) or `diameter`) |
| `distance` | full distance matrix |
| `lower-distance` | strictly lower triangle of a distance matrix, row by row (Ripser's format); `inf` = no edge |
| `bin32`, `bin64` | binary lower triangle, float32 / float64 (Ripser's `binary` format) |
| `flag` | clique filtration of a weighted graph: lines `u v birth` (edges) and `v birth` (vertex births, default 0); labels are arbitrary tokens |
| `cubical` | dense grid of top-cell values: a line of sizes `n_1 ... n_d`, then the values in C order (last axis fastest); `nan`/`inf` = absent; `--periodic 0,2` makes axes periodic |
| `npy` | the same from a numpy `.npy` file (any real or integer dtype, C or Fortran order) |
| `cubes` | sparse cubical complex: one top cube per line, its integer anchor coordinates then its birth (a repeated cube keeps its earliest birth). Only the faces of the given cubes are built, a few words per cell; with `--integral`, `--image` or `--torsion` the complex is reduced first, as for `cells` |
| `simplices` | one simplex per line: vertex labels, then its birth; faces are added with the minimum birth of their cofaces |
| `cells` | filtered based chain complex over Z: one cell per line `dim birth [face coef]...`, faces are 0-based line numbers of earlier cells; d∘d = 0 is checked exactly |
| `sset` | finite filtered simplicial set: one nondegenerate simplex per line `dim birth d_0 ... d_dim`; a face is an earlier line `y`, or `y@k1.k2...km` for the degenerate simplex s_k1 s_k2 ... s_km y |
| `laurent` | filtered based chain complex over Z[t, t^-1]: one cell per line `dim birth face:poly ...`, e.g. `2 0 1:t^2-t+1 2:-1+t^-1` |
| `magnitude` | a graph, one edge `u v` per line (vertices 0, 1, ...), for magnitude homology |
| `pcgroup` | a finite solvable group: `n k`, the k pcgs element ids, their relative orders (any, not only primes), the identity, then the n × n multiplication table, optionally followed by alternative pcgs (`k′`, ids, relative orders) (`tools/export_pcgroup.g` writes it from GAP); `--ring p` adds the mod-p cohomology ring; `--keep-pcgs` runs on the given pcgs only |
| `sylow` | any finite group, through its Sylow subgroups: `order N`, then for each prime p a Sylow p-subgroup P (as in `pcgroup`) and, for each double coset P g P with g outside P, the subgroup P ∩ gPg⁻¹ of P, a pcgs of it and its image under y ↦ g⁻¹yg (`tools/export_sylow.g` writes it); `--ring p` adds the mod-p cohomology ring |
| `pcseries` | a chain of homomorphisms G_1 → … → G_m of finite solvable groups: `groups m`, the m groups as in `pcgroup`, then `maps` and, for each map, the image of every element (`tools/export_pcseries.g` writes quotient and subgroup series); the field is `--coeff p` (default: the prime, for p-groups) |

`#` starts a comment. Births are arbitrary real numbers. Coefficients default to Q (with the bad-prime certificate); `--coeff p` gives F_p.

## Outputs

* `prefix_k.txt`: one line `birth death` per interval, with death `-1` if infinite.
* `prefix_betti.txt`: Betti numbers at every time they change.
* `prefix_cert.json` (Q mode). Fields:
  * `barcode`
  * `mode` (`proved` or `fast`) and `guarantee` (`barcode_certified`, and in fast mode `log2_error_bound`, `seed`, `seed_supplied`, `moduli`)
  * `bad_primes_status` (`complete`, `candidates only`, `incomplete`) and `complete`
  * `nonunit_pivots` (degree, birth, death, exact value)
  * `candidates`
  * `bad_primes`: for each p, the intervals present only over F_p and only over Q. An entry with `"every_prime_factor_of": true` applies to every prime factor of the number given.
  * `unresolved_factors`
  * timings

For `cells`, `sset` and `simplices`, `--integral` adds `integral_homology` (free rank and torsion of H_k of the whole complex, by degree) and, in Q mode, `bad_prime_barcodes` (the full F_p barcode of each bad prime below 2^64); `--image s,t` adds `integral_image`, the image of H_k(K_s; Z) → H_k(K_t; Z); `--torsion` adds `torsion`: per degree, the steps `{"value", "invariant_factors", "primary": {p: exponents}}` where tors H_q(K_t; Z) changes, `groups` (composites standing for all their prime factors) and `proof`. The text forms go to stderr.

`--cycles` adds a representative cycle for every bar, for Rips, Čech and alpha (simplices on the input points), `flag`, `simplices`, `cells` and `sset` inputs; `--cycle-min-length l` keeps the bars of length at least l. They go to `prefix_cycles.json`, to the `cycles` field of `--print json`, or to stdout as text: per degree, `{"birth", "death", "cells", "coefficients"}`, a cell being its list of vertices, or its index for `cells` and `sset`. The boundary of a simplex is the alternating sum over its vertices in the order written. Over Q the coefficients are coprime integers, and the same cycles are valid mod every prime that is not in `candidates`; use `--coeff p` for the others. The cycles are not shortened. `--cocycles` does the same with a cocycle for every bar (`prefix_cocycles.json`, field `cocycles`): a cochain that vanishes before the birth and is a cocycle until the death.

`--print ripser|perseus|json|none` controls stdout.

## Python

```python
import numpy as np, perseus
r = perseus.rips(points=X, maxdim=2)            # or distances=D (square or condensed)
r["barcode"][1]                                 # (m, 2) array, death = inf if essential
r["certificate"]["mode"]                        # "proved", or "fast" with r["certificate"]["log2_error_bound"]
perseus.bad_primes(r)                           # e.g. [2]
r["certificate"]["bad_primes"][2]["only_over_Fp"]
perseus.cubical(image, periodic=[True, False])  # NaN/inf = absent top cell
perseus.simplices([((0, 1, 2), 1.0), ...])
perseus.flag([(0, 1, 0.5), (1, 2, 0.7)], vertex_births=[0, 0, 0.2])   # clique filtration of a graph
perseus.cells([(0, 0.0, []), (1, 1.0, []), (2, 2.0, [(1, 12)])])   # Moore space M(Z/12, 1): bad primes [2, 3]
perseus.rips(points=X, coeff=3)                 # plain F_3
perseus.rips(points=X, mode="proved")           # exact arithmetic throughout (also "fast", seed=..., target=...)
perseus.rips(X, cycles=True)["cycles"][1]        # a cycle per H1 bar: birth, death, cells (m, 2), coefficients
perseus.alpha(X, cycles=[1])["cycles"][1]        # the same for the alpha (= Čech) filtration, in any dimension
perseus.rips(X, cocycles=[1])["cocycles"][1]    # a cocycle per H1 bar, integer-valued over Q; degrees as a list
perseus.cech(X, maxdim=2, scale="radius")       # Čech persistence of points in R^d (perseus.alpha is the same function)
```

Chain complexes over Z, simplicial sets, nerves, magnitude homology and Laurent coefficients:

```python
perseus.cells(cells, integral=True, image=(0, 1))     # r["integral"]: homology, image, bad_prime_barcodes
perseus.simplices(S, torsion=True)                    # r["torsion"]["degrees"][q]: steps of tors H_q(K_t; Z)
perseus.simplicial_set([(0, 0, []), (1, 0, [0, 0]), (2, 1, [1, (0, [0]), 1])], integral=True, image=(0, 1))   # RP^2
perseus.nerve(src, tgt, identities, composition, weights=w, maxdim=3, integral=True)
perseus.bar_construction(mult, identity=0, maxdim=5)   # B M for a finite monoid M (exponential in maxdim)
perseus.pc_group(**perseus.read_pcgroup("g.txt"), maxdim=8, ring=2)   # finite solvable G: H_*(G; Z), H^*(G; F_2) ring
perseus.finite_group(**perseus.read_sylow("m11.txt"), maxdim=8, ring=2)   # any finite G, through its Sylow subgroups
perseus.pc_series(**perseus.read_pcseries("s.txt"), maxdim=6, p=2)        # maps on H_*(-; F_2) along a series, and persistence
perseus.magnitude(edges, lmax=6)                       # r["table"][(k, l)] = {"free", "torsion": {order: multiplicity}, ...}
perseus.laurent([(0, 0, []), (1, 0, [(0, "t - 1")])])  # barcode over Q(t), bad irreducibles, homology over Q[t^±1]
```

Every function takes `coeff`, `mode`, `seed`, `target`, `classify`, `threads` and `fp`, as on the command line; `rips`, `flag`, `simplices`, `cells` and `simplicial_set` take `cycles`, `cocycles` (True, or a list of degrees) and `cycle_min_length`; `simplices`, `cells` and `simplicial_set` also take `torsion` and `classify_by` (`auto`, `sweep`, `rerun`); `rips` and `flag` also take `engine` (`auto`, `implicit`, `lists`, `sparse`) and `collapse`, and `cubical` takes `engine` (`auto`, `planar`, `morse`, `classic`, `explicit`). For the planar engine (the 2D default) the array is read in place, without a copy. A key of `certificate["bad_primes"]` whose entry has `every_prime_factor_of` set is a number all of whose prime factors are bad; `probable_prime` marks a prime above 2^64 known only by Miller–Rabin. `tests/test_python.py` checks the module against the command line.

### Drop-in for ripser.py

```python
from perseus.compat import ripser, Rips        # instead of: from ripser import ripser, Rips
dgms = ripser(X, maxdim=2)["dgms"]
r = ripser(X, coeff="Q", do_cocycles=True)     # also any prime below 2^62; over Q the cocycles have integer values
```

Same arguments, same dictionary (`dgms`, `cocycles`, `num_edges`, `dperm2all`, `idx_perm`, `r_cover`), and also `lower_star_img` and `correlation_to_distance`. Distances are rounded to 32-bit floats as ripser.py does, so on a given distance matrix the diagrams are identical bit for bit. The rows are in the same order too, except possibly among bars of one degree born at the same distance. For points the two programs round the distances differently in the last digits. Cocycles are not unique: both programs return valid ones, which can differ. Only numpy is needed. For code you cannot edit, `import sys, perseus.compat; sys.modules["ripser"] = perseus.compat` before it is imported.

## Engines

**Explicit complexes** (simplicial, cubical, general cells). Three reductions, all certified by the same layer, with `--direction auto` choosing between the first two:

* **Backward cohomology with clearing.** This is the default.
* **Forward cohomology.** Cells are inserted in filtration order. Each cell carries its coordinates in the basis of currently alive classes, with an inverted index. It is chosen when many top cells sit over a degree whose cells arrive in a few large batches, as in Linial–Meshulam complexes.
* **Homology with clearing from the top.** Available on request.

H0 uses union-find whenever every 1-cell has boundary ±(v − w).

**Cubical grids** (`cubical`, `npy`): three implicit engines; none builds the complex.

* **Planar** (the default for 2D grids without periodic axes; `--engine planar`). H0 is a union-find on pixels: two closed squares meet exactly when their pixels are 8-adjacent. H1 is, by Alexander duality in the sphere, a union-find on the complement swept downwards, with 4-adjacency and one node for the outside; absent pixels give essential classes. One byte per pixel, its earlier neighbours, and two 256-entry tables tell which pixels can change anything. Only those are sorted. Degree 1 runs first, and the Euler characteristic of each pixel's neighbourhood lets the degree-0 pass skip most of them. Both union-finds reduce graph incidence matrices, which are totally unimodular. So the barcode is the same over Q and every F_p, and the certificate needs no arithmetic (mode `unimodular`). This follows the dual-then-primal structure of GUDHI's image algorithm (Glisse). See `docs/TECHNIQUES.md` §4.7 and `docs/CERTIFICATE.md` §5.
* **Discrete gradient** (the default in dimensions 3 and 4 without periodic axes; `--engine morse`, also in 2D). A cell enters with its first top coface τ. The cells entering with τ are matched among themselves by a per-pattern discrete gradient, which depends only on which of τ's 3^d − 1 neighbours came earlier. This is the filtered Morse reduction of Mischaikow–Nanda. Every pattern in 2D and 3D, and every pattern we have met in 4D, is matched perfectly: it leaves exactly as many critical cells as bars start or end at τ. H0 and degree d−1 are union-finds on critical cells along gradient paths. The degrees in between are cohomology with clearing on the integer Morse complex, which is filtered chain-homotopy equivalent to the cubical complex. So barcodes, Q certificates and bad primes are the same as with the classic engine. See `docs/TECHNIQUES.md` §4.6.
* **Classic** (periodic axes, dimension 1 or above 4; `--engine classic`). It stores one birth and one rank per cell of the doubled grid and generates coboundaries on the fly. H0 is union-find. Degree d−1 is union-find on the dual graph: every (d−1)-cell has at most two cofaces, so δ^(d−1) is an incidence matrix and all its pivots are ±1. The degrees in between are cohomology with clearing.

`--engine explicit` builds the complex instead.

**Sparse Rips / flag** (`--engine sparse`; automatic when the flag complex is small next to n²: n ≥ 2048, average degree at most 64 at the threshold, and at most n²/50 simplices, counted before anything is built): the radius graph is built directly, with a grid for low-dimensional point clouds, and the flag complex is enumerated from adjacency lists. Memory is linear in the number of simplices. Example: 8,000 points in the unit cube with 13,056 edges at r = 0.047 take 0.04 s and 13 MB through H2. The dense engine needs 0.7 s and 750 MB for the same input.

**Vietoris–Rips** (dense): the complex is never built. For maxdim ≥ 2 the filtration can first be edge-collapsed (`--collapse auto|on|full|off`). With `auto`, the default, it goes first only where there are many cells to list per edge (see [`docs/TECHNIQUES.md`](docs/TECHNIQUES.md) §4.4). One of two engines runs:

* **Cone-level cohomology.**
  * The filtration is refined by *levels*, i.e. the rank of the longest edge.
  * A level is a *cone level* when its link has an apex adjacent to everything else in the link. This is the edge-domination condition of Boissonnat–Pritam.
  * In the apex-first order, the cells of a cone level pair up as apparent pairs. They are never enumerated, and their rows never become pivots of base cells.
  * Apparent pairs in the remaining levels are recognised implicitly.
  * The design follows Ripser (lazy coboundaries, clearing, apparent pairs).
* **Active H1 enumeration** in the homology direction, for `--maxdim 1`, in the style of RedZeD.

## Čech and alpha persistence of point clouds

`perseus points cloud.txt --filtration cech` (or `alpha`; Python `perseus.cech`, `perseus.alpha`) computes the Čech persistence of a finite set of points in R^d, through H2 by default. `--maxdim` takes any degree up to d − 1 (there is no homology above), at most 10. A simplex enters at the radius of its smallest enclosing ball. The alpha (Delaunay) filtration has the same barcode (Bauer–Edelsbrunner), so the two names run the same code. Values are radii by default; `--scale squared` gives squared radii, GUDHI's convention for alpha complexes, and `--scale diameter` gives diameters.

Perseus builds the Delaunay triangulation itself, exactly. It then keeps only the critical cells of the Čech radius function, which are the Delaunay simplices whose enclosing ball has nothing inside (Bjerkevik–Giunti–Schenfisch–Scolamiero call them uncrowded), and writes down the Morse complex over Z of the gradient on the rest. That complex is filtered chain-homotopy equivalent to the Čech filtration and much smaller than the Delaunay complex: for 100,000 uniform random points the triangulation has 672,046 tetrahedra, while the Morse complex has 388,173 edges, 460,474 triangles and 172,300 tetrahedra, exactly one cell per finite bar endpoint. It goes to the explicit engine, so everything in this README applies to it: the Q barcode with its certificate of bad primes, `--coeff p`, `--integral`, `--image`, `--torsion`. The full Delaunay complex, which GUDHI builds and reduces, is never built.

* **Exact.** Every geometric decision is a filtered floating-point predicate with an exact fallback (Shewchuk's expansions). Filtration values are compared as exact rationals: two simplices whose values are equal get the same double, and the order of unequal values is the true one. Points with dyadic coordinates (integers, grids, anything with few binary digits) take an integer path. The one liberty taken with the input: coordinates smaller than 2^-75 of the extent of the cloud are rounded to a multiple of about 2^-128 of it.
* **Degenerate inputs are fine.** Cospherical, coplanar, collinear and repeated points are handled by one symbolic perturbation (lexicographic, as in CGAL) shared by the triangulation and the radius function. Repeated points only add bars of length zero. Flat inputs are lifted by a few far-away padding points whose cells come after every real cell and are dropped.
* **Only what is asked for.** Critical cells are formed up to dimension maxdim + 1 only.

The field matters here more than one might guess. For 100,000 uniform random points in the unit cube, the Čech barcode over Q differs from the one over F_2 (and GUDHI) in three H1 bars, and Perseus reports 2 as a bad prime with exactly those bars; an independent reduction over F_3 agrees with Q.

The R³ implementation is in `include/perseus/cech3.hpp`; `docs/TECHNIQUES.md` §1.16–1.21 and §4.9 describe it and credit the methods it uses. Timings against GUDHI are under [Benchmarks](#čech-and-alpha-measured-11-dec-2026-2-core-xeon).

**The plane.** In R² (`--engine plane`, the default there) no matrix is reduced: one union-find on the dual graph of an exact Delaunay triangulation gives H0 and H1 together, by Alexander duality. There are never bad primes. Code: `include/perseus/cech_plane.hpp`, `docs/TECHNIQUES.md` §4.15.

**Other dimensions.** From R⁴ on one of four engines runs, chosen by `--engine auto` (or named: `edges`, `delaunay`, `lazy`, `explicit`; they accept any dimension):

* *edges* (`--maxdim 1`; from R⁵ on, and in R⁴ up to 6000 points): H0 and H1 by a sweep over the edges, after Veločech, with relations over Z. Memory is about 10 n² bytes, whatever the dimension.
* *delaunay* (d ≤ 5, d = 6 for maxdim ≥ 2 on several thousand points or after a long bar, and up to R⁹ for degrees above 3): Perseus's own exact Delaunay triangulation in R^d, whose faces with empty balls are the critical cells. Near-flat inputs and triangulations of more than 8 million cells skip it.
* *lazy* (R⁶ and higher dimensions, degrees 2 and 3): persistent cohomology of the full Čech filtration with coboundaries generated on demand, in the style of Ripser and Cecher, but reduced by the gradient of the radius function, so only critical cells are ever columns or pivots. It runs over any coefficients, so the Q barcode with its proved certificate, `--coeff p` and fast mode work as everywhere else.
* *explicit*: the Morse complex below a certified threshold, used when the lazy engine meets a long bar (a column exceeding its budget; the critical cells are then found by a vectorised enumeration on all cores, `include/perseus/cech_dense.hpp`), for degrees above 3 from R¹⁰ on or on few points, and for `--integral`, `--image` and `--torsion`. The threshold is either past the enclosing radius, or past the last critical cell of degree ≤ maxdim with all homology there vanishing over Z, after which nothing can change.

All four are exact (filtered predicates with exact fallbacks, one symbolic perturbation for every tie; the edge engine needs none) and give the same barcode. Code: `include/perseus/cech_h1.hpp`, `cechd.hpp`, `deld.hpp`, `cech_any.hpp`; methods and credits: `docs/TECHNIQUES.md` §1.22–1.26 and §4.10, 4.13, 4.14 and 4.16; timings against GUDHI, Cecher and Veločech are under [Benchmarks](#čech-and-alpha-in-rd-measured-22-dec-2026-2-core-xeon).

## Chain complexes over Z and beyond

**Filtered chain complexes over Z** (`cells`). Any based chain complex with integer boundary coefficients and a filtration by births. Perseus checks d∘d = 0 exactly, then cancels every pair σ < τ with [τ : σ] = ±1 and equal births (algebraic Morse reduction). That is a filtered chain homotopy equivalence over Z, so every barcode, the bad primes and every integral group below are unchanged; `--no-reduce` skips it. The Q barcode and its bad-prime certificate are computed as for any complex. With `--integral` and `--image s,t`:

* the integral homology of the whole complex, H_k(K_∞; Z) = Z^b ⊕ ⊕ Z/d_i, from Smith forms of the reduced boundary matrices;
* the image of H_k(K_s; Z) → H_k(K_t; Z), computed as (Z_k(K_s) + B_k(K_t)) / B_k(K_t). Two-stage filtrations are the main use. For RP^2 built on a projective line (K_0 = RP^1, K_1 = RP^2) the image in degree 1 is Z/2: the generator of H_1(RP^1) = Z maps onto H_1(RP^2) = Z/2;
* the F_p barcode of every bad prime.

All of it is exact integer arithmetic. The Smith forms are dense, so they run on the residual complex after reduction. Sparse and nearly unimodular blocks go through the classical algorithm in int64. Dense blocks with large entries, which the reduction leaves on torsion-heavy complexes, go to a modular algorithm with a proof (`include/perseus/smith.hpp`, `docs/TECHNIQUES.md` §5.3): the rank and the determinant of a nonsingular minor by elimination modulo many word-size primes, two p-adic solves whose denominators give the large invariant factor, and Smith forms over Z/N for whatever the solves leave open. It is 4.7 to 8.9 times faster than FLINT's `fmpz_mat_snf` on the dense blocks of 100 × 100 and up in the [benchmark](#dense-integral-smith-forms-measured-31-dec-2026-2-core-xeon-one-thread). When every cell is born at the same value, `--integral` also reads the barcode over Q and over every F_p, and the bad primes, off the Smith forms by universal coefficients, instead of running the reduction over Q and its reruns (63.9 s → 0.17 s on a 14,281-cell complex).

**Simplicial sets** (`sset`, `perseus.simplicial_set`). Nondegenerate simplices with their faces, which may be degenerate; degeneracies are normalised away (normalised chains). The simplicial identities are checked. Constructions in the library: nerves of finite categories (`perseus.nerve`), the bar construction BG of a finite group or monoid (`perseus.bar_construction`), quotients X/A, cones, suspensions, and minimal spheres. In a **weighted nerve** a chain (f_1, …, f_n) of composable morphisms is born at the largest weight of a composite f_j ∘ … ∘ f_i of consecutive morphisms, so faces are never born after their simplices.

**Magnitude homology** (`magnitude`, `perseus.magnitude`). MH_{k,l}(G; Z) of a graph (Hepworth–Willerton), directed or not, for lengths l ≤ `--lmax`, with torsion. The complex splits by endpoints (s, t) and length l. Each piece is enumerated in lexicographic order, stored compactly, reduced by the fill-in-free part of the algebraic Morse reduction in place, then by the general reduction and Smith forms. `--pairs s,t,...` restricts to chosen endpoints. The answer is exact; nothing is sampled or reduced mod p. [gramag](https://gramag.readthedocs.io/) computes ranks over F_2 only. On every graph of `bench/vs_gramag.py` where it finishes, they equal Perseus's integral answer reduced by universal coefficients (see [Benchmarks](#magnitude-homology-measured-18-nov-2026-2-core-xeon)).

**Finite solvable groups** (`pcgroup`, `perseus.pc_group`). From the multiplication table of G and a polycyclic generating sequence (GAP's `Pcgs`; `tools/export_pcgroup.g` writes the input, `perseus.read_pcgroup` reads it):

* H_n(G; Z) for n ≤ `--maxdim` (default 4), exactly: free rank and invariant factors;
* with `--ring p`, the mod-p cohomology ring through degree maxdim: dim H^n(G; F_p), the number of minimal ring generators in each degree and a choice of them, and the product of each generator with every basis class (`--print json`, or the `products` dictionary in Python). `--all-products` (`all_products=True`) gives every product of basis classes instead; that table grows quadratically with the dimensions.

```
gap> Read("tools/export_pcgroup.g"); WritePerseusPcGroup(SmallGroup(128, 1000), "g.txt");
$ ./perseus pcgroup g.txt --maxdim 8 --ring 2
```

The bar construction BG has (|G| − 1)^n nondegenerate n-simplices. Perseus never builds it. The pcgs gives a complete rewriting system (collection), and the algebraic Morse matching it induces on the bar resolution has C(n+k−1, k−1) critical cells in degree n, where |G| = r_1 ⋯ r_k (Anick's resolution). The steps need not have prime order, and fewer steps mean fewer chains, but a step of composite order makes the differentials denser; which pcgs is cheaper depends on the group (`docs/TECHNIQUES.md` §5.10). So the exporters write a short pcgs with cyclic steps and GAP's own pcgs as an alternative, and Perseus builds a trial resolution for each of them and their prime refinements and coarsenings and keeps the one with the least work (`--keep-pcgs` turns this off; the output records the pcgs used). On the dihedral group of order 128 the short pcgs [s, r] makes homology through degree 8 take 0.013 s, search included, against 5.5 s on GAP's pcgs; on SmallGroup(128, 2000) GAP's pcgs is 7 times faster than the short one, and that is what Perseus picks. The differentials come from a memoised contracting homotopy whose work is polynomial in the degree. For n ≥ 1, |G| annihilates H_n(G; Z), so the computation runs over Z/q^(v+1) for each prime power q^v exactly dividing |G|. That is exact, with no rational arithmetic and nothing to certify. Units are cancelled across the whole complex before the Smith forms. For the ring, F_p ⊗ P is split once across degrees by Gaussian elimination, which gives dual bases of cocycles and cycles at the size of H^*; products are Yoneda composites, and only the minimal generators are lifted, since by associativity their products span the decomposables. The products are the cup products (pulled back to the bar resolution they agree with the Alexander–Whitney cup product, which the tests check). Relations and integral cup products are not covered. Groups that are not solvable go through their Sylow subgroups (`sylow`, below). Details and references: `docs/TECHNIQUES.md` §5.7. `bar_construction` remains for monoids and categories.

**Any finite group** (`sylow`, `perseus.finite_group`), through its Sylow subgroups, as HAP's `GroupHomology` does (`PrimePartDerivedFunctor`). G need not be solvable: only its Sylow subgroups, which are p-groups, are resolved, and G itself is never read.

```
gap> Read("tools/export_sylow.g"); WritePerseusSylow(MathieuGroup(11), "m11.txt");
$ ./perseus sylow m11.txt --maxdim 9 --ring 2
```

By Cartan–Eilenberg, H^n(G; F_p) is the subring of stable elements of H^n(P; F_p): the classes whose restrictions to P ∩ gPg⁻¹ along the inclusion and along y ↦ g⁻¹yg agree, for every double coset P g P. Dually, over R = Z/p^v (|P| = p^v), H_n(G; R) is a cokernel of the maps from the homology of the intersections, and by universal coefficients it is A_n ⊕ A_{n−1}, where A_n is the p-part of H_n(G; Z); so its cyclic factors give each A_n exactly, degree by degree. The maps come from chain maps between Anick resolutions, built through the contracting homotopy of P's. The ring output gives each class of H^n(G; F_p) as a stable vector in the basis of H^n(P; F_p), the minimal generators, and their products with every class. For a solvable group this route is also the faster one when the pcgs mixes primes: (C4 × C4) : S3 to degree 6 takes 0.05 s this way, GAP export included, and 0.75 s from its pcgs (HAP: 0.56 s). Details: `docs/TECHNIQUES.md` §5.8.

**Maps and persistence** (`pcseries`, `perseus.pc_series`). A chain of homomorphisms of finite solvable groups G_1 → G_2 → … → G_m, each given by the images of the elements. For every degree n ≤ maxdim, Perseus gives the matrices of the induced maps H_n(G_i; F_p) → H_n(G_{i+1}; F_p), in homology bases dual to `pcgroup`'s cohomology bases (the transposes are the maps on cohomology, and they respect cup products), the rank of every composite H_n(G_i) → H_n(G_j), and the barcode. For the quotients of a normal series these ranks are the persistence matrices of Ellis and King (*Persistent homology of groups*, J. Group Theory 2011), which they introduced as invariants of p-groups and implemented in HAP (`PersistentHomologyOfQuotientGroupSeries`).

```
gap> Read("tools/export_pcseries.g"); G := SmallGroup(64, 138);; WritePerseusQuotientSeries(G, LowerCentralSeries(G), "s.txt");
$ ./perseus pcseries s.txt --maxdim 6
```

`WritePerseusQuotientSeries` writes the quotients G/N, N in the series, from the largest to the smallest, joined by the natural surjections; `WritePerseusSubgroupSeries` the subgroups, joined by inclusions; `WritePerseusHoms` any chain of homomorphisms. A homomorphism lifts to a chain map between Anick resolutions through the target's contracting homotopy, which is read on the F_p splits of 5.7 (`docs/TECHNIQUES.md` §5.9).

**Laurent coefficients** (`laurent`, `perseus.laurent`). Chain complexes over Z[t, t^-1]: infinite cyclic covers, Alexander modules, Novikov homology. Z[t, t^-1] is not a principal ideal domain, so its homology has no barcode and no Smith form. Perseus computes what the principal ideal domains around it see, and says which:

* the barcode over the field Q(t). It equals the barcode over the Novikov field Q((t)), and its infinite bars count the Novikov Betti numbers;
* the **bad irreducibles**: the irreducible f ∈ Q[t] (f ≠ t) whose residue field Q[t]/(f) gives a different barcode, each with that barcode. When a polynomial is not proved irreducible, the answer holds for every irreducible factor of it;
* the **bad primes** p for the barcode over F_p(t);
* the homology of the whole complex over Q[t, t^-1]: free rank and invariant factors (the Alexander polynomials, up to units ±t^k);
* the primes p for which the homology over F_p[t, t^-1] is not the reduction mod p of the rational answer, each with its homology over F_p[t, t^-1]. This is the integral content Perseus reports. For Z[t, t^-1]/(2, t + 1), which is zero over Q[t, t^-1], it gives F_2[t, t^-1]/(t + 1) at p = 2.

Not computed: the Z[t, t^-1]-module itself, residue fields F_p[t]/(h), and torsion over the Novikov ring Z((t)). Pairs with unit incidence ±t^k are cancelled first. `docs/CERTIFICATE.md` §6 states what is certified.

## Benchmarks

### What certification costs (measured 16 Nov 2026, 2-core Xeon, wall clock)

| case | F_2 | Q auto (default) | Q fast | Q proved | original 6.0 Q (unsound) |
|---|---|---|---|---|---|
| o3_1024 H≤3, r = 1.8 | 0.06 s | 0.07 s, proved | 0.09 s | 0.07 s | 0.07 s |
| o3_4096 H≤3, r = 1.4 | 0.85 s | 0.99 s, proved | 1.03 s | 0.99 s | 0.92 s |
| sphere H≤2 | 0.42 s | 0.45 s, proved | 0.44 s | 0.45 s | 0.47 s |
| rp2_600 H≤2 | 11.5 s | 19.2 s, proved | 27.5 s | 19.7 s | 19.1 s |
| random metric, 300 points, H≤1 | 0.15 s | 2.1 s, proved | 2.0 s | 2.1 s | 1.8 s |
| Linial–Meshulam n = 70, H≤2 | — | 4.5 s, fast (int64 overflows) | 4.4 s | 12.1 s | — |
| Linial–Meshulam n = 90, H≤2 | 0.16 s | ≈ 113 s, fast | 113 s | 259 s | does not finish |

(Since then the O(3) rows have become faster: 0.06 s over F_2 and 0.08 s certified for o3_1024, 0.32 s and 0.38 s for o3_4096, measured 25 Nov 2026 with 6.1; see the Vietoris–Rips table below.) On geometric data a proof costs nothing extra; time beyond F_2 is classification of candidate primes. Exact arithmetic gets expensive only when the integers involved grow, which happens on torsion-heavy inputs; the default then still proves the answer, in exact rationals of any size, and never falls back to random primes (see below; `--mode fast` uses them on request). On Linial–Meshulam complexes the Q reduction itself is fast (1.3 s at n = 90, with 261 non-unit pivots of up to 170 bits); classifying the 463 candidate primes, of which exactly two are bad, takes the rest. Since 19 Nov 2026 the candidates of at least 2^63 are classified in parallel too. On the reproducible instance of `bench/certify_lm.py` (n = 90, the first 4,000 triangles; 496 candidates, 6 bad), the default run went from 147 to 105 s on 2 cores, and the reruns scale with cores.

**Since 19 Nov 2026 the default is proved everywhere.** The table above is from 16 Nov, when the default (`auto`) fell back to random primes where int64 overflowed, as in its Linial–Meshulam rows. Now the default never falls back. Its exact arithmetic was made fast for this:
* rationals stay in int64 pairs while they fit;
* big integers keep up to 256 bits inline;
* gcds finish as binary gcds on 128-bit words;
* sums and products cancel common factors before multiplying (Henrici).

On the reproducible instances of `bench/certify_lm.py` (measured 19 Nov 2026, 2 cores, raw results in `bench/certify_lm.json`). Since 19 Nov the small candidates of explicit complexes can be classified by batched Howell sweeps. The table compares forced sweeps with `--classify-by rerun`, which gives identical results:

| instance | default, proved | `--classify-by rerun` | small candidates: sweeps | small candidates: reruns | `--torsion` adds | `--mode fast` |
|---|---|---|---|---|---|---|
| n = 70 | 4.3 s | 7.0 s | 2.1 s (61 sweeps) | 4.8 s (202 reruns) | 0.3 s | 2.9 s |
| n = 90 | 93.8 s | 125.5 s | 24.4 s (124 sweeps) | 56.4 s (386 reruns) | 19.9 s | 74.8 s |
| n = 70, distinct values | 18.7 s | 31.4 s | 7.3 s (114 sweeps) | 20.1 s (326 reruns) | 21.7 s | 11.2 s |

The exact Q run alone takes 1.8 s and 23.9 s on the two tied instances (it took 202 s at n = 90 with plain big rationals). What remains at n = 90 is mostly the 110 candidates of at least 2^63 (39 s), still one run each. In the third instance edges and triangles have distinct interleaved values; there all 347 candidates are bad. Both modes and both classifications find the same bad primes.

The default, `--classify-by auto`, chooses between the two per input. It reruns a timed sample of candidates first, and sweeps only if reference sweeps run under that budget predict a saving. On `bench/classify_auto.py` (20 Nov 2026, 2 cores; seconds spent classifying the small candidates; identical bad primes in all three columns):

| instance | candidates | reruns | sweeps | auto |
|---|---|---|---|---|
| LM n = 90, tied | 496 | 54.2 | 24.2 | 24.0 (sweeps) |
| LM n = 70, distinct values | 347 | 18.8 | 6.8 | 6.9 (sweeps) |
| LM d = 3, n = 25 | 333 | 74.5 | 29.8 | 31.7 (sweeps) |
| RP² Rips, 300 points, sparse route | 1 | 0.5 | 44.9 | 0.3 (reruns) |
| Rips with 0.9M tetrahedra + LM n = 40 | 6 | 0.17 | 1.69 | 0.34 (reruns, sweeps cut off) |
| Rips with 0.9M tetrahedra + LM n = 70 | 347 | 111.0 | 18.4 | 18.3 (sweeps) |

### Cubical (F_2, measured 31 Dec 2026 in one sitting, 2-core Xeon, 7.8 GB)

These two tables are the single source of truth for cubical timings. `bench/cubical2d.py` and `bench/cubical.py` regenerate the inputs and run every program in a fresh process; the raw results are in `bench/cubical2d.json` and `bench/cubical.json`.
* Every program is timed around its in-process Python call, after its imports, with the input array in memory. Memory is the process's peak RSS right after the call, so it includes the interpreter, the modules and the input array. Perseus is built as in the wheels (no `-march=native`).
* The Perseus command line is timed from outside, including process start and reading the `.npy` file.
* 2D: best of three runs. 3D and 4D: best of five (white noise 48⁴: best of two), except GUDHI, which ran once.
* CubicalRipser is version 0.1.1 (27 Dec 2026), called through `cripser.compute_ph` with the T-construction. It is several times faster than the version in our tables of 19 November.
* The positive-length intervals of all programs agree in every case.

**2D images.** The inputs are the 512² camera photograph from scikit-image (8-bit grey levels, so heavy ties), uniform noise, and uniform noise smoothed by a Gaussian of width 4, all float64. GUDHI's `CubicalPersistence` is asked for degrees 0 and 1, which selects its dedicated image algorithm. Perseus and GUDHI use one thread.

| image | Perseus, planar engine | planar, Q certified | Perseus command line | GUDHI 3.13 | CubicalRipser 0.1.1, 1 thread | CubicalRipser, 2 threads | intervals |
|---|---|---|---|---|---|---|---|
| photograph 512² | **9.5 ms / 41 MB** | 11.6 ms / 41 MB | 15.9 ms / 14 MB | 12.1 ms / 147 MB | 23.4 ms / 50 MB | 19.6 ms / 50 MB | 36,849 |
| smoothed noise 1024² | **12.3 ms / 54 MB** | 13.3 ms / 54 MB | 22.3 ms / 33 MB | 18.7 ms / 164 MB | 48.0 ms / 65 MB | 37.8 ms / 65 MB | 7,022 |
| white noise 1024² | **62.1 ms / 67 MB** | 69.8 ms / 67 MB | 76.0 ms / 42 MB | 84.2 ms / 176 MB | 0.15 s / 119 MB | 0.15 s / 119 MB | 325,501 |
| smoothed noise 4096² | **0.23 s / 254 MB** | 0.23 s / 253 MB | 0.43 s / 260 MB | 0.47 s / 526 MB | 1.02 s / 474 MB | 0.84 s / 474 MB | 110,329 |
| white noise 4096² | **1.42 s / 452 MB** | 1.39 s / 452 MB | 1.45 s / 424 MB | 1.86 s / 683 MB | 3.50 s / 1.1 GB | 3.12 s / 1.1 GB | 5,216,867 |
| smoothed noise 8192² | **0.88 s / 895 MB** | 0.88 s / 895 MB | 1.39 s / 1.0 GB | 2.03 s / 1.6 GB | 4.76 s / 1.7 GB | 3.94 s / 1.7 GB | 441,508 |
| white noise 8192² | **6.43 s / 1.6 GB** | 6.61 s / 1.6 GB | 7.17 s / 1.6 GB | 8.78 s / 2.3 GB | 16.9 s / 3.7 GB | 14.8 s / 3.7 GB | 20,876,216 |

* The planar engine is 1.3–2.3× faster than GUDHI's image algorithm, with 27–72% less memory, and 2.1–4.5× faster than CubicalRipser on two threads.
* The certificate costs almost nothing: the boundary matrices it reduces are totally unimodular, so the Q barcode is proved equal to every F_p barcode without arithmetic (`docs/CERTIFICATE.md` §5).

**3D and 4D grids.** The inputs are uniform noise, and noise smoothed by a Gaussian of width 2 in 3D and 1.5 in 4D, all float64. All three programs compute the T-construction.

| case | Perseus, 1 thread | Perseus, 2 threads | CubicalRipser 0.1.1, 1 thread | CubicalRipser, 2 threads | GUDHI 3.13 | Perseus, Q certified, 2 threads |
|---|---|---|---|---|---|---|
| smoothed noise 96³ | **97.7 ms / 78 MB** | **72.1 ms / 79 MB** | 0.23 s / 71 MB | 0.14 s / 75 MB | 4.68 s / 469 MB | 70.8 ms / 79 MB |
| white noise 96³ | **0.55 s / 111 MB** | **0.35 s / 116 MB** | 0.92 s / 128 MB | 0.56 s / 155 MB | 8.56 s / 553 MB | 0.50 s / 123 MB |
| smoothed noise 192³ | **0.96 s / 363 MB** | **0.57 s / 367 MB** | 2.57 s / 305 MB | 1.36 s / 332 MB | 48.6 s / 2.7 GB | 0.59 s / 367 MB |
| white noise 192³ | **6.25 s / 613 MB** | **3.71 s / 631 MB** | 11.4 s / 761 MB | 6.51 s / 832 MB | 93.3 s / 3.4 GB | 7.43 s / 790 MB |
| smoothed noise 24⁴ | **85.6 ms / 56 MB** | **60.3 ms / 57 MB** | 0.28 s / 65 MB | 0.18 s / 67 MB | 4.28 s / 396 MB | 60.2 ms / 56 MB |
| white noise 24⁴ | **0.67 s / 97 MB** | **0.41 s / 100 MB** | 0.99 s / 108 MB | 0.59 s / 112 MB | 7.64 s / 445 MB | 0.53 s / 104 MB |
| smoothed noise 32⁴ | **0.28 s / 91 MB** | **0.18 s / 92 MB** | 1.03 s / 122 MB | 0.56 s / 123 MB | 14.4 s / 923 MB | 0.19 s / 92 MB |
| white noise 32⁴ | **2.79 s / 235 MB** | **1.52 s / 235 MB** | 4.35 s / 252 MB | 2.28 s / 260 MB | 36.3 s / 1.1 GB | 2.12 s / 261 MB |
| smoothed noise 48⁴ | **1.80 s / 292 MB** | **1.01 s / 292 MB** | 6.44 s / 412 MB | 3.71 s / 417 MB | 85.9 s / 4.0 GB | 1.01 s / 292 MB |
| white noise 48⁴ | **18.5 s / 1.0 GB** | **10.2 s / 951 MB** | 31.2 s / 1.2 GB | 15.8 s / 1.2 GB | 416.8 s / 5.2 GB | 26.1 s / 1.6 GB |

The share of cells the gradient leaves unmatched (critical) equals, in every case above, the minimum any filtered gradient can reach, 2·(finite bars) + (essential bars). The engine therefore reduces 0.1–0.2% of the cells on smooth data and 5–9% on white noise; in 2D, 0.33% on smoothed noise and 15.5% on white noise. Apparent pairs alone leave 1.7–50 times more (`docs/TECHNIQUES.md` §4.6).

* Perseus is 1.5–3.7× faster than CubicalRipser on one thread and 1.4–3.7× on two: 2.0–3.7× on smoothed data and 1.4–1.8× on white noise. On one thread it is 11–52× faster than GUDHI.
* Memory is similar to CubicalRipser's: up to a fifth higher on smoothed 3D noise, lower elsewhere.
* Q certified (the default, a proof: exact int64 arithmetic suffices on these inputs) costs 1.0–2.6× F_2.
* Not measured: more than two threads.

### Čech and alpha (measured 11 Dec 2026, 2-core Xeon)

`bench/vs_gudhi_cech.py` (Intel Xeon @ 2.30 GHz, 2 cores, 7.8 GB; g++ 13.3; GUDHI Python 3.13.0; GUDHI C++ at commit 62eb3b5 with CGAL 5.6). Each tool runs in its own process with one thread and a 6.5 GB address-space cap, on the same points held in memory, and times its own computation (not generating the points). Times are medians of 3 runs up to 100,000 points and single runs above. Memory is the peak resident size of the process, Python included. Values are squared radii, GUDHI's convention.

* *Perseus*: `perseus.cech(X, maxdim, scale="squared")`, over Q (proved certificate with bad primes; the default) and over F_2.
* *GUDHI Python*: `AlphaComplex(points=X).create_simplex_tree()` (default precision `safe`), pruned to the 2-skeleton for H≤1, then `compute_persistence(homology_coeff_field=2)`.
* *GUDHI C++*: `Alpha_complex_3d` (FAST, float values) on a CGAL triangulation, a simplex tree and persistent cohomology over F_2 (`bench/gudhi3d.cpp`, built against the GUDHI and CGAL headers).
* *Check*: for every input up to 300,000 points, Perseus's F_2 barcode is compared with GUDHI's exact mode (`precision="exact"`) in every degree, values matched to 1e-9 relative.

| points | degrees | Perseus, Q certified | Perseus, F_2 | GUDHI Python (F_2) | GUDHI C++ 3D (F_2) | F_2 barcode = GUDHI exact | bad primes |
|---|---|---|---|---|---|---|---|
| uniform in the cube, 100,000 | H≤1 | 2.64 s / 0.21 GB | 2.49 s / 0.21 GB | 11.06 s / 0.87 GB | 16.82 s / 0.86 GB | yes | 2 (3 bars) |
| uniform in the cube, 100,000 | H≤2 | 5.17 s / 0.28 GB | 4.85 s / 0.28 GB | 12.37 s / 0.87 GB | 19.66 s / 0.85 GB | yes | 2 (3 bars) |
| 50 Gaussian clusters, 100,000 | H≤1 | 2.43 s / 0.20 GB | 2.26 s / 0.20 GB | 10.70 s / 0.86 GB | 17.53 s / 0.85 GB | yes | none |
| 50 Gaussian clusters, 100,000 | H≤2 | 3.96 s / 0.32 GB | 3.96 s / 0.32 GB | 12.44 s / 0.86 GB | 19.16 s / 0.84 GB | yes | none |
| noisy sphere, 100,000 | H≤1 | 1.13 s / 0.11 GB | 1.12 s / 0.11 GB | 7.66 s / 0.75 GB | 10.93 s / 0.73 GB | yes | none |
| noisy sphere, 100,000 | H≤2 | 2.85 s / 0.27 GB | 3.19 s / 0.27 GB | 9.44 s / 0.75 GB | 14.44 s / 0.72 GB | yes | none |
| noisy torus, 100,000 | H≤1 | 1.55 s / 0.13 GB | 1.68 s / 0.13 GB | 10.53 s / 0.77 GB | 13.02 s / 0.75 GB | yes | none |
| noisy torus, 100,000 | H≤2 | 3.73 s / 0.30 GB | 3.61 s / 0.30 GB | 9.97 s / 0.77 GB | 12.08 s / 0.74 GB | yes | none |
| integer grid 46³, 97,336 | H≤1 | 1.87 s / 0.17 GB | 1.86 s / 0.17 GB | 6.22 s / 0.75 GB | 8.25 s / 0.76 GB | yes | none |
| integer grid 46³, 97,336 | H≤2 | 3.19 s / 0.26 GB | 2.74 s / 0.25 GB | 6.54 s / 0.78 GB | 8.78 s / 0.78 GB | yes | none |
| FCC lattice, 97,556 | H≤1 | 2.35 s / 0.30 GB | 2.41 s / 0.30 GB | 23.07 s / 0.80 GB | 7.21 s / 0.76 GB | yes | none |
| FCC lattice, 97,556 | H≤2 | 3.07 s / 0.33 GB | 3.12 s / 0.33 GB | 25.43 s / 0.86 GB | 9.55 s / 0.76 GB | yes | none |
| uniform in the cube, 300,000 | H≤1 | 8.71 s / 0.56 GB | 8.07 s / 0.56 GB | 40.10 s / 2.40 GB | 66.98 s / 2.59 GB | yes | 2 (4 bars) |
| uniform in the cube, 300,000 | H≤2 | 14.57 s / 0.76 GB | 13.66 s / 0.76 GB | 43.79 s / 2.40 GB | 57.91 s / 2.50 GB | yes | 2 (4 bars) |
| 50 Gaussian clusters, 300,000 | H≤1 | 6.30 s / 0.56 GB | 7.54 s / 0.56 GB | 32.76 s / 2.42 GB | 60.36 s / 2.57 GB | yes | none |
| 50 Gaussian clusters, 300,000 | H≤2 | 16.26 s / 0.92 GB | 16.41 s / 0.92 GB | 43.06 s / 2.39 GB | 55.60 s / 2.49 GB | yes | none |
| noisy sphere, 300,000 | H≤1 | 3.60 s / 0.26 GB | 3.90 s / 0.26 GB | 28.68 s / 2.21 GB | 42.20 s / 2.17 GB | yes | none |
| noisy sphere, 300,000 | H≤2 | 10.19 s / 0.70 GB | 9.84 s / 0.70 GB | 31.61 s / 2.21 GB | 45.07 s / 2.14 GB | yes | none |
| noisy torus, 300,000 | H≤1 | 4.55 s / 0.32 GB | 4.66 s / 0.32 GB | 27.69 s / 2.23 GB | 39.85 s / 2.20 GB | yes | none |
| noisy torus, 300,000 | H≤2 | 10.91 s / 0.70 GB | 11.77 s / 0.70 GB | 33.23 s / 2.23 GB | 44.38 s / 2.17 GB | yes | none |
| uniform in the cube, 1,000,000 | H≤1 | 34.88 s / 1.62 GB | 33.23 s / 1.58 GB | out of memory | out of memory | not checked | 2 (16 bars) |
| uniform in the cube, 1,000,000 | H≤2 | 64.60 s / 2.44 GB | 59.98 s / 2.44 GB | out of memory | out of memory | not checked | 2 (16 bars) |

Every Q barcode is proved. Through H1 Perseus is 4–8× faster than GUDHI Python on the uniform, clustered, sphere and torus inputs, and uses an eighth to a quarter of the memory. Through H2 it is 2.4–3.3× faster. GUDHI has to build and store every Delaunay simplex even when only H0 and H1 are wanted; Perseus builds the Morse complex only up to the dimension asked for. GUDHI's C++ 3D path, timed with its float filtration, is slower than its Python path here except on the FCC lattice, where GUDHI Python's `safe` mode spends its time on the many cospherical points. At 1,000,000 points both GUDHI runs run out of memory; Perseus needs 1.6 GB through H1 and 2.4 GB through H2.

The last column is the bad-prime certificate over Q. For uniform random points in the cube, 2 is a bad prime at every size measured: the Q and F_2 barcodes differ in 3, 4 and 16 H1 bars at 100,000, 300,000 and 1,000,000 points. GUDHI computes over one prime field per run, F_2 here, and has no way to tell when the field matters. On the 100,000-point cloud the three Q bars were confirmed by an independent reduction of the Morse complex over F_3. The other inputs have no bad primes.

### Čech and alpha in the plane (measured 26 Dec 2026, 2-core Xeon)

`bench/vs_gudhi_plane.py` (Intel Xeon @ 2.80 GHz; GUDHI Python 3.13.0): in-process times with the points in memory, one thread, medians of 3 (GUDHI exact: single runs), squared radii, H0 and H1. Every Perseus barcode equals the one of GUDHI's `exact` mode. The last column is GUDHI safe over Perseus with the Q barcode proved.

| input | Perseus, Q proved | Perseus, F_2 | GUDHI safe (default) | GUDHI exact | ratio |
|---|---|---|---|---|---|
| uniform in the square, 100,000 points | 0.17 s / 0.07 GB | 0.17 s | 1.64 s / 0.18 GB | 6.16 s | 10× |
| 50 Gaussian clusters, 100,000 points | 0.16 s / 0.07 GB | 0.16 s | 1.60 s / 0.18 GB | 6.58 s | 10× |
| noisy circle, 100,000 points | 0.16 s / 0.07 GB | 0.16 s | 1.59 s / 0.18 GB | 5.76 s | 10× |
| integer grid, 99,856 points | 0.09 s / 0.08 GB | 0.08 s | 0.94 s / 0.18 GB | 2.60 s | 11× |
| grid with spacing 0.1, 99,856 points | 0.19 s / 0.08 GB | 0.18 s | 2.38 s / 0.24 GB **(wrong)** | 4.09 s | 13× |
| uniform in the square, 1,000,000 points | 1.97 s / 0.34 GB | 2.01 s | 23.92 s / 1.42 GB | 79.42 s | 12× |

On the grid with spacing 0.1, whose squares are not exactly square in binary, GUDHI's `safe` mode returns a barcode that differs from its own `exact` one.

### Čech and alpha in R^d (measured 22 Dec 2026, 2-core Xeon)

Same machine; every run in its own process with one thread and a 6.5 GB address-space cap (Cecher: 6 GB). Perseus is timed as a command (`perseus points … --filtration cech --threads 1`), process start and reading the text file included; GUDHI in-process around `AlphaComplex(...).create_simplex_tree()` and `compute_persistence(homology_coeff_field=2)`, pruned above maxdim + 1; Cecher (commit f14a119, built with `-march=native`) as a command; its times come from a run earlier the same day on the same inputs. Single runs. Scripts: `bench/cech_rd/vs_gudhi_rd.py`, `bench/cech_rd/vs_cecher.py`.

**Against GUDHI** (d = 4–6; GUDHI's alpha complex needs the full Delaunay triangulation, so it stops being usable above that). Values are squared radii. "Correct" compares each F_2 barcode with GUDHI's exact mode, bar for bar.

| input | degrees | Perseus, Q proved | Perseus, F_2 | Perseus engine | GUDHI fast | GUDHI safe (default) | GUDHI exact | correct |
|---|---|---|---|---|---|---|---|---|
| uniform in the cube, 2000 points, R⁴ | H≤2 | 0.72 s | 0.71 s | delaunay | 1.54 s / 0.09 GB | 1.57 s / 0.15 GB | 13.22 s / 0.20 GB | Perseus: yes; GUDHI: yes |
| uniform in the cube, 1000 points, R⁵ | H≤2 | 1.76 s | 1.47 s | delaunay | 4.50 s / 0.19 GB | 5.77 s / 0.39 GB | 54.39 s / 0.53 GB | Perseus: yes; GUDHI: yes |
| uniform in the cube, 500 points, R⁵ | H≤3 | 1.19 s | 0.92 s | delaunay | 2.51 s / 0.11 GB | 2.20 s / 0.19 GB | 24.04 s / 0.25 GB | Perseus: yes; GUDHI: yes |
| noisy sphere S⁴, 800 points, R⁵ | H≤3 | 1.51 s | 1.48 s | delaunay | 2.67 s / 0.12 GB | 3.65 s / 0.22 GB | 25.92 s / 0.26 GB | Perseus: yes; GUDHI: yes |
| integer lattice 4^5, 1024 points, R⁵ | H≤2 | 1.38 s | 1.56 s | delaunay | 1.60 s / 0.09 GB **(wrong)** | 2.79 s / 0.17 GB **(wrong)** | 6.56 s / 0.20 GB | Perseus: yes; GUDHI fast, safe: **no** |
| integer lattice 3^6, 729 points, R⁶ | H≤2 | 4.68 s | 5.51 s | delaunay | 5.05 s / 0.16 GB **(wrong)** | 11.20 s / 0.36 GB **(wrong)** | 23.66 s / 0.42 GB | Perseus: yes; GUDHI fast, safe: **no** |
| noisy 2-torus, 600 points, R⁶ | H≤2 | 5.39 s | 4.60 s | delaunay | 12.79 s / 0.45 GB | 17.73 s / 0.91 GB | 117.37 s / 1.02 GB | Perseus: yes; GUDHI: yes |
| uniform in the cube, 1000 points, R⁶ | H≤2 | 11.65 s | 12.00 s | delaunay | 46.82 s / 1.12 GB | 53.97 s / 2.45 GB | 611.04 s / 3.25 GB | Perseus: yes; GUDHI: yes |
| uniform in the cube, 1000 points, R⁶ | H≤1 | 0.32 s | 0.28 s | lazy | 42.04 s / 1.12 GB | 50.56 s / 2.45 GB | 913.26 s / 3.23 GB | Perseus: yes; GUDHI: yes |

On random and manifold data Perseus is 1.8–4× faster than GUDHI's fastest mode through H2 and H3, and 130× faster through H1 in R⁶, where GUDHI still builds the whole Delaunay complex. Against GUDHI's exact mode the margins are 4–50×, and 2900× through H1. On the two integer lattices GUDHI's `fast` and `safe` modes return wrong H2 barcodes (thousands of spurious bars, against its own exact mode); only `exact` is correct there. Perseus is exact on every input, with every Q barcode proved.

**Against Cecher** (F_2 only). The H≤1 rows for d ≥ 5 were measured before the edge engine, which is faster; see the Veločech table below. Radii; Cecher reads at most about nine digits, so both read the same points rounded to six decimals. Every F_2 barcode agrees with Cecher's, except that on 300 uniform points in R⁸ Cecher reports 5 H2 bars that are not in the Čech filtration: an independent brute-force Čech complex (floating-point smallest enclosing balls) agrees with Perseus there.

| input | degrees | Perseus, Q proved | Perseus, F_2 | Perseus engine | Cecher (F_2) |
|---|---|---|---|---|---|
| noisy sphere, 1000 points, R⁴ | H≤1 | 0.14 s | 0.13 s | delaunay | 4.55 s |
| noisy sphere, 1000 points, R⁶ | H≤1 | 0.54 s | 0.46 s | lazy | 16.03 s |
| uniform in the cube, 1000 points, R⁶ | H≤1 | 0.38 s | 0.39 s | lazy | 9.27 s |
| uniform in the cube, 1000 points, R⁸ | H≤1 | 0.73 s | 0.80 s | lazy | 14.56 s |
| uniform in the cube, 1000 points, R¹⁰ | H≤1 | 1.95 s | 1.86 s | lazy | 26.06 s |
| noisy sphere, 1000 points, R¹⁰ | H≤1 | 4.17 s | 4.97 s | lazy | 206.54 s |
| noisy 2-torus, 1000 points, R¹⁰ | H≤1 | 7.25 s | 6.10 s | lazy → explicit | allocation failure (6 GB) |
| uniform in the cube, 300 points, R⁶⁰ | H≤1 | 2.54 s | 2.44 s | lazy | 3.85 s |
| uniform in the cube, 2000 points, R¹⁰ | H≤1 | 4.80 s | 5.39 s | lazy | 158.38 s |
| uniform in the cube, 300 points, R⁶ | H≤2 | 1.80 s | 1.86 s | delaunay | 43.72 s |
| noisy sphere, 500 points, R⁵ | H≤2 | 0.38 s | 0.34 s | delaunay | 154.71 s |
| noisy 2-torus, 400 points, R⁶ | H≤2 | 3.58 s | 3.48 s | delaunay | 80.80 s |
| uniform in the cube, 300 points, R⁸ | H≤2 | 3.17 s | 3.55 s | lazy | 103.43 s (5 spurious H2 bars) |
| uniform in the cube, 200 points, R⁵ | H≤3 | 0.30 s | 0.24 s | delaunay | 352.49 s |
| noisy sphere, 600 points, R¹⁰ | H≤2 | 90.96 s | 87.51 s | lazy | over 900 s (stopped) |

The torus row is the long-bar case: the lazy engine passes its budget and the explicit route at the certified threshold finishes (Cecher stops with an allocation failure under 6 GB). On 500 points on a 2-sphere in R¹⁰ through H2, Cecher runs out of 6 GB after 6 minutes; Perseus takes 8 s.

**H2 and up since the vectorised enumeration** (26 Dec 2026, a 2-core Xeon @ 2.80 GHz; whole commands, Q proved, medians of 3, one run where it takes over 20 s). The rows of the tables above from R⁶ on in degree 2 and 3 were measured before it. "Before" is the commit before, with one thread. All barcodes agree, except that the first program was stopped in the last row.

| input | degrees | before | now, 1 thread | now, 2 threads |
|---|---|---|---|---|
| 2-sphere, 500 points, R¹⁰ | H≤2 | 166.86 s | 7.94 s | 4.58 s |
| 2-torus, 500 points, R⁸ | H≤2 | 23.44 s | 1.57 s | 0.92 s |
| 3-sphere, 150 points, R¹⁰ | H≤3 | 54.81 s | 6.23 s | 3.12 s |
| uniform in the cube, 1000 points, R⁶ | H≤2 | 11.41 s | 1.77 s | 1.57 s |
| uniform in the cube, 2000 points, R⁶ | H≤2 | 29.47 s | 7.19 s | 5.53 s |
| noisy sphere S⁵, 1000 points, R⁶ | H≤2 | 8.19 s | 3.78 s | 3.48 s |
| 2-torus, 600 points, R⁶ | H≤2 | 5.49 s | 5.48 s | 5.38 s |
| uniform in the cube, 600 points, R⁸ | H≤2 | 9.79 s | 3.07 s | 3.18 s |
| uniform in the cube, 300 points, R¹⁰ | H≤2 | 3.93 s | 2.47 s | 2.47 s |
| noisy sphere S⁹, 600 points, R¹⁰ | H≤2 | 68.05 s | 52.74 s | 51.73 s |
| uniform in the cube, 200 points, R⁶ | H≤3 | 1.22 s | 0.47 s | 0.37 s |
| uniform in the cube, 100 points, R⁸ | H≤3 | 1.37 s | 0.32 s | 0.27 s |
| uniform in the cube, 25 points, R¹¹ | H≤10 | over 200 s (stopped) | 7.04 s | 3.78 s |

**Against Veločech** (measured 1 Jan 2027; commit f39b2ce, F_2; a 2-core Xeon @ 2.30 GHz, another machine than above). `bench/cech_rd/vs_velocech.py`: whole commands, process start and files included, one thread each, medians of 3 runs, both built with `-march=native`. H≤1 is Veločech's program `velocech` (H1 only), H≤2 its `velocech_all_degrees`. The H1 and H2 barcodes agree bar for bar on every row. The last column is Veločech's time over that of Perseus with the Q barcode proved.

| input | degrees | Perseus, Q proved | Perseus, F_2 | Veločech (F_2) | ratio |
|---|---|---|---|---|---|
| uniform in the cube, 1,000 points, R¹⁰ | H≤1 | 0.27 s | 0.24 s | 0.36 s | 1.34× |
| uniform in the cube, 2,000 points, R¹⁰ | H≤1 | 0.86 s | 0.82 s | 1.36 s | 1.57× |
| noisy sphere, 1,000 points, R¹⁰ | H≤1 | 0.39 s | 0.37 s | 0.68 s | 1.73× |
| noisy sphere, 2,000 points, R¹⁰ | H≤1 | 1.47 s | 1.45 s | 3.03 s | 2.1× |
| noisy flat 2-torus, 2,000 points, R¹⁰ | H≤1 | 0.43 s | 0.43 s | 1.11 s | 2.6× |
| noisy flat 2-torus, 5,000 points, R¹⁰ | H≤1 | 4.44 s | 4.56 s | 10.85 s | 2.4× |
| uniform in the cube, 1,000 points, R²⁰ | H≤1 | 1.16 s | 1.05 s | 1.98 s | 1.71× |
| uniform in the cube, 300 points, R⁶⁰ | H≤1 | 0.16 s | 0.14 s | 0.18 s | 1.16× |
| uniform in the cube, 3,000 points, R⁶ | H≤1 | 0.52 s | 0.51 s | 1.43 s | 2.7× |
| uniform in the cube, 5,000 points, R³ | H≤1 | 0.09 s | 0.08 s | 3.25 s | 36× |
| uniform in the cube, 5,000 points, R⁴ | H≤1 | 0.85 s | 0.83 s | 3.57 s | 4.2× |
| noisy torus of R³ in R^d (noise 0.05), 5,000 points, R³ | H≤1 | 0.07 s | 0.07 s | 3.65 s | 50× |
| noisy torus of R³ in R^d (noise 0.05), 5,000 points, R⁹ | H≤1 | 2.28 s | 2.20 s | 5.40 s | 2.4× |
| noisy torus of R³ in R^d (noise 0.05), 2,000 points, R⁵⁰ | H≤1 | 0.86 s | 0.84 s | 1.31 s | 1.52× |
| noisy torus of R³ in R^d (noise 0.05), 2,000 points, R¹⁰⁰ | H≤1 | 1.75 s | 1.71 s | 1.90 s | 1.09× |
| uniform in the cube, 5,000 points, R¹⁰ | H≤1 | 5.39 s | 4.48 s | 9.07 s | 1.68× |
| noisy torus of R³ in R^d (noise 0.05), 10,000 points, R⁹ | H≤1 | 12.24 s | 12.24 s | 31.77 s | 2.6× |
| noisy sphere, 5,000 points, R¹⁰ | H≤1 | 8.99 s | 8.62 s | 22.06 s | 2.5× |
| uniform in the cube, 300 points, R⁸ | H≤2 | 0.70 s | 0.69 s | 2.18 s | 3.1× |
| noisy flat 2-torus, 400 points, R⁶ | H≤2 | 2.23 s | 2.23 s | 3.96 s | 1.78× |
| noisy sphere, 500 points, R⁵ | H≤2 | 0.32 s | 0.31 s | 7.85 s | 25× |
| uniform in the cube, 300 points, R¹⁰ | H≤2 | 1.93 s | 1.90 s | 3.38 s | 1.75× |
| 2-sphere, 200 points, R¹⁰ | H≤2 | 0.38 s | 0.38 s | 0.59 s | 1.56× |
| 2-sphere, 500 points, R¹⁰ | H≤2 | 5.89 s | 5.98 s | 17.97 s | 3.1× |

In R³ Perseus uses its Delaunay engine, not the edge engine. The margin is least where points nearly fill a high-dimensional space with noise (the torus in R¹⁰⁰).

With two threads each (`BENCH_THREADS=2`, all cores of this machine; Veločech uses them for the distances, the edge engine also for planning the visits), H≤1, 1 Jan 2027:

| input | Perseus, Q proved | Veločech (F_2) | ratio |
|---|---|---|---|
| uniform in the cube, 2,000 points, R¹⁰ | 0.64 s | 1.15 s | 1.80× |
| noisy sphere, 2,000 points, R¹⁰ | 1.09 s | 2.79 s | 2.6× |
| noisy flat 2-torus, 2,000 points, R¹⁰ | 0.27 s | 0.95 s | 3.5× |
| uniform in the cube, 1,000 points, R²⁰ | 0.87 s | 1.85 s | 2.1× |
| uniform in the cube, 3,000 points, R⁶ | 0.36 s | 1.06 s | 2.9× |
| noisy torus of R³ in R^d (noise 0.05), 2,000 points, R⁵⁰ | 0.55 s | 1.10 s | 2.0× |
| noisy torus of R³ in R^d (noise 0.05), 2,000 points, R¹⁰⁰ | 1.14 s | 1.66 s | 1.46× |
| noisy flat 2-torus, 5,000 points, R¹⁰ | 2.55 s | 9.26 s | 3.6× |
| noisy torus of R³ in R^d (noise 0.05), 5,000 points, R⁹ | 1.29 s | 3.98 s | 3.1× |
| uniform in the cube, 5,000 points, R¹⁰ | 3.28 s | 8.11 s | 2.5× |

The reductions themselves run in order, so the gain from a second thread is 1.3–1.8×. More than two threads were not measured.

### Vietoris–Rips (measured 1 Jan 2027, 2-core Xeon @ 2.1 GHz)

`bench/rips_race.py`, on Ripser's benchmark inputs (the README of the script lists them): whole commands for Perseus and Ripser, process start and reading the file included, with default threads. RedZeD (redzed-tda 0.1.1, which has no command line) is timed in-process around the call, with the matrix already in memory; its memory is the peak RSS of the Python process and is left out where the input adds nothing to it. The last column is the time of GUDHI's edge collapse followed by Ripser on the collapsed graph. Every barcode agrees with Perseus's F_2 barcode.

| case | Perseus, Q certified | Perseus, F_2 | Ripser 1.2 (F_2) | RedZeD (F_2) | GUDHI edge collapse + Ripser |
|---|---|---|---|---|---|
| sphere H≤2 | 0.01 s / 11 MB | 0.01 s / 7 MB | 0.74 s / 103 MB | 0.19 s / 47 MB | 1.24 s |
| o3_1024 H≤3 | 0.06 s / 42 MB | 0.06 s / 41 MB | 1.81 s / 22 MB | 0.94 s / 150 MB | 0.18 s |
| o3_4096 H≤1 | 0.17 s / 142 MB | 0.15 s / 144 MB | 1.13 s / 68 MB | 0.33 s / 385 MB | – |
| o3_4096 H≤3 | 0.38 s / 169 MB | 0.36 s / 184 MB | 34.3 s / 244 MB | 29.4 s / 1.6 GB | 1.41 s |
| random16 H≤1 | < 0.01 s / 6 MB | < 0.01 s / 6 MB | < 0.01 s / 4 MB | < 0.01 s | – |
| random16 H≤7 | < 0.01 s / 7 MB | < 0.01 s / 7 MB | 6.36 s / 124 MB | 6.19 s / 764 MB | 0.02 s |
| fractal H≤1 | < 0.01 s / 11 MB | < 0.01 s / 11 MB | 0.16 s / 25 MB | 0.02 s | – |
| fractal H≤2 | 0.14 s / 21 MB | 0.12 s / 14 MB | 7.08 s / 28 MB | 1.92 s | 4.90 s |
| dragon H≤1 | 0.11 s / 81 MB | 0.11 s / 81 MB | 1.90 s / 198 MB | 0.13 s | 18.3 s |
| randdist180 H≤1 | 0.01 s / 10 MB | < 0.01 s / 8 MB | 0.91 s / 55 MB | 0.01 s | – |

O(3) has two components at r = 1.4 (SO(3) and its reflection), which Perseus reduces in parallel. The two O(3) rows in H_3 are the only ones here that were faster in 6.1, and over F_2 only: 0.25 s against 0.35 s for `o3_4096`, run side by side. Over Q the time is the same, 0.38 s. Perseus now looks at the graph before it decides to collapse edges, and here it builds its engine twice (see `docs/TECHNIQUES.md` §4.4).

**In process, one thread each** (`bench/rips_inprocess`), with the distance matrix in memory for every tool, so that nothing but the computation is timed. Best of up to five runs, 90 s at most. All F_2 barcodes agree.

| input | degrees | Perseus, Q certified | Perseus, F_2 | RedZeD 0.1.1 (F_2) | ripser.py 0.7.1 (F_2) |
|---|---|---|---|---|---|
| O(3), 4,096 points, r ≤ 1.4 | H≤1 | 0.23 s | 0.23 s | 0.36 s | 1.19 s |
| 50 random points, R¹⁶ | H≤1 | 0.1 ms | 0.1 ms | 0.1 ms | 0.6 ms |
| fractal, point distances | H≤1 | 6.2 ms | 6.0 ms | 11.8 ms | 81.0 ms |
| dragon, 2,000 points | H≤1 | 0.10 s | 0.12 s | 0.15 s | 2.10 s |
| random distances, 180 | H≤1 | 7.7 ms | 2.0 ms | 6.5 ms | 1.03 s |
| random distances, 450 | H≤1 | 55.9 s | 51.1 ms | 0.41 s | > 90 s |
| random distances, 1,000 | H≤1 | > 90 s | 5.55 s | 76.9 s | > 90 s |
| 1,000 random points, R⁸ | H≤1 | 26.8 ms | 25.6 ms | 42.2 ms | 0.64 s |
| fractal, edge weights | H≤1 | 7.4 ms | 7.3 ms | 14.5 ms | 0.17 s |
| S², 1,000 points | H≤1 | 29.1 ms | 28.1 ms | 47.7 ms | 0.46 s |
| S², 4,000 points | H≤1 | 0.87 s | 0.84 s | 1.06 s | 16.0 s |
| noisy S², 1,500 points | H≤1 | 68.9 ms | 68.7 ms | 0.10 s | 1.26 s |
| flat torus, 3,000 points | H≤1 | 14.1 s | 7.23 s | 13.9 s | out of memory |
| delay embedding, 1,500 points | H≤1 | 54.4 ms | 50.4 ms | 76.1 ms | 0.88 s |
| delay embedding, 4,000 points | H≤1 | 1.27 s | 1.23 s | 1.34 s | 27.4 s |
| cube in R³, 3,000 points | H≤1 | 0.32 s | 0.35 s | 0.33 s | 6.11 s |
| cube in R¹⁰, 1,000 points | H≤1 | 25.2 ms | 23.9 ms | 47.6 ms | 1.18 s |
| 5 clusters, 1,500 points | H≤1 | 12.9 ms | 12.9 ms | 16.5 ms | 47.8 ms |
| 400 correlated series | H≤1 | 23.9 ms | 7.7 ms | 17.0 ms | 5.76 s |
| graph distances, 800 vertices | H≤1 | 44.0 ms | 20.0 ms | 48.2 ms | 8.45 s |
| S², 8,000 points, r ≤ 0.5 | H≤1 | 0.77 s | 0.67 s | 0.89 s | 4.08 s |
| sphere, 192 points | H≤2 | 12.6 ms | 8.7 ms | 0.18 s | 0.84 s |
| fractal, point distances | H≤2 | 13.0 ms | 12.9 ms | 1.61 s | 5.90 s |
| random distances, 100 | H≤2 | 54.7 ms | 23.2 ms | 27.7 ms | 1.75 s |
| fractal, edge weights | H≤2 | 0.16 s | 0.12 s | 1.92 s | 6.44 s |
| dragon, r ≤ 0.03 | H≤2 | 0.11 s | 78.2 ms | 1.84 s | 2.89 s |
| S², 400 points | H≤2 | 0.14 s | 66.6 ms | 4.39 s | 18.6 s |
| flat torus, 400 points | H≤2 | 0.14 s | 0.12 s | 0.92 s | 4.12 s |
| delay embedding, 1,500 points | H≤2 | 1.10 s | 0.49 s | 66.1 s | > 90 s |
| cube in R³, 500 points | H≤2 | 14.8 ms | 15.2 ms | 0.86 s | 3.26 s |
| cube in R¹⁰, 150 points | H≤2 | 3.9 ms | 3.5 ms | 17.0 ms | 0.11 s |
| 5 clusters, 1,500 points | H≤2 | 17.6 ms | 20.0 ms | 0.14 s | 0.32 s |
| 120 correlated series | H≤2 | 21.6 ms | 22.7 ms | 28.1 ms | 0.33 s |
| graph distances, 250 vertices | H≤2 | 70.6 ms | 64.8 ms | 0.37 s | 3.31 s |
| O(3), 1,024 points, r ≤ 1.8 | H≤3 | 72.5 ms | 42.5 ms | 1.10 s | 1.93 s |
| O(3), 4,096 points, r ≤ 1.4 | H≤3 | 0.81 s | 0.52 s | 32.3 s | 38.3 s |
| S³, 120 points | H≤3 | 0.15 s | 0.15 s | 1.44 s | 2.81 s |
| cube in R¹⁶, 40 points | H≤5 | 0.3 ms | 0.3 ms | 0.13 s | 0.35 s |
| 50 random points, R¹⁶ | H≤7 | 1.7 ms | 1.5 ms | 6.61 s | 5.78 s |

Over F_2 Perseus is faster than RedZeD on 38 of 39 inputs and 4% slower on one (3,000 points in a cube, H≤1). The Q column costs about the same except where there are many bad primes, each of which needs a run of its own: on random distances in H_1 the certificate is slow, and RedZeD over F_2 is far faster (see below).

The GUDHI comparison below was measured on an earlier machine with the original 6.0 engines.

Against GUDHI on simplicial complexes (`bench/vs_gudhi.py`, F_2, identical intervals in every case; for cubical see the table above):

| case | GUDHI | Perseus 6 |
|---|---|---|
| Linial–Meshulam, n=70 | 0.35 s | 0.27 s |
| Linial–Meshulam, n=100 | 4.7 s | 2.9 s |

On a 1000×1000 image in the legacy `cubtop` text format, Perseus 6 took 2.2 s over F_2 (2.8 s certified over Q) and 470 MB, against 21.9 s and 1.8 GB for Perseus 5, with identical intervals. That was measured with the classic engine, before the planar engine existed, and most of it is reading text. For the planar engine, see the 2D table above.

Random metrics have many bad primes. For 450 uniformly random distances (H≤1), on 2 cores:

* the barcode over F_2 takes 0.05 s, and the one over Q 6.5 s;
* the complete certificate covers 150 non-unit pivots and 89 candidate primes, of which 75 are bad, the largest 770,227;
* with it the run takes 27 s. Classification is embarrassingly parallel, so `--threads` makes it scale with the core count. `--no-classify` leaves it out, and `--coeff p` computes over one field.

### Against ripser.py (F_2, measured 26 Dec 2026, 2-core Xeon)

`bench/ripser_py.py`: `perseus.compat` and the package ripser 0.7.1 (its PyPI wheel) called in the same way, in-process, one thread each. For the first two columns only diagrams are asked for, for the last two also cocycles. The script has 52 inputs, from 20 to 2,000 points. Perseus is faster on all of them, by a factor of 2.9 to 165, median 9.5, and all diagrams agree.

| input | ripser.py | Perseus | ripser.py, cocycles | Perseus, cocycles |
|---|---|---|---|---|
| noisy circle, 50 points, H≤1 | 0.51 ms | 0.10 ms | 0.55 ms | 0.13 ms |
| noisy circle, 800 points, H≤1 | 1.07 s | 138 ms | 1.05 s | 142 ms |
| torus in R^3, 400 points, H≤1 | 92.2 ms | 10.3 ms | 94.6 ms | 11.2 ms |
| torus in R^3, 2000 points, H≤1 | 15.7 s | 1.27 s | 15.2 s | 1.32 s |
| cube in R^10, 1000 points, H≤1 | 544 ms | 29.1 ms | 558 ms | 42.5 ms |
| random distances, 200 points, H≤1 | 4.44 s | 26.9 ms | 4.37 s | 44.6 ms |
| correlations of noise, 200 points, H≤1 | 102 ms | 2.45 ms | 105 ms | 4.46 ms |
| sphere, 60 points, H≤2 | 8.40 ms | 0.90 ms | 8.63 ms | 1.04 ms |
| sphere, 200 points, H≤2 | 529 ms | 82.7 ms | 532 ms | 83.5 ms |
| cube in R^6, 200 points, H≤2 | 173 ms | 5.75 ms | 174 ms | 6.49 ms |
| random distances, 60 points, H≤2 | 45.7 ms | 15.3 ms | 49.3 ms | 17.1 ms |
| random distances, 100 points, H≤2 | 3.24 s | 526 ms | 3.32 s | 533 ms |
| 8 clusters in R^5, 160 points, H≤2 | 69.7 ms | 0.63 ms | 69.8 ms | 0.80 ms |
| sphere, 50 points, H≤3 | 37.0 ms | 1.48 ms | 37.2 ms | 1.66 ms |

The margin is smallest for noise through H2, and for sparse input: on radius graphs given as sparse matrices (300 to 10,000 vertices, average degree 10 to 51, with and without vertex births) it was 1.2–2.6× through H1 and 2.7–6.0× through H2.

The changes behind the H2 numbers also apply to the command line. On the test machine of the day, F_2, including process start and reading the file, before and after: Ripser's `sphere_3_192` H≤2 0.33 → 0.21 s (Ripser 0.59 s); 600 points on a sphere H≤2 21.3 → 14.1 s (Ripser 62.1 s); 140 random distances H≤2 35.6 → 4.0 s, and 877 → 37 MB (Ripser 31.4 s, 588 MB). `o3_4096` H≤3 became about 8% slower (0.23 → 0.25 s). The Vietoris–Rips table above is from before these changes.

### Representative cycles (measured 25 Dec 2026, 2-core Xeon)

`bench/cycles.py`, best of three, over Q. "Barcode" is the whole run without `--cycles`, "with cycles" the whole run with it. The stage has two parts: one more run over a small field, for the pairing, and the cycles of all bars.

| case | barcode | with cycles | pairing run | all cycles |
|---|---|---|---|---|
| torus, 1000 points, H≤1 | 0.11 s | 0.20 s | 0.084 s | 0.010 s |
| torus, 2000 points, H≤1 | 1.36 s | 2.67 s | 1.230 s | 0.045 s |
| cube, 2000 points, H≤1 | 0.13 s | 0.17 s | 0.022 s | 0.014 s |
| noisy sphere, 300 points, H≤2 | 0.12 s | 0.13 s | 0.008 s | 0.002 s |
| torus, 500 points, H≤2 | 0.19 s | 0.24 s | 0.041 s | 0.010 s |

The cycles themselves are cheap; on inputs where the barcode run dominates, `--cycles` costs up to about one more such run. Runs without `--cycles` are unchanged.

Čech and alpha (26 Dec 2026, one thread, medians of three, files written; the barcode column is the run without `--cycles`):

| case | engine | barcode | with cycles |
|---|---|---|---|
| uniform, 100,000 points in R², H≤1 | plane | 0.53 s | 1.54 s |
| noisy sphere, 2000 points in R¹⁰, H≤1 | edges | 1.98 s | 4.19 s |
| uniform, 5000 points in R³, H≤2 | cech3; delaunay with cycles | 0.17 s | 0.67 s |
| uniform, 300 points in R¹⁰, H≤2 | lazy; explicit with cycles | 2.47 s | 4.77 s |

In the last row cycles need the Morse complex, so the explicit engine replaces the lazy one. Not compared: Ripserer.jl, OAT and HomCloud, which also give cycles.

### Magnitude homology (measured 18 Nov 2026, 2-core Xeon)

**Torsion families** (`bench/mag_families.cpp`, results in `bench/mag_families.json`). The Kaneta–Yoshinaga graph of a regular CW complex M is the Hasse diagram of its face poset with a bottom 0̂ and a top 1̂ added. H̃_{k−2}(M) embeds in MH_{k,d}(0̂, 1̂), d = d(0̂, 1̂) = dim M + 2. Sazdanovic and Summers use these graphs, for projective spaces and lens spaces, to get torsion of every prime order. Cases: `rpN` is RP^N as the boundary of the (N+1)-cube modulo the antipodal map; `rp2_6` is the 6-vertex RP^2; `lensP_M` is L(P, 1), of dimension 2M − 1, as a join of M cycles C_2P modulo a diagonal rotation. Each row is the largest l reached with one thread and at most 3.5 GB of address space. The next even l ran out of memory in every (0̂, 1̂) row; each step of 2 multiplies the number of tuples by about 30 to 75. The all-pairs rows stop at the 900 s limit. Times are CPU seconds. Every group is computed over Z: the torsion below is exact, and so are the free ranks, which are omitted here.

| graph | pairs | vertices | d | l ≤ | generators | largest complex | time | memory | torsion (k, l) |
|---|---|---|---|---|---|---|---|---|---|
| `rp2_6` | (0̂, 1̂) | 33 | 4 | 10 | 20,437,390 | 19,988,734 | 20.4 s | 1619 MB | (3,4): Z/2 |
| `rp2` | (0̂, 1̂) | 15 | 4 | 10 | 1,987,552 | 1,920,676 | 1.7 s | 209 MB | (3,4): Z/2; (5,6): Z/2; (7,8): Z/2; (8,10): Z/2^4; (9,10): Z/2 |
| `rp3` | (0̂, 1̂) | 42 | 5 | 9 | 3,647,549 | 3,587,888 | 5.5 s | 306 MB | (3,5): Z/2; (5,7): Z/2^8; (7,9): Z/2^17 |
| `rp4` | (0̂, 1̂) | 123 | 6 | 8 | 1,687,264 | 1,675,022 | 2.9 s | 141 MB | (3,6): Z/2; (5,6): Z/2; (5,8): Z/2^16 |
| `rp5` | (0̂, 1̂) | 366 | 7 | 7 | 211,929 | 211,929 | 0.7 s | 41 MB | (3,7): Z/2; (5,7): Z/2 |
| `lens3_2` | (0̂, 1̂) | 58 | 5 | 9 | 8,524,653 | 8,411,880 | 13.0 s | 729 MB | (3,5): Z/3; (5,7): Z/3 |
| `lens5_2` | (0̂, 1̂) | 90 | 5 | 9 | 27,389,309 | 27,123,536 | 33.5 s | 2020 MB | (3,5): Z/5; (5,7): Z/5^3 |
| `lens7_2` | (0̂, 1̂) | 122 | 5 | 7 | 481,141 | 478,212 | 0.4 s | 40 MB | (3,5): Z/7; (5,7): Z/7^5 |
| `lens2_3` | (0̂, 1̂) | 366 | 7 | 7 | 211,929 | 211,929 | 0.5 s | 41 MB | (3,7): Z/2; (5,7): Z/2 |
| `lens3_3` | (0̂, 1̂) | 734 | 7 | 7 | 474,937 | 474,937 | 2.1 s | 97 MB | (3,7): Z/3; (5,7): Z/3 |
| `rp2_6` | all | 33 | 4 | 9 | 807,438,559 | 2,512,138 | 651.7 s | 260 MB | (3,4): Z/2^2 |
| `rp2` | all | 15 | 4 | 9 | 62,032,711 | 507,431 | 41.5 s | 54 MB | (3,4): Z/2^2; (4,5): Z/2^8; (5,6): Z/2^14; (6,7): Z/2^14; (6,8): Z/2^2; (7,8): Z/2^15; (7,9): Z/2^22; (8,9): Z/2^14 |
| `rp3` | all | 42 | 5 | 8 | 435,632,452 | 677,916 | 320.9 s | 65 MB | (3,5): Z/2^2; (4,6): Z/2^16; (5,7): Z/2^48; (6,8): Z/2^91 |

"Generators" counts all tuples up to length l; "largest complex" is the largest single piece MC_{*,l}(s, t). In the (0̂, 1̂) rows, the torsion at l = d is the Kaneta–Yoshinaga embedding of H_odd(RP^N) = Z/2 and H_odd(L(P, 1)) = Z/P. The torsion at larger l, such as Z/2^17 in MH_{7,9} for RP^3, goes beyond it.

**Against gramag** (`bench/vs_gramag.py`, results in `bench/vs_gramag.json`). gramag 0.4.1 computes ranks over F_2: its documentation describes representatives as Z_2-linear combinations of paths, and its reduction is lophat's. On the Kaneta–Yoshinaga graph of RP^2 it reports rank 1 in both MH_{3,4} and MH_{4,4}, where the integral groups are Z/2 and 0. It reports no torsion, so the comparison is of F_2 ranks, from Perseus's integral groups by universal coefficients. Both programs run in a fresh process (Perseus with 2 threads, gramag on all cores) under a 3.5 GB limit:

| graph | l ≤ | generators | Perseus | gramag | F_2 ranks |
|---|---|---|---|---|---|
| C_7 | 7 | 13,797 | 0.13 s, 9 MB | 0.06 s, 17 MB | agree |
| C_12 | 10 | 702,432 | 0.30 s, 9 MB | 2.23 s, 140 MB | agree |
| directed C_6 | 8 | 1,464 | 0.00 s, 9 MB | 0.03 s, 14 MB | agree |
| grid 4x4 | 6 | 111,468 | 0.04 s, 9 MB | 0.31 s, 34 MB | agree |
| G(20, 0.2) | 5 | 294,562 | 0.09 s, 9 MB | 0.70 s, 64 MB | agree |
| directed G(16, 0.18) | 5 | 25,446 | 0.01 s, 9 MB | 0.08 s, 20 MB | agree |
| KY rp2 (all pairs) | 6 | 383,455 | 0.14 s, 9 MB | 1.01 s, 83 MB | agree |
| KY rp2_6 (all pairs) | 5 | 393,623 | 0.15 s, 9 MB | 1.29 s, 87 MB | agree |
| KY rp2 (pair (0,1)) | 8 | 66,876 | 0.04 s, 10 MB | 19.15 s, 1325 MB | agree |
| KY rp3 (pair (0,1)) | 7 | 59,661 | 0.04 s, 9 MB | out of memory | — |
| KY lens3_2 (pair (0,1)) | 7 | 112,773 | 0.09 s, 13 MB | out of memory | — |

gramag enumerates the paths between all pairs of vertices before computing anything, even when asked for one pair. On the single pair (0̂, 1̂) of the RP^3 and L(3, 1) graphs at l ≤ 7 it ran out of memory after 1–2 minutes; Perseus takes 0.1 s. Where both finish, the ranks agree everywhere. On the inputs with more than 100,000 generators Perseus is 7 to 9 times faster and uses a fraction of the memory.

### Dense integral Smith forms (measured 31 Dec 2026, 2-core Xeon, one thread)

`bench/smith_dense.py` (results in `bench/smith_dense.json`). The blocks are the d_2 that Perseus's algebraic Morse reduction leaves on random Q-acyclic 2-complexes (`bench/smith/make_complex.py`): square, full rank, entries of 23–33 bits, H_1 finite with one huge invariant factor. Perseus is `zlin::invariant_factors`, what `integral_homology` calls; FLINT is python-flint 0.9.0 (`fmpz_mat_snf`, `det`, `solve` with one right-hand side). Best of three; the invariant factors agree exactly. "Before" is the previous classical algorithm (int64, then bigints).

| block | size | torsion (bits) | Perseus | FLINT snf | FLINT det | FLINT, one solve | before |
|---|---|---|---|---|---|---|---|
| T80 | 40 × 40 | 2, 94 | **0.0010 s** | 0.0011 s | 0.0006 s | 0.0002 s | 0.006 s |
| T100 | 100 × 100 | 222 | **0.0093 s** | 0.044 s | 0.017 s | 0.0020 s | 0.17 s |
| T120 | 173 × 173 | 2, 382 | **0.048 s** | 0.371 s | 0.115 s | 0.0091 s | 4.8 s |
| T150 | 334 × 334 | 703 | **0.484 s** | 4.32 s | 1.77 s | 0.055 s | > 600 s (stopped) |

On T150 most of the time (0.41 s) goes to the determinant of the block modulo 470 primes of 21 bits: their number is set by the Hadamard bound (10,553 bits on T150, for a determinant of 703). The rest (rank profile, the solve, Smith forms over Z/p^e for the small primes of the determinant) takes 60 ms on T150. On the 40 × 40 block both programs take about a millisecond.

**From the command line**, `perseus cells K.cells --integral` on complexes of `bench/smith/make_complex.py N 1`, all cells born at 0. Before, the run computed the certified Q barcode and the barcodes of the bad primes by reduction and reruns; now they are derived from the Smith forms. The output (barcode, bad primes and their barcodes, integral homology) is the same:

| complex | cells | torsion of H_1 (bits) | now | before |
|---|---|---|---|---|
| `make_complex.py 80 1` | 6,321 | 124 | **0.06 s** | 0.85 s |
| `make_complex.py 100 1` | 9,901 | 230 | **0.15 s** | 8.3 s |
| `make_complex.py 120 1` | 14,281 | 373 | **0.17 s** | 63.9 s |
| `make_complex.py 150 1` | 22,351 | 647 | **0.56 s** | not finished after 15 min (stopped) |

### Finite groups (measured 21 Nov 2026, 2-core Xeon)

`bench/vs_hap.py`, against HAP 1.62 in GAP 4.12.1. For integral homology HAP is timed with a single call `GroupHomology(G, D)` (HAP chooses the method) and, for nilpotent groups, with `ResolutionNilpotentGroup` followed by the homology of the tensored complex; the faster is shown. `ResolutionNilpotentGroup` builds a resolution of the same size as Perseus's Anick resolution, so this compares implementations of the same idea, not algorithms. For mod-2 rings HAP runs `ModPCohomologyRing` with `ModPRingGenerators` (structure constants and minimal generators, no relations), which matches what Perseus computes. Each program is timed by its own clock around the computation alone: HAP's `Runtime()`, excluding GAP's start-up, package loading and `SmallGroup`; Perseus's reported seconds, excluding reading and validating the input. HAP starts from G; Perseus starts from a file written by the GAP exporters, which also choose a short pcgs (`tools/perseus_pcgs.g`) and, for the Sylow route and for series, compute Sylow subgroups, double cosets, quotients and maps. That export is timed in GAP (`Runtime()`, best of three) and added in: *ratio* is HAP's time over Perseus's total, *compute ratio* over Perseus's own time alone. The export is done once per group and serves every degree, prime and ring; for small jobs it is most of the total, and the ratios near or below 1 come from it. Both sides take the best of three runs, except HAP runs over 10 s, which run once. Each HAP process is limited to 300 s of wall clock; "timeout" means that limit stopped the timed computation itself (the limit includes start-up and, for `GroupHomology`, the untimed lower-degree calls of the cross-check; if it falls in the cross-check, the timed figure is kept and only the top degree is compared). A GAP failure would be reported as an error; none occurred. Every answer agrees, homology groups and generator degrees alike; the script fails otherwise. The reference for mod-p rings of p-groups, the Green–King package for SageMath, is not compared.

Groups given by a pcgs (`perseus pcgroup`):

| group | task | Perseus | export | total | HAP | ratio | compute ratio |
|---|---|---|---|---|---|---|---|
| SmallGroup(16, 14) | H_n(G; Z), n <= 6 | 0.6 ms | 1.0 ms | 1.6 ms | 27 ms (`ResolutionNilpotentGroup`) | 17× | 45× \* |
| SmallGroup(16, 9) | H_n(G; Z), n <= 8 | 0.7 ms | 12 ms | 13 ms | 562 ms (`GroupHomology`) | 44× | 803× \* |
| SmallGroup(24, 12) | H_n(G; Z), n <= 6 | 6.5 ms | 12 ms | 18 ms | 59 ms (`GroupHomology`) | 3.2× | 9.1× |
| SmallGroup(27, 3) | H_n(G; Z), n <= 6 | 1.0 ms | 26 ms | 27 ms | 36 ms (`ResolutionNilpotentGroup`) | 1.3× | 36× \* |
| SmallGroup(32, 51) | H_n(G; Z), n <= 6 | 2.1 ms | 3.0 ms | 5.1 ms | 110 ms (`ResolutionNilpotentGroup`) | 22× | 52× |
| SmallGroup(32, 49) | H_n(G; Z), n <= 6 | 5.0 ms | 63 ms | 68 ms | 310 ms (`ResolutionNilpotentGroup`) | 4.6× | 62× |
| SmallGroup(64, 138) | H_n(G; Z), n <= 6 | 15 ms | 145 ms | 160 ms | 2.06 s (`GroupHomology`) | 13× | 137× |
| SmallGroup(64, 138) | H_n(G; Z), n <= 8 | 86 ms | 145 ms | 231 ms | 101 s (`GroupHomology`) | 436× | 1171× |
| SmallGroup(128, 1000) | H_n(G; Z), n <= 6 | 5.0 ms | 139 ms | 144 ms | 2.12 s (`ResolutionNilpotentGroup`) | 15× | 423× |
| SmallGroup(128, 2000) | H_n(G; Z), n <= 6 | 39 ms | 432 ms | 471 ms | 32.3 s (`ResolutionNilpotentGroup`) † | 69× | 824× |
| SmallGroup(243, 2) | H_n(G; Z), n <= 6 | 7.4 ms | 232 ms | 239 ms | 355 ms (`ResolutionNilpotentGroup`) | 1.5× | 48× |
| SmallGroup(32, 49) | mod-2 ring, degrees <= 4 | 2.0 ms (1.8 ms) | 63 ms | 65 ms | 72 ms (`ModPCohomologyRing`) | 1.1× | 36× |
| SmallGroup(64, 138) | mod-2 ring, degrees <= 4 | 4.7 ms (4.7 ms) | 145 ms | 150 ms | 119 ms (`ModPCohomologyRing`) | 0.8× | 25× |
| SmallGroup(128, 1000) | mod-2 ring, degrees <= 4 | 4.9 ms (4.8 ms) | 139 ms | 144 ms | 1.45 s (`ModPCohomologyRing`) | 10× | 295× |
| SmallGroup(64, 138) | mod-2 ring, degrees <= 8 | 84 ms (62 ms) | 145 ms | 229 ms | 9.88 s (`ModPCohomologyRing`) | 43× | 118× |
| SmallGroup(128, 1000) | mod-2 ring, degrees <= 8 | 54 ms (23 ms) | 139 ms | 193 ms | timeout at 300 s |  |  |

\* Perseus times under 2 ms are close to the resolution of its clock, so these compute ratios are indicative only.

For the rings, the Perseus time is with `--all-products`, which gives the same output as HAP (every product of basis classes, and the generators); in brackets, the default, which multiplies only the generators by every class.

† `GroupHomology(G, 6)` alone takes 556 s (HAP's `Runtime()`, one run without the limit; its answer agrees with Perseus), so the limit stops the timed call itself, not the cross-check; the HAP time shown is `ResolutionNilpotentGroup`'s.

Any finite group through its Sylow subgroups (`perseus sylow`). The first three groups are solvable but not nilpotent, the rest are not solvable. Integral homology, against HAP's `GroupHomology(G, D)`, timed and cross-checked as above:

| group | task | Perseus | export | total | HAP | ratio | compute ratio |
|---|---|---|---|---|---|---|---|
| GL(2,3) | H_n(G; Z), n <= 6 | 1.7 ms | 15 ms | 17 ms | 241 ms (`GroupHomology`) | 14× | 142× \* |
| (S3 x S3) : C2 | H_n(G; Z), n <= 6 | 1.5 ms | 15 ms | 16 ms | 76 ms (`GroupHomology`) | 4.6× | 51× \* |
| (C4 x C4) : S3 | H_n(G; Z), n <= 6 | 3.4 ms | 68 ms | 71 ms | 373 ms (`GroupHomology`) | 5.2× | 110× |
| (C4 x C4) : S3 | H_n(G; Z), n <= 10 | 8.6 ms | 68 ms | 77 ms | timeout at 300 s |  |  |
| A5 | H_n(G; Z), n <= 8 | 0.9 ms | 9.0 ms | 9.9 ms | 46 ms (`GroupHomology`) | 4.6× | 51× \* |
| PSL(2,7) | H_n(G; Z), n <= 8 | 1.6 ms | 28 ms | 30 ms | 145 ms (`GroupHomology`) | 4.9× | 91× \* |
| A6 | H_n(G; Z), n <= 8 | 2.1 ms | 28 ms | 30 ms | 189 ms (`GroupHomology`) | 6.3× | 90× |
| A7 | H_n(G; Z), n <= 8 | 3.6 ms | 85 ms | 89 ms | 196 ms (`GroupHomology`) | 2.2× | 54× |
| M11 | H_n(G; Z), n <= 8 | 7.4 ms | 125 ms | 132 ms | 3.4 s (`GroupHomology`) | 26× | 459× |
| M12 | H_n(G; Z), n <= 6 | 137 ms | 738 ms | 875 ms | 47.2 s (`GroupHomology`) | 54× | 345× |
| PSL(3,4) | H_n(G; Z), n <= 6 | 166 ms | 360 ms | 526 ms | 81.6 s (`GroupHomology`) | 155× | 493× |

Mod-p rings of groups that are not p-groups, against HAP's `ModPCohomologyRing(G, p, D)` with `ModPRingGenerators` (Perseus with `--all-products`, the same output; generator degrees cross-checked):

| group | task | Perseus | export | total | HAP | ratio | compute ratio |
|---|---|---|---|---|---|---|---|
| A5 | mod-2 ring, degrees <= 8 | 0.4 ms | 9.0 ms | 9.4 ms | 393 ms (`ModPCohomologyRing`) | 42× | 982× \* |
| PSL(2,7) | mod-2 ring, degrees <= 8 | 0.7 ms | 28 ms | 29 ms | 839 ms (`ModPCohomologyRing`) | 29× | 1199× \* |
| S4 | mod-3 ring, degrees <= 8 | 0.1 ms | 17 ms | 17 ms | 153 ms (`ModPCohomologyRing`) | 8.9× | 1530× \* |
| A6 | mod-3 ring, degrees <= 6 | 0.4 ms | 28 ms | 28 ms | 343 ms (`ModPCohomologyRing`) | 12× | 858× \* |
| M11 | mod-2 ring, degrees <= 6 | 1.0 ms | 125 ms | 126 ms | 600 ms (`ModPCohomologyRing`) | 4.8× | 600× \* |
| M11 | mod-2 ring, degrees <= 8 | 1.5 ms | 125 ms | 126 ms | 869 ms (`ModPCohomologyRing`) | 6.9× | 579× \* |
| M12 | mod-2 ring, degrees <= 6 | 65 ms | 738 ms | 803 ms | 162 s (`ModPCohomologyRing`) | 202× | 2497× |

Persistence along a quotient series (`perseus pcseries`) against HAP's `PersistentHomologyOfQuotientGroupSeries(S, n)`, every matrix cross-checked. HAP computes degree n only, Perseus every degree up to n. HAP 1.62 needs a one-line fix for this routine (`docs/TECHNIQUES.md` §5.9), loaded into the GAP session by the script. On D_128 HAP used to be faster (0.8×), when the export wrote GAP's pcgs with 7 steps of order 2; with the short pcgs [s, r] the resolutions are tiny.

| group, series | quotients | n | Perseus | export | total | HAP | ratio | compute ratio |
|---|---|---|---|---|---|---|---|---|
| SmallGroup(64,138), lower central | 3 | 6 | 19 ms | 180 ms | 199 ms | 7.59 s | 38× | 391× |
| SmallGroup(64,138), lower central | 3 | 8 | 56 ms | 180 ms | 236 ms | 62.1 s | 263× | 1101× |
| D128, lower central | 6 | 8 | 8.7 ms | 100 ms | 109 ms | 1.4 s | 13× | 161× |
| SmallGroup(128,1000), lower 2-central | 2 | 6 | 4.8 ms | 136 ms | 141 ms | 34.9 s | 248× | 7265× |
| SmallGroup(243,2), lower central | 2 | 6 | 6.3 ms | 252 ms | 258 ms | 12.2 s | 47× | 1942× |
| SmallGroup(243,26), lower central | 4 | 6 | 22 ms | 198 ms | 220 ms | 8.84 s | 40× | 407× |

Perseus alone, further out (one run each, with the pcgs Perseus chose from the export):

| group | task | time | pcgs (relative orders) | Anick chains in the top degree |
|---|---|---|---|---|
| SmallGroup(128, 1000) | H_n(G; Z), n ≤ 10 | 0.029 s | 4, 4, 2, 2, 2 | 1365 |
| SmallGroup(128, 2000) | H_n(G; Z), n ≤ 10 | 3.2 s | 2, 2, 2, 2, 2, 2, 2 (GAP's) | 12376 |
| SmallGroup(256, 500) | H_n(G; Z), n ≤ 8 | 0.012 s | 2, 2, 2, 32 | 220 |
| S_4 | H_n(G; Z), n ≤ 12 | 1.2 s | 2, 3, 2, 2 (GAP's) | 560 |
| SmallGroup(128, 1000) | mod-2 ring, degrees ≤ 10 | 0.074 s (`--all-products`: 0.35 s) | 4, 4, 2, 2, 2 | 1365 |
| SmallGroup(128, 1000) | mod-2 ring, degrees ≤ 14 | 0.90 s | 4, 4, 2, 2, 2 | 3876 |
| SmallGroup(64, 138) | mod-2 ring, degrees ≤ 10 | 0.45 s (`--all-products`: 0.89 s) | 2, 2, 2, 2, 2, 2 (GAP's) | 4368 |
| SmallGroup(64, 138) | mod-2 ring, degrees ≤ 14 | 10.6 s | 2, 2, 2, 2, 2, 2 (GAP's) | 15504 |
| SmallGroup(27, 3) | mod-3 ring, degrees ≤ 12 | 0.011 s | 3, 3, 3 (GAP's) | 105 |

The mod-2 dimensions of SmallGroup(128, 1000) through degree 10 are the coefficients of 1/((1 + t)(1 − t)^5), its Poincaré series in the Green–King database, and its minimal generators (four in degree 1, four in degree 2) are theirs.

## Old Perseus files

The Perseus 4/5 input formats (`simtop`, `nmfsimtop`, `cubtop`, `scubtop`, `cellcomp`, `distmat`, `corrmat`, `rips`, `brips`) are not read directly. Convert them:

```
python3 tools/convert_legacy.py cubtop old.txt new.txt
# prints e.g.:  perseus cubical new.txt --coeff 2 --periodic 1
```

The converter reproduces the old semantics exactly, and the test suite checks converted files against the Perseus 5 executable. Those semantics include faces inheriting the oldest coface, the +1 birth shift for cubical grids containing a 0, the first occurrence of a repeated cube winning, step-quantised distances, and growing balls. The printed command uses `--coeff 2`, because Perseus 4/5 computed over F_2; drop it to get the rational barcode and its bad primes.

Two things differ from the old programs:

* For Rips-type files, the old programs built simplices up to a dimension cap C and reported spurious infinite intervals in degree C. The printed command uses `--maxdim C−1`, the degrees the old output got right.
* Betti files list Betti numbers at every value where they change.

## Tests

`tests/run_tests.py` runs differential checks against four oracles:

* **A:** Ripser, exact interval multisets over F_2, F_3, F_5, F_7, F_127 and Q.
* **B:** the Rips engines against the explicit engine on random metrics with ties: barcodes and bad primes.
* **C:** an independent Python reference (Z-elimination then field reductions) on Linial–Meshulam, random simplicial and torsion-rich chain complexes.
* **D:** old Perseus files of every kind, converted by `tools/convert_legacy.py`, against the Perseus 5 binary.
* **E:** the new formats against independent constructions (`flag` against explicit cliques and against `lower-distance`, `cubes` against `cubical`, and `cubes --integral --image` against the same complex written cell by cell as `cells`). `make test-cubical` also checks that the packed `cubes` builder gives exactly the complex of the ordered-map builder (`tests/t_cubes.cpp`).
* **F:** certificate regressions with exact expected answers in auto, fast and proved mode. These include inputs built so that a pivot vanishes or looks like a unit modulo fixed primes, a 98-bit bad prime, and products of large primes that are only classified as groups.
* **Python:** `tests/test_python.py` runs every entry point of the module against the command line, in every certificate mode.
* **G:** the implicit cubical engines against the explicit complex and against each other (1–4 dimensions, periodic axes, absent cells, zero-length bars, 4D white noise and quantised fields), and the sparse Rips route against the dense engine.
* **H:** malformed numbers in every text format and option are refused, and well-formed variants are still read.
* **Cubical engines:** `make test-cubical` (`tests/t_cubical_morse.cpp`) runs the discrete-gradient engine against the classic one on random grids with heavy ties, absent cells and nearly distinct values. It compares barcodes over F_2, F_3, F_5 and Q (int64 and multi-modular), with and without zero-length bars, and from every degree with clearing data. It also compares certificates in auto and fast mode. It checks the matching of random block patterns from the definition (acyclic, and as few critical cells as homology allows). It checks the Morse complex itself: every column is recomputed by recursion over gradient paths, along with the filtration order, δδ = 0, and the apparent pairs. The complex must be the same for one and for three threads, and the lock-free reduction must give the bars, clearing data and pivot values of the serial one over F_2, F_3, a 62-bit prime field and Q. It also covers degenerate shapes (axes of length 0, 1 and 2, very elongated grids, a single cube, grids entirely absent or constant) and the int64 guard: with the bound on path sums lowered, the engine must refuse, and the default must fall back to the classic engine.
* **Chain complexes, simplicial sets, magnitude, Laurent:** `make test-chain`. `tests/t_chain.cpp`: Smith forms (with the bigint fallback), integral homology and images on RP^2 and two-stage filtrations, minimal spheres, torus, Klein bottle, RP^2 as simplicial sets, BZ/2, BZ/3, BS_3 (H_3 = Z/6), nerves with non-identity endomorphisms, suspensions, weighted poset nerves against order complexes, and on random complexes that the algebraic Morse reduction preserves barcodes over F_2, F_3, F_5 and Q, bad primes, integral homology and every image. `tests/t_magnitude.cpp`: the integral answer reduced by universal coefficients against field reductions of the unreduced complexes (trees, cycles, random graphs, directed and not), and the Z/2 of the Kaneta–Yoshinaga graph of RP^2. `tests/t_laurent.cpp`: Alexander polynomials of knots by Fox calculus, Z[t, t^-1]/(2, t + 1), the cylinder covering the torus, and on random complexes the Q(t) and F_p(t) barcodes against the rank function, the bad irreducibles against evaluation at t = t0 through the explicit engine, and the homology over Q[t, t^-1] and F_p[t, t^-1] against evaluation. `tests/t_howell.cpp`: the Howell sweeps against plain F_p reductions (pairs) and brute-force enumeration of spans modulo p^k (lengths), in one-word and BigInt arithmetic. `tests/t_smith.cpp`: dense Smith forms on A = U D V with random unimodular U, V (or signed permutations, which keep D sparse), so the answer is known by construction, in every shape and rank: small chains, Z/q ⊕ Z/q and Z/q_2 ⊕ Z/(q_1 q_2)^2 with q large, large smooth parts (up to 2^70 in one factor), s_1 = … = s_r, unimodular and zero matrices, diagonals not in chain form, companion blocks with determinants of hundreds of bits (one or several copies), and a prime of the rank profile that divides every minor. The Python suite checks torsion trajectories against a Smith form at every t on random chain complexes, and that sweeps and reruns classify alike.
* **Finite groups:** `make test-pcgroup`. `tests/t_pcgroup.cpp`: closed forms (cyclic groups of composite order, elementary abelian groups and their rings, generalised quaternion groups to order 64, dihedral groups against Handel's formula, S_3), the Künneth formula on direct products (mixed primes and mixed relative orders), universal coefficients between the integral and the mod-p engines for every group and every prime dividing its order, H_n(G; Z) against HAP for 12 groups of orders 8–32 (A_4, S_4 and SL(2,3) among them), mod-2 and mod-3 rings (dimensions and generator degrees) against the Green–King database through degree 10 for SmallGroup(64, 138), (128, 1000), (27, 3) and (27, 4), the F_p splitting (its cycles and cocycles are dual bases) and agreement of the two product modes, and rejection of tables that are not groups and sequences that are not pcgs; and the Sylow route: H_n(G; Z) against HAP for A_5, PSL(2,7), A_6, A_7 and M_11, mod-p rings against the Green–King database and the literature (M_11 and M_12 mod 2, A_5 mod 2 and 5, PSL(2,7) mod 7), universal coefficients between its integral and mod-p results for every prime, agreement with the direct engine on S_4, GL(2,3) and (C4 × C4) : S3, and rejection of inconsistent inputs; and maps and persistence: Ellis–King's lower central persistence matrix of D_64, 18 series (quotient series L, L_p, D, Z and subgroup series of groups of orders 16 to 81) against HAP's persistence matrices in degrees 1 to 3 (and all 341 such series of the groups of orders 16, 27, 32 and 81 in a one-off sweep), functoriality, naturality of cup products under the induced maps, and rejection of maps that are not homomorphisms.
* **Čech / alpha:** `make test-cech` (`tests/t_cech3.cpp`, `tests/t_cechd.cpp`, `tests/t_cech_h1.cpp`, `tests/t_cech_plane.cpp`, `tests/t_cech_robust.cpp`) compares the Čech engine with a brute-force Čech complex (every simplex up to dimension 3 with its smallest enclosing ball) over F_2, F_3 and Q, bad primes included, on generic points, small integers, grids, cospherical, coplanar, collinear and repeated points and an FCC lattice piece. It also checks invariance under permuting and rescaling the points, the three value scales, and d∘d = 0 over Z. `bench/vs_gudhi_cech.py` compares with GUDHI's exact alpha complex on the benchmark inputs.
* **Drop-in for ripser.py:** `tests/test_ripser_compat.py` calls `perseus.compat` and ripser.py in the same way, over every option, and compares everything they return; cocycles are checked against the definition.
* **Representative cycles and cocycles:** `tests/test_cycles.py` (Python module and command line). An independent checker builds each complex by brute force and tests, at every filtration value, that the living cycles are a basis of homology and that each finite one bounds at its death: over Q, F_p, and mod every tested prime that is not a candidate. Inputs: random chain complexes over Z with ties, RP² and tori, Linial–Meshulam processes, int64 overflow, Rips with every engine, collapse, ties and thresholds, and Čech with every engine against the full Čech complex (exact enclosing balls in rational arithmetic).
* **Examples:** `make examples` (`examples/run_all.sh`) runs every example in `examples/`, command line and Python; CI runs it on every push.
* **Fuzzing:** `tests/fuzz_cubical.py` drives the Python module against the explicit complex (F_2, F_3, and Q with bad primes, with absent cells) and against CubicalRipser (F_2). It uses value distributions built for ties: few integer levels, quantised smooth fields, step functions, ±0, extreme magnitudes, plus degenerate shapes.

The current tree passes all of them.

## Limitations and roadmap

* Čech and alpha persistence: degrees up to 10. High degrees in high dimension are expensive by nature (25 points in R¹¹ through H10: 7 s, all subsets of 12 points). For maxdim 1 the edge engine keeps an n × n matrix (about 10 n² bytes), so above 24,000 points in R⁵ and higher the slower engines are used. On large clouds in R³ building the Morse complex takes most of the time, not the reduction. In high dimension a long bar in degree ≥ 2 sends the lazy engine to the explicit route, whose certified threshold can be close to the enclosing radius; it then looks at all (maxdim + 2)-subsets of the points, quickly but still n⁴ of them for H2 and n⁵ for H3 (2-sphere in R¹⁰ through H2: 8 s for 500 points, so expect about 16 times that for twice as many).
* Representative cycles and cocycles (`--cycles`, `--cocycles`) are not shortened, and there are none yet for cubical grids or Laurent coefficients. For Čech and alpha there are cycles but no cocycles. They turn off the splitting of Rips inputs into components and the cancellation of unit pairs, and over Q they need the proved mode.
* Dense Rips inputs (distance matrices) are still n × n; point clouds and graphs go through the sparse route when it pays.
* Classifying many candidate primes dominates on torsion-heavy inputs. On explicit complexes the small candidates are settled in batches by Howell sweeps when that is cheaper (2.2–6× faster on the benchmarks above). Candidates of at least 2^63 are still one run each, and implicit Rips and cubical inputs still rerun every candidate.
* Laurent coefficients cover Q(t), Q[t, t^-1], its residue fields and F_p(t), F_p[t, t^-1], not Z[t, t^-1] itself; images over Q[t, t^-1] are not computed yet. Finite twisted coefficients (Z[t]/(t^n − 1), for Milnor fibres) are planned.
* Integral homology and images use dense Smith forms on the residual complex; inputs that do not reduce well are limited to residual blocks of about 40 million entries. On dense blocks with large entries the time is set by the number of primes the Hadamard bound asks for, which grows with the block's size times the length of its entries, however small the torsion; the Smith form uses one thread. A rough factor that appears more than once (Z/q ⊕ Z/q with q large) is settled by a Smith form over Z/q^2 in bigint arithmetic, which is correct but much slower than the rest.
* Finite groups: no relations for the mod-p ring and no integral cup products. Non-solvable groups only through their Sylow subgroups (`sylow`), which needs GAP (or another source) for the Sylow subgroups and double cosets. The work is polynomial in the degree, but the Anick resolution of a pcgs with k steps has C(n+k−1, k−1) generators in degree n, more than a minimal resolution when the p-rank is small; a pcgs with fewer, composite steps narrows the gap where the group allows it, and the short pcgs is a heuristic, not a proven minimum. The ring's linear algebra runs on the split complex, whose size is that of H^*, but the lifts still run over the Anick chains. A minimal resolution over F_p G, by perturbing the split, was tried and cost more than it saved (`docs/TECHNIQUES.md` §5.7). Induced maps are on mod-p homology and cohomology only (not integral), and for solvable groups only (`pcseries`).

## Techniques and credits

`docs/TECHNIQUES.md` catalogues every technique used, with its origin, and says plainly what is new here and what is not.

## Credits

Vidit Nanda (Perseus, 2010–). Perseus 6 builds on ideas from:

* U. Bauer, *Ripser*;
* K. Mischaikow and V. Nanda, *Morse theory for filtrations and efficient computation of persistent homology* (the filtered discrete gradient of the cubical engine);
* V. Robins, P. J. Wood and A. P. Sheppard, *ProcessLowerStars* (discrete gradients of grayscale images);
* P. Guillou, J. Vidal and J. Tierny, *Discrete Morse Sandwich* (union-find on critical cells for the extreme degrees);
* S. Kaji, T. Sudo and K. Ahara, *Cubical Ripser* (the implicit cubical design of the classic engine);
* J.-D. Boissonnat and S. Pritam, edge collapse and edge domination;
* *RedZeD*;
* I. Obayashi and M. Yoshiwaki, field choice and torsion;
* J. Luo and G. Henselman-Petrusek, interval decomposition over a PID and field choice;
* J.-D. Boissonnat and C. Maria, multi-field persistence and modular reconstruction;
* U. Bauer and H. Edelsbrunner, the Morse theory of Čech and Delaunay complexes; M. B. Bjerkevik, B. Giunti, M. Schenfisch and M. Scolamiero, uncrowded simplices and the edge-by-edge computation of Čech H1 (Veločech), which the edge engine follows; J. R. Shewchuk, robust geometric predicates; O. Devillers and M. Teillaud, symbolic perturbation of Delaunay triangulations; N. Amenta, S. Choi and G. Rote, BRIO; A. Bowyer and D. F. Watson, incremental Delaunay triangulation (the Čech/alpha engine);
* D. Anick, K. S. Brown, E. Sköldberg, M. Jöllenbeck and V. Welker: Anick resolutions as Morse complexes of rewriting systems (the finite-group engine); G. Ellis's HAP and the Green–King database of cohomology rings, which serve as ground truth.

## Citing

Vidit Nanda, *Perseus, the persistent homology software*, with the version you used. The DOI [10.5281/zenodo.24305982](https://doi.org/10.5281/zenodo.24305982) covers all versions and resolves to the newest; each release also has its own DOI on Zenodo, linked from its [release page](https://github.com/viditnanda/perseus/releases). GitHub's "Cite this repository" button gives the entry from `CITATION.cff`.
