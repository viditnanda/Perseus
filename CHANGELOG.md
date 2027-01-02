# Changes

## 6.2.0 (1st Jan 2027)

In short: Čech and alpha persistence in any dimension; representative cycles and cocycles; a drop-in for ripser.py; much faster
Vietoris–Rips with long bars or many classes; faster 3D and 4D cubical complexes; dense integral homology by modular methods, with a
proof; wheels for Windows, Python 3.14 and Linux on ARM. Well-formed input gives the same barcodes and bad primes as in 6.1.0.

### Malformed numbers are refused

* **A wrong answer fixed.** Text readers took a number up to the first character that did not fit, so `1 1 0:2 1:-2` in a `cells` file
  was read as faces and coefficients 0 and 1, and `2.5` as the coefficient 2. Every text format and every numeric option now takes
  whole numbers only and names the line otherwise. A distance matrix with rows that are too short is an error as well.
* A numeric option that is not a number ends with a message, not with an abort.

### Integral homology of dense residual blocks

* **Dense Smith forms by modular methods**, with a proof (`include/perseus/smith.hpp`, `docs/TECHNIQUES.md` §5.3). When the classical
  algorithm meets large pivots, it now hands the block to a modular algorithm: the rank and det of a nonsingular minor modulo many 21-bit
  primes (floating-point elimination with delayed reduction), the rank proved through the Schur complement, two p-adic solves for the
  large invariant factor, and Smith forms over Z/N for the rest. Rectangular and rank-deficient blocks are handled by the same steps
  (Cauchy–Binet through the nonsingular minor). On the dense blocks of `bench/smith_dense.py`, 4.7 to 8.9 times faster than FLINT's `fmpz_mat_snf` from 100 × 100 up; the
  334 × 334 block, which the old code had not finished after 600 s, now takes 0.48 s. `integral_homology` and `integral_image` keep their signatures.
* **Barcodes from the Smith forms.** With `--integral` (Python: `integral=True`) on a chain complex whose residual cells are all born at
  the same value, the barcode over Q and every F_p, and the bad primes, are read off the integral homology by universal coefficients
  instead of being computed by the reduction over Q and its reruns. Same output; 63.9 s → 0.17 s on a 14,281-cell complex.
* `make test-chain` runs `tests/t_smith.cpp` (Smith forms of U D V, answers known by construction).

### A drop-in for ripser.py (new)

* `from perseus.compat import ripser, Rips` instead of `from ripser import ripser, Rips`: same arguments, same dictionary, same diagrams
  bit for bit on a given distance matrix. Also `lower_star_img`, `correlation_to_distance`, sparse matrices, vertex births,
  `n_perm`, metrics. Faster than ripser.py 0.7.1 on all 52 inputs of `bench/ripser_py.py`. It needs only numpy.
* Beyond ripser.py: any prime below 2^62, and `coeff="Q"`, which gives integer cocycles.

### Representative cocycles (new)

* **`--cocycles`** and `cocycles=True` wherever `--cycles` works: a cocycle for every bar, over Q (primitive integer cocycles, also
  valid mod every prime outside the candidates) or F_p. Proofs: `docs/CERTIFICATE.md` §9. `cycles=` and `cocycles=` also take a list of degrees.
* Over F_p, cycles no longer repeat the barcode run.

### Faster Vietoris–Rips in degree 2 and up

* Coboundaries are generated window by window, and apparent pairs are recognised during the enumeration (`docs/TECHNIQUES.md` §4.11). Same output.
* **Edge collapse only where it should pay:** `--collapse auto` no longer always collapses first. It does so only when the cells to be listed far
  outnumber the work of a collapse or, on sparse graphs in H3 and above, when there are more than 5 per edge. Both are known before the run;
  each component of a disconnected graph is judged by itself. On 286 held-out inputs this is at worst 1.4 times slower than the better of
  always and never (always: 4.4), on 77 large sparse ones at worst 3.3 times (never: 12, always: 6; `docs/TECHNIQUES.md` §4.4).
  `on`, `off` and `full` give the same barcodes as before; a collapsed graph with few edges now runs on neighbour lists.
* Sparse graphs, in every degree, run on neighbour lists instead of the explicit flag complex, and so do graphs with vertex births
  (`--engine lists`; `auto` chooses it). `--engine sparse` still builds the complex.

### Rips H1 with long bars or many classes

* `--maxdim 1` is up to 20 times faster where the reduction is the hard part: 0.04 s instead of 0.84 s for 450 points with random
  distances, 4 s instead of more than 12 s for 3,000 points on a torus (F_2). Results are the same, representatives included
  (`docs/TECHNIQUES.md` §4.18).

### Rips H2 and up with long bars or many classes

* Up to 80 times faster than 6.1.0 on hard inputs (F_2): 0.07 s instead of 5.9 s for H2 of 400 points on a sphere, 0.02 s instead of 1.2 s
  for H2 of 100 points with random distances, 0.44 s instead of 7.2 s for H3 of 120 correlated series. Three changes: long columns in degree 2 are reduced on a table
  of their cocycle; where many columns get expensive, any degree from 2 on is computed in one pass over all live classes; and the fast H1 engine
  now also serves runs to higher degrees (`docs/TECHNIQUES.md` §4.19, §4.20).
* The pass over all live classes also serves large inputs: it stores labels only for the cells that occur if a label for every possible cell
  does not fit into 2 GB, and a death no longer rewrites every label at once. H2 of points on O(3), just after its two components meet (F_2):
  13 s for 3,096 points, where columns took more than four minutes. A column that grows too large hands over to the pass: 400 points on a flat
  torus in H3 ran out of memory before, and take under two minutes and 1.1 GB now.
* Bars, pairs and bad primes are the same, over every ring. A cocycle may be another representative of its class. With `cocycles`, degrees 2 and up stay with
  columns.

### Building the Python module

* Installing from source needs 2.6 GB of memory instead of 4.8 GB: the module is compiled in seven parts. Several are compiled at once where
  there is 3 GB of memory for each; the environment variable `PERSEUS_BUILD_JOBS` sets the number.

### Čech and alpha: thin simplices and extreme coordinates

* Correct barcodes on lattices whose step is not a binary fraction, rotated lattices, nearly coincident points and extents far from 1, where
  approximate radii or pruning tests could be wrong for nearly flat simplices (`docs/TECHNIQUES.md` §4.17). `tests/t_cech_robust.cpp`
  compares all engines with a brute-force Čech complex on such inputs.
* `--engine lazy` with `--maxdim 0` no longer reports every point as a separate component.

### Faster Čech in high dimension from H2 up

* The critical simplices are found by a vectorised enumeration over the distance matrix, on all cores (`include/perseus/cech_dense.hpp`,
  `docs/TECHNIQUES.md` §4.16). Same cells, same barcodes. Long bars in H2 and H3 from R⁷ up, the slow case so far, gain most.
* `auto` leaves the lazy engine as soon as one column shows a long bar, and in R⁶ it takes the lazy engine instead of the triangulation
  on up to a few thousand points.

### Representative cycles for Čech and alpha (new)

* **`--cycles`** and `cycles=` with `--filtration cech|alpha` / `perseus.cech`: chains of simplices on the input points, in every degree
  and from every engine, over Q or F_p (`docs/CERTIFICATE.md` §8.1). In R³ they come from the general Delaunay engine; where the lazy
  engine would run, the explicit one does. No cocycles yet.

### Čech and alpha in the plane (new engine)

* Points in R² go to an engine of their own (`--engine plane`, the default there; `include/perseus/cech_plane.hpp`): an exact Delaunay
  triangulation by divide and conquer and one union-find on its dual graph. No matrix is reduced. On 100,000 points it is
  10–13× faster than GUDHI, integer grids included.

### Čech H1 in high dimension, and every degree (new)

* **New engine for H0 and H1** (`--engine edges`, `include/perseus/cech_h1.hpp`), the default for `--maxdim 1` from R⁵ on and in R⁴ up
  to 6000 points. It follows the plan of Veločech (Bjerkevik, Giunti, Schenfisch, Scolamiero) with a different search order, vectorised
  scans and relations over Z, so the certified Q barcode, `--coeff p`, `--integral`, `--image` and `--torsion` all apply. Inputs with
  long bars that took minutes now take seconds. Memory is about 10 n² bytes; above 24,000 points the previous engines take over.
* **Every degree up to d − 1**, at most 10. Before, degrees above 3 were left out without a message; a degree above 10 that could be
  nonzero is now an error. The default is still `maxdim = 2`.
* The Delaunay and explicit engines decide most predicates with a Cholesky solve and an error bound, in double or double-double.
* `--engine` is now honoured for points in R³ on the command line, as it was in Python.
* The edge engine runs on all cores (`--threads`, `threads=`): distances, critical edges and the planning of the sweep.
* Its exact distances are summed eight coordinates at a time: 2,000 points in R¹⁰⁰ take a third less time than before this change,
  and 40% less in a portable build such as the wheels. Same output, bit for bit.
* Benchmarks against Veločech: `bench/cech_rd/vs_velocech.py`.

### Python wheels for Windows, Python 3.14 and Linux on ARM (new)

* `pip install perseus-tda` needs no compiler on 64-bit Windows (MinGW-w64 build, runtime linked statically), on Python 3.14,
  or on 64-bit ARM Linux. CI builds the wheels for the oldest and newest supported Python on every push and runs the
  cycle checker on them.

### Representative cycles (new)

* **`--cycles`** and `cycles=True` (`rips`, `flag`, `simplices`, `cells`, `simplicial_set`): a cycle for every bar, finite
  or essential, over Q or F_p; `--cycle-min-length` / `cycle_min_length` to ask for long bars only. Over Q the cycles are
  primitive integer cycles that also represent the F_p bars for every prime outside the certificate's candidates
  (proof: `docs/CERTIFICATE.md` §8).
* `include/perseus/cycles.hpp` works for any filtered based chain complex: it needs boundaries and the pairing of a
  cohomology run, and forms only the columns the requested bars need. Methods and credits: `docs/TECHNIQUES.md` §5.11.
* `tests/test_cycles.py`: an independent, definition-level checker (also in CI). Default runs give the same output as before.

### Faster 3D and 4D cubical engine

* The discrete-gradient engine runs on all cores (`--threads`, `threads=`), stores two words per voxel instead of one per cell, and skips the
  parts of the Morse matrix that union-finds and visible pairs settle beforehand. Same barcodes, certificates and bad primes. On two threads it is 1.4–3.7× faster than CubicalRipser 0.1.1 on the README's 3D and 4D grids.
* Block patterns are matched by elements, on bit masks, which also gives shorter gradient paths; the paths are walked without hash tables and
  almost without branches; and threads no longer share cache lines (`docs/TECHNIQUES.md` §4.6). On 4D white noise this alone makes the engine 1.5–1.8 times faster.
* All cubical benchmarks re-measured against CubicalRipser 0.1.1 (27 Dec 2026), which is much faster than the version in the 6.1 tables.

### Čech and alpha persistence in R^d (new)

* **`--filtration cech` / `alpha` in any dimension**, H0–H3 (`--maxdim`, default 2), and `perseus.cech` /
  `perseus.alpha` for (n, d) arrays. R³ keeps its own engine. Elsewhere `--engine auto` chooses between
  three exact engines that compute the same barcode (`include/perseus/cech_any.hpp`):
  * `delaunay` (d ≤ 5, and d = 6 for H2 and above): Perseus's own exact Delaunay triangulation in R^d
    (`deld.hpp`), whose faces with empty balls are the critical cells; their Morse complex over Z goes to the
    explicit engine. Skipped for near-flat inputs and triangulations beyond 8 million cells.
  * `lazy` (higher dimensions): lazy persistent cohomology of the full Čech filtration (Ripser, Cecher),
    reduced by the gradient of the radius function, over any coefficient ring. It is a certification backend
    like the others, so the Q barcode with its proved certificate, `--coeff p` and fast mode all apply.
  * `explicit`: the Morse complex below a certified threshold, used when the lazy engine meets a long bar
    (its column passes a budget) and for `--integral`, `--image` and `--torsion`.
  Code: `include/perseus/cechd.hpp`, `deld.hpp`, `cech_any.hpp`; methods and credits: `docs/TECHNIQUES.md`
  §1.22–1.25 and §4.10.
* Tested against a brute-force Čech complex over F₂, F₃ and Q (bad primes included) on generic, small-integer,
  planar, spherical, hypercube and collinear inputs in dimensions 2–7 and 17–20, every engine; an embedded RP²
  (2 is a bad prime) and a 2-torus that exhausts the lazy engine's budget (`make test-cech`, also in CI).
* Benchmarks against GUDHI's alpha complex (d = 4–6) and Cecher (d = 4–60): `bench/cech_rd/`, README.

### Čech and alpha persistence in R³ (new)

* **`--filtration cech` / `alpha`** on `points` input, and `perseus.cech` / `perseus.alpha` in Python: Čech
  persistence of a point cloud in R³ through H2 (in R³ alpha has the same barcode). Values by `--scale radius`
  (default), `squared` (GUDHI's alpha values) or `diameter`.
* Perseus triangulates the points itself (Bowyer–Watson with BRIO, Shewchuk's exact predicates, one
  lexicographic symbolic perturbation for every predicate), keeps the critical simplices of the Čech radius
  function and hands their Morse complex over Z to the explicit engine. So the Q barcode, its bad primes,
  `--coeff p`, `--integral`, `--image` and `--torsion` all apply. Filtration values are ordered exactly.
  Cospherical, coplanar, collinear and repeated points are handled. Code: `include/perseus/cech3.hpp`; methods
  and credits: `docs/TECHNIQUES.md` §1.16–1.21 and §4.9.
* Tested against a brute-force Čech complex over F₂, F₃ and Q on generic and degenerate inputs
  (`make test-cech`, also in CI), and against GUDHI's exact alpha complex on every benchmark input up to
  300,000 points (`bench/vs_gudhi_cech.py`): the F₂ barcodes are identical.
* New example `examples/*/10_cech.*` (a noisy torus).

### Vietoris–Rips

* **Faster setup and H1.** The edges come straight off the lower triangle (its order is the colex order)
  and are radix sorted, 11 bits a pass, with float32 diameters packed above the colex index in one word;
  cone detection runs only when maxdim ≥ 2, the only engine that uses it; and the active H1 engine keeps
  each vertex's active edges in a list instead of scanning bitset rows. Dragon (2000 points) H≤1:
  0.44 s / 100 MB → 0.10 s / 68 MB (RedZeD 0.14 s in-process, Ripser 1.4 s on the same machine, 2 Dec
  2026); other Rips benchmarks unchanged or slightly faster. Output identical to 6.1 (barcodes, bad
  primes, proofs) on the Rips benchmarks and on random, tied and two-cluster inputs, over ℚ and F₂.

## 6.1.0 (25th Nov 2026)

Measured against 6.0.0 on the same 2-core machine, with identical barcodes and bad primes in every case
(`tests/` and the head-to-head in the 6.1 pull request).

### Certificates

* **The default certificate is a proof everywhere.** In 6.0, `--mode auto` used exact int64 arithmetic and
  fell back to random primes where it overflowed, as on torsion-heavy inputs. Now `auto` is the same as
  `proved`: rationals stay in int64 pairs while they fit and become big integers only where they must, so the
  barcode and the bad primes are always proved. Random primes run only with `--mode fast`, which says on
  stderr, in the JSON (`"proof": false`, `"warning"`) and in Python (a `UserWarning`) that it is not a proof.
  Every certificate now carries `"proof"`.
* Exact arithmetic is much faster (inline 256-bit integers, binary gcds on 128-bit words, Henrici's
  cancellation), so the proof costs little: a Linial–Meshulam complex on 60 vertices is proved in 1.0 s,
  where 6.0 took 1.4 s for a probabilistic answer.
* Classifying candidate primes: candidates of at least 2^63 run in parallel; on explicit complexes the small
  candidates can be settled in batches by Howell sweeps over Z/m, chosen automatically when a timed sample
  predicts a saving (`--classify-by auto|sweep|rerun`).
* `docs/CERTIFICATE.md` §7 proves that p is bad in degree q exactly when some H_q(K_j, K_i; Z) or
  H_{q−1}(K_i; Z) has p-torsion.

### New: integral outputs and new kinds of input

* `--torsion`: the torsion of H_q(K_t; Z) at every t where it changes, for any explicit filtration.
* `cells` is now a filtered chain complex over Z, reduced first by algebraic Morse theory; `--integral` gives
  H_*(K; Z) and the F_p barcode of every bad prime, `--image s,t` the image of H_*(K_s; Z) → H_*(K_t; Z).
* `sset`: finite filtered simplicial sets. In Python also nerves of finite categories (`perseus.nerve`) and
  bar constructions (`perseus.bar_construction`).
* `magnitude`: magnitude homology of graphs over Z, torsion included.
* `laurent`: chain complexes over Z[t, t⁻¹] (infinite cyclic covers, Alexander modules, Novikov homology).
* Finite groups: `pcgroup` (solvable groups: H_*(G; Z) and mod-p cohomology rings through the Anick
  resolution), `sylow` (any finite group through its Sylow subgroups), `pcseries` (maps on H_*(−; F_p) along a
  chain of homomorphisms, and their persistence). GAP exporters are in `tools/`.

### Speed

* Cubical, 2D: a new planar engine (union-finds and Alexander duality; no arithmetic, since the boundary
  matrices are totally unimodular). On 1024² and 2048² images it is 6.5–26× faster than 6.0, in less than half the memory, and
  faster than GUDHI's image algorithm on every image in the README.
* Cubical, 3D and 4D: a filtered discrete-gradient (Morse) engine. 2.2–3.9× faster than 6.0, with 25–63% less
  memory, and faster than CubicalRipser and GUDHI on every grid in the README.
* Bit-tree working columns for long reductions (after PHAT), for every coefficient ring.
* `cubes`: a packed builder for sparse cubical complexes.
* Rips: disconnected filtrations are split into their connected components, which are reduced in parallel,
  over a single field and also for the default proved certificate over Q. On 8,192 points of O(3) (two
  components) through H₃: 6.4 s and 840 MB → 2.2 s and 390 MB on 2 threads, with the same certificate.
* Writing output files is about 8× faster (the shortest round-trip decimals are found with `<charconv>`);
  the files are byte-for-byte the same as 6.0's. On 1024² white noise, 6.5 s → 0.75 s, almost all of which
  was writing.

### Documentation

* `examples/`: nine getting-started examples, each as a shell script and a Python script, with their inputs;
  `make examples` runs them all, and CI runs them on every push.
* `docs/TECHNIQUES.md` catalogues every technique with its origin; `docs/ROADMAP.md` records the plan and
  what was tried.

### Compatibility

* `--mode auto` now proves (see above); scripts that relied on the fallback to random primes for speed should
  pass `--mode fast`.
* The `examples/` input files moved to `examples/data/`.
* Command-line options, output files and existing Python functions are otherwise unchanged.

## 6.0.0 (17 November 2026)

First release of the rewrite. [doi:10.5281/zenodo.24305983](https://doi.org/10.5281/zenodo.24305983)
