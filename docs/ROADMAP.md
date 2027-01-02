# Performance roadmap: status, decisions and protocol

This file is for anyone picking up Perseus 6 performance work, whether a person or a Claude instance. It records what is in flight, what was agreed with Vidit Nanda (the maintainer), how to measure, and what has already been tried. Update it in the same pull request as the work it describes.

Last updated: 25 Nov 2026 (release 6.1 prepared on `release-6.1`).

## Ground rules (from Vidit)

* **Do not merge, tag, release or upload to PyPI.** Vidit reviews every pull request. Work on a branch and open a pull request against `main`.
* Commit messages end with the `Co-Authored-By` / `Claude-Session` lines of the session doing the work. Pull-request descriptions end with the "Generated with Claude Code" line and the session link.
* **Python builds.** Every `pip install` compiles all files again, as many at a time as there is memory for (`PERSEUS_BUILD_JOBS` overrides). Install into a private target such as `pip install --no-deps --no-build-isolation --target /tmp/pyX ./python`, never into site-packages, so that parallel sessions do not overwrite each other's modules.
* Every speed claim needs identical output. Compare barcodes, and for Q runs the certificate (bad primes and their intervals), against the previous binary or another engine.
* State limitations plainly in the pull request: what was not measured, and what was tried and did not help.

## Measurement protocol

* The test machine is a 2-core VM with about 6 GB usable (the command shell's cgroup limit). Timings vary by about ±10% between runs, so take the best of three where runs are short, and do not claim gains below about 10% from single runs.
* While benchmarking, create `/tmp/perseus_bench.lock`. Other sessions must not start heavy jobs while it exists; pause theirs with SIGSTOP if needed, and resume with SIGCONT. Remove the lock afterwards.
* Python tools are timed in-process around the call, after their imports. GUDHI's sklearn wrapper alone takes about a second to import, and an older script timed it by mistake.
* Memory is peak RSS read right after the call, before any barcode comparison. Building Python `Counter`s of millions of intervals used to dominate the measured memory.
* Command-line runs are timed separately: they include process start and reading the file.
* Scripts: `bench/cubical2d.py` (2D images), `bench/cubical.py` (3D/4D grids; `--others-only` re-measures only GUDHI and CubicalRipser), and `bench/vs_*.py` for the rest. Inputs are regenerated deterministically into `/tmp/cubical_bench`.
* For phase timings, set `PERSEUS_DEBUG=1`. The engines then print per-degree reduction times, additions, merged entries and the longest working column to stderr.

## Release 6.2 (1 Jan 2027)

Branch `release-6.2.0`: everything merged through #41, with #42 (edge collapse) and #43 (Čech H1 in high dimension), strict number
parsing, the version, re-measured Rips tables, and the web and PyPI pages brought up to date. Vidit reviews it; the tag, the release and
the PyPI upload are his (see `RELEASING.md`). Known and left for later: samples of O(3) in H_3 over F_2 are slower than in 6.1 (§4.4 of
`docs/TECHNIQUES.md`), long bars in H_2 from about 1,500 points and in H_3 from about 340 are slow, because there the one pass (4.20) is not
tried for want of room for a label of every possible cell, the certificate of random metrics in H_1 is slow, and with `--integral` on a
complex whose cells are all born at one value the field `nonunit_pivots` is empty, because the barcode is then derived from the Smith forms.

## Release 6.1 (25 Nov 2026)

Branch `release-6.1`: everything merged through #16, plus the getting-started `examples/` (run by `make examples`
and in CI), `CHANGELOG.md`, the updated web page (`web/index.html`) and PyPI description, `perseus --version`,
the version bumped to 6.1.0, and faster writing of output files (identical bytes). Vidit reviews it; the tag,
the release and the PyPI upload are his (see `RELEASING.md`). PRs #9–#16 (Howell sweeps, finite groups,
packed `cubes`, the Rips component split) are described in their own pull requests and in `CHANGELOG.md`.

## Open pull requests and merge order

Vidit's merge order (19 Nov 2026): **#4, then #2, then #3**. He verifies each one himself before merging, and #3, the largest, gets the most scrutiny.

| PR | branch | content | state |
|---|---|---|---|
| #4 | `cubical-bittree` | bit-tree working columns (step 1 below); this file | merged 19 Nov 2026 (merge commit b706d25) |
| #2 | `cubical-2d` | planar engine for 2D images (union-finds, Alexander duality, unimodular certificate); the README cubical tables, re-measured in one sitting on top of #4 | merged 19 Nov 2026 (merge commit af0e491) |
| #3 | `simplicial-sets` | simplicial sets, chain complexes over Z, integral outputs, magnitude homology, Laurent coefficients | merged 19 Nov 2026 (merge commit 6237171) |
| #5 | `certify-warmstart` | classification profiled on Linial–Meshulam; big candidates in parallel (step 2) | merged 19 Nov 2026 (merge commit 00a8ec0) |
| #6 | `certify-proved-default` | the default certificate is a proof everywhere; fast mode only on request, labelled (step 3) | merged 19 Nov 2026 (merge commit d089aec) |
| #7 | `certificate-per-prime-theorem` | docs only: Theorem 4 (bad primes = primes of torsion in relative homology) in `CERTIFICATE.md` §7; step 4 plan | merged 19 Nov 2026 (merge commit f4115ef) |
| #8 | `step4-howell` | Howell sweeps (first version: sweeps by default on explicit complexes) | closed unmerged when its base branch was deleted; superseded by the next PR |

The README's cubical tables (2D, 3D and 4D) are the single source of truth for cubical timings. They were re-measured on the code of #4 and #2 together, all programs in one sitting. Any later change that affects cubical speed re-measures the affected rows, or the whole table, and dates it.

## The plan, in order

The first items came from an external review of `main` at `5716401`; Vidit asked for an assessment, and the steps below are the agreed version. Prototype figures from the review are re-measured here before they are quoted. Steps 1 onward are ordered by what serves the research uses (torsion in random complexes, Milnor fibres, Novikov homology), not by benchmark value.

0. **Land #4, #2, #3 in that order** and re-measure every table once (above).

1. **Bit-tree working columns: done (#4).**
   * Long working columns in the cubical gradient and classic engines were binary heaps that keep duplicate rows until they surface, then sorted the rest to store the column. They are now PHAT's bit tree with a coefficient array (`include/perseus/bitcol.hpp`), serving F_2, F_p, multi-modular Q and Q64.
   * It is ring-generic, unlike the review's F_2-only bitset, because the default run is Q certified, which cost twice F_2 on white noise 48⁴.
   * With identical output: white noise 48⁴ F_2 went from 66.1 to 52.0 s (degree 1 from 26.3 to 7.9 s), and Q certified from 134.5 to 76.6 s. White noise 40⁴, degree 1, went from 6.5 to 2.4 s. The classic engine on white noise 32⁴ went from 20.3 to 12.4 s.
   * The explicit and Rips engines have no such heap (checked with grep for `push_heap`).
   * Afterwards, on white noise 48⁴ (F_2, 37.5 s), the largest phase is building the Morse complex: 14.8 s, 101 million path cells. The gradient takes 6.8 s and the reduction 12.8 s. This is the next lever for noisy 4D inputs; it is not scheduled.

2. **Make the classification of candidate primes cheap: profiled (19 Nov 2026); big candidates now run in parallel.**
   * **Instance.** `bench/certify_lm.py` regenerates it deterministically: all edges of K_90 at time 1, then the first 4,000 triangles of a random order. This is near the threshold where H_1 dies and torsion appears. Its F_2 time matches the README's n = 90 row, but it is not the same random complex: it has 496 candidates, not 463. There is also a smaller n = 70 instance.
   * **Profile before the change** (2 cores, total 147 s):

     | phase | time |
     |---|---|
     | Q run (8 lanes; 274 non-unit pivots, up to 170 bits) | 1.9 s |
     | factoring the pivot values into 386 small and 110 big candidates | 8.5 s |
     | 110 big candidates (≥ 2^63, runs modulo multi-word N), **one after another** | 80 s |
     | 386 small candidates, 2 threads (115 s CPU, 0.30 s per rerun) | 57 s |

     Six candidates are bad: 2, 5, 479, 22303, 1157339 and a 117-bit prime. Each of them changes exactly one H_1 interval and one H_2 interval near the end, where transient torsion in H_1 lives.
   * **Done.** The big candidates now go through a thread pool sharing the work queue; a split puts its two parts back on the queue. Total 147 → 105 s on 2 cores (big candidates 80 → 39 s). This scales with cores, and the output is identical for 1 and 2 threads.
   * **Warm starts, measured and not adopted.**
     * `PERSEUS_CLASSIFY_DUMP=file` (with `PERSEUS_DEBUG`) records, per small candidate, the columns of the pivots it divides and the cost of its rerun.
     * The explicit engine reduces in cohomology here, processing columns from high to low index, and its cost is back-loaded: 1% of the time has passed at column 803 of 4,005, 15% at 400, 56% at 200.
     * Each candidate's first divisible pivot comes at columns 89–803 (median 251). Restarting every rerun at that column would save 49% of the small-candidate CPU: 54 of 112 s.
     * But a restart needs the reduction's state modulo p at that column. In fast mode (int64 overflowed here) the Q run exists only modulo random 62-bit primes, so the state is not available. Exact checkpoints mean the proved run, which took 259 s on the README's instance.
     * The alternative, a run modulo a product of candidates that forks its state at each split, shares only the prefix among the 2–3 primes fitting in one word, so about 30% at best. It also needs resumable state in every engine.
     * So this is not worth building now.
   * **The bigger lever: now a theorem.** `docs/CERTIFICATE.md` §7 (Theorem 4) proves that p is bad in degree q iff some H_q(K_j, K_i; Z) or H_{q−1}(K_i; Z) has p-torsion (per-prime refinement of Obayashi–Yoshiwaki; checked independently against FLINT Smith forms on LM n = 28, 30). On LM only tors H_1(K_t; Z) matters, and the six bad primes on n = 90 all come from t ∈ [3564, 3568). The cheap necessary condition (p divides the product of pivot values over a value quadrant) excludes none of the 205 / 496 candidates, so classification through torsion needs actual torsion orders. That is step 4.
   * **Smaller remaining items:** factoring takes 8.5 s on one thread (parallelise across pivot values), and the small-candidate pool starts only after the big one finishes (one pool would avoid idle threads at the end).

3. **Make the default certificate exact all the way: done (19 Nov 2026).**
   * The default is now `proved`, and `auto` is a synonym. Random primes run only with `--mode fast`, and are labelled loudly: a WARNING on stderr, `"proof": false` and a `"warning"` entry in the JSON and in the Python certificate, and a Python `UserWarning`. Every certificate carries `"proof"`.
   * To make this affordable, exact arithmetic got:
     * inline limbs in `BigInt` (up to 256 bits);
     * a binary gcd on 128-bit words, with one-word shortcuts;
     * `QHyb`, rationals that are int64 pairs while they fit;
     * Henrici's formulas for sums and products.
   * The exact Q run on n = 90 went from 202 s to 24 s (fast mode: 2 s). Overall, proved costs 1.2× fast on n = 90 (126.7 s against 103.7 s) and 1.35× on n = 70 (6.9 s against 5.1 s), with the same bad primes.
   * Further: the exact run still spends most of its time in big-rational arithmetic. Fraction-free integer columns, which scale columns instead of keeping rationals, would remove most gcds; that is not done.
   * Tests: `t_exact` (BigInt identities, QHyb against plain big rationals) in `make test-chain`. The Python suite checks a torsion-heavy instance (Linial–Meshulam n = 60, int64 overflows): the default is proved with bad primes 2, 3, 922457715037; `auto` is the same; and fast agrees and is labelled in the module, the JSON and on stderr.

4. **Scale the integral machinery of #3, and classify candidates through torsion where it pays (CERTIFICATE.md §7). Howell sweeps and torsion trajectories: done (19 Nov 2026, branch `step4-howell`, on top of #7).**
   * **Classification by torsion orders: measured first (19 Nov 2026).** By Theorem 4 the bad primes in degree q are the primes of torsion in H_q(K_j, K_i; Z) and H_{q−1}(K_i; Z). For a value quadrant (rows born after s, columns born by t) of ∂_r, the torsion order of H_{r−1}(K_t, K_s) divides Δ(s, t) = ∏ π over the non-unit pairs in it. `PERSEUS_DUMP` now writes each non-unit pivot's birth and death; the counts come from `bench/quadrants.py` on the step-4 branch.

     | instance | values | quadrants with Δ ≠ ±1 (share) | non-unit pairs | candidates | bad |
     |---|---|---|---|---|---|
     | LM n = 70, tied (edges all at 1) | 2,401 | 727 (0.03%), one row threshold | 133 | 205 | 7 |
     | LM n = 90, tied | | one row threshold | 274 | 496 | 6 |
     | LM n = 40, distinct interleaved values | 1,480 | 1.2·10^5 (11%) | 30 | 6 | 6 |
     | LM n = 70, distinct interleaved values | 4,815 | 4.9·10^5 (4.3%) | 210 | 347 | 347 |
     | random metric, 300 points, H≤1 | 43,483 | 2.5·10^7 (2.7%) | 61 | 15 | 13 |
     | RP² Rips, 300 points, H≤2 | 18,452 | 8.6·10^7 (6–44% by degree) | 2 | 1 | 1 |
     | cubical white noise 96³ | 884,736 | 7.9·10^10 (20%) | 20 | 1 | 1 |
     | cubical white noise 24⁴ | 331,776 | 2.4·10^10 (14–29%) | 26 | 1 | 1 |

     The non-tied LM n = 40 result was checked independently by plain reductions over Q and F_p (`tests/fp_reference.py`): 2–13 bad, 17, 19, 23 harmless.
   * **Conclusion.** Torsion classification pays only where most candidates are harmless, and that is the tied case. On non-tied inputs almost every candidate is bad, and each bad prime needs its F_p barcode anyway (the certificate lists the changed intervals), so there is at most 2 of 15 reruns to save. Even so, the quadrant family there is two-parameter and huge. Do not build general two-parameter torsion classification.
   * **Vidit's decision (19 Nov 2026).** No general two-parameter classification. Build the sweep, starting with the tied case, validated against reruns and independent Smith forms. Expose the torsion trajectory itself (tors H_{d−1}(K_t; Z) with exponents at every t; for random-complex studies, Kahle–Lutz–Newman–Parsons). Handle d-dimensional Linial–Meshulam processes, and any filtration whose q-cells take few values.
   * **What was built (`howell.hpp`, `torsion.hpp`; CERTIFICATE.md §3 Lemma 5 and §7).**
     * *A Howell sweep* of a boundary matrix over Z/m, m any modulus (one word below 2^63, or BigInt): columns in filtration order, one basis vector per leading row with pivot ideal (d_r), extended gcds, annihilator multiples. For squarefree m, the rows with p ∤ d_r are the F_p lows (Lemma 5), so one sweep gives the F_p pairs of every prime in m. For m = ∏ p^k, Σ_r (k − min(k, v_p(d_r))) = log_p |span mod p^k|.
     * *Why not a plain run modulo a composite:* every candidate divides some pivot value, so such a run splits at every candidate (Lemma 3 style); the Howell form carries on through non-unit pivots instead.
     * *A correction to the plan above.* "One sweep over t replaces all 496 reruns" was wrong: it assumed one modulus holding every candidate, which is the modulus-Δ route that Vidit's second caution rules out. With 62-bit batches the cost is one sweep per batch and degree: 124 sweeps for 386 small candidates at n = 90.
     * *The tied-case restriction turned out unnecessary.* The sweep reads off F_p pairs directly, not relative torsion of quadrants, so it works for every filtration of an explicit complex. Absolute torsion needs only the column prefixes (s = −1), for any filtration too.
     * *Classification (`--classify-by auto|sweep|rerun`).* Small candidates are packed per degree into 62-bit moduli. A reference prime ℓ dividing no pivot value gives the Q pairs; its barcode must equal the Q barcode, or the code falls back to reruns. Big candidates (≥ 2^63) are still one run each modulo N.
     * *Torsion trajectory (`--torsion`, `torsion=True`).* For each bad prime p (Theorem 4: only bad primes have torsion), sweeps modulo p, then p^2, p^3, … until no exponent reaches k, give the p-primary exponents of tors H_q(K_t; Z) at every t. Output: per degree, the steps where the group changes, with invariant factors and primary parts. Composites that could not be factored are followed as such modulo N^k and flagged as groups. A split marks the trajectory incomplete.
   * **Validation.**
     * `tests/t_howell.cpp`: Lemma 5 against plain F_p reductions, and the length formula against brute-force spans; 6,000 random cases in both arithmetics; part of `make test-chain`.
     * Sweeps and reruns give identical bad primes and intervals on LM n = 40, 60, 70, 90 (tied and distinct values) and the Python fixtures.
     * The trajectory was checked against FLINT Smith forms at every t (`tests/torsion_flint.py`, needs python-flint, installed privately in `/tmp/pyflint`):
       * LM processes in dimension 2 (n = 18, 24) and 3 (n = 12, 13); only Z/2 at these sizes;
       * 20 random filtered chain complexes over Z, tied and distinct, invariant factors up to 1.7·10^7, primes up to 701, higher exponents.
     * On the benchmark processes, a full Smith form is too slow (over 20 min for one at n = 70). `tests/torsion_flint_large.py` instead eliminates unit entries exactly and runs FLINT on the residual (about 80 × 33). It agreed at 123 values at n = 70 and 71 at n = 90, all t in the torsion windows plus samples.
     * Python tests: a hand example, random chain complexes against a pure-Python Smith form (itself checked against FLINT on 3,000 matrices), the 98-bit-prime and composite-group fixtures, and command line = module.
   * **Results (`bench/certify_lm.py`, 2 cores, under the bench lock).**

     | instance | default (sweeps) | reruns | small candidates: sweeps / reruns | `--torsion` adds |
     |---|---|---|---|---|
     | LM n = 70, tied | 4.3 s | 7.0 s | 2.1 s (61) / 4.8 s (202) | 0.3 s |
     | LM n = 90, tied | 93.8 s | 125.5 s | 24.4 s (124) / 56.4 s (386) | 19.9 s |
     | LM n = 70, distinct values | 18.7 s | 31.4 s | 7.3 s (114) / 20.1 s (326) | 21.7 s |

     Trajectories found:
     * n = 70: H_1 passes through Z/2 ⊕ Z/11618403313260425604101352.
     * n = 90: a cyclic group of order 1.09·10^50, including the 117-bit prime, for three steps.
     * 3-dimensional LM, n = 25, 2,700 tetrahedra: H_2 passes through Z/8705060926506448518465431062162, with an 81-bit composite followed as a group.
   * **`auto` by measured cost (20 Nov 2026).** Making sweeps the default on every explicit input was a regression found before merge. On RP² Rips (300 points, sparse route, 1 candidate) the sweeps took 45 s against 0.5 s for the rerun: they skip clearing, and the reference sweeps alone cost about a hundred reruns there. Vidit asked for the replacement to be tested properly. `auto` now does the following:
     1. It reruns a sample (one candidate per thread, at least two; the answers are kept), and sets the budget to the mean time times the remaining candidates.
     2. It runs the reference sweeps under that budget, cancelling them past it.
     3. It predicts the batches from the reference times (same matrices).
     4. It sweeps only if reference plus prediction beat the budget. Batches running past twice the prediction are abandoned. With two candidates or fewer it reruns.

     `bench/classify_auto.py` runs every instance in rerun, sweep and auto mode (raw results in `bench/classify_auto.json`). The instances: LM tied (n = 70, 90), distinct values (n = 40, 70), d = 3 (n = 25), a random chain complex, RP² Rips via the sparse route, Rips with 0.9M tetrahedra plus an LM component (6 or 347 candidates), explicit cubical noise, and the CRT fixtures. The three methods agree on bad primes and intervals everywhere. auto matched the better method on every instance (README table). Its worst overhead was 0.17 s on the Rips + LM n = 40 mix, where it cut the reference sweeps off at the 0.26 s budget.
   * **#8 was closed** when its base branch (#7's) was deleted. The work continues in a new PR from `step4-howell` to `main`.
   * **Next, in order of payoff.**
     1. The 110 big candidates at n = 90 (39 s) are now the largest classification cost. Packing them into multi-word moduli does not pay, since schoolbook arithmetic is quadratic in the words. Options: Montgomery arithmetic for `ModBig` (it uses BigInt division now), and running them in the Howell sweep so that a split no longer restarts a run.
     2. `ModBig` sweeps are slow (most of the trajectory's 20 s at n = 90 is the 117-bit prime). Montgomery multi-word arithmetic, as in `run_mod_big`, would fix this.
     3. Rips and cubical inputs still rerun every candidate. They have few candidates (1–15 in the measurements), so this is low priority.
   * The integral outputs use a dense Smith form, capped at about 40M entries, and run only on explicit complexes. Replace this with sparse elimination down to a small residual, followed by a Smith form; the fill-in-free first phase of #3 is the starting point.
   * Then extend the integral outputs to cubical grids, which have torsion from dimension 3.

5. **Laurent (Novikov) coefficients, driven by applications.** Use SnapPy knot-complement triangulations and a Salvetti-complex model of a Milnor fibre as tests, and add the missing pieces in the order those tests need them:
   * irreducibility proofs beyond degree 2 (Berlekamp–Zassenhaus factoring over Z);
   * images over Q[t, t⁻¹];
   * the Z[t, t⁻¹]-module structure (residue fields F_p[t]/(h)).

6. **Parallel column reduction** (Morozov–Nigmetov lock-free reduction, as in giotto-ph) for Rips and cubical. *Done for 3D and 4D cubical (26 Dec 2026).* It is the most invasive change, and it multiplies whatever the earlier steps gain, so it comes after them.

7. **Small items, opportunistic or dropped:**
   * *H0-only Rips by a minimum spanning forest.* Prim's algorithm takes O(n²) time and O(n) memory, and the certificate is unimodular (graph incidence). It only helps `--maxdim 0`, and must match the enclosing-radius threshold and zero-length bars. Re-measure the review's 2.4–10×.
   * *Merging the cubical setup passes.* Births and gradient metadata could be written in one pass. The review's gain was in 2D, which the planar engine made moot. Drop it unless smoothed noise 192³ or 48⁴ shows a real gain; the review saw none on white noise 24⁴.
   * *Two threads in the planar engine:* dropped (see below).

8. **Release 6.1** when Vidit decides: PyPI, a new Zenodo version, the web page.

## Representative cycles (25 Dec 2026, branch `cycles`)

* `cycles.hpp` runs after the certified barcode, so the default path is untouched. A *model* gives boundaries and death cells; `ExplicitModel` and `RipsModel` exist. The engines record their explicit pairs only when `pairs` is set. The total order of the cells matters: `RipsBackend::Cell` documents the one the Rips engines use (level, apex flag, colex; in the H1 engine the triangle that kills an edge at once comes first in its level).
* **Trap:** the certificate and the pairing must come from the same matrix as the cycles. An earlier version certified the reduced complex (`algebraic_morse`) and took cycles on the original one: 535 of 12,000 tiny tied complexes failed. Hence no reduction with `--cycles`, and the test section "tiny, tied, unit pairs".
* **Next, in order:** (1) cubical, by pushing the Morse cycle through the chain map to the original complex (the planar engine needs its own route: region boundaries), as done for Čech (26 Dec 2026, `cech_cycles.hpp`); (2) record the pairing during the certified run instead of running once more; (3) a cheap shortening step; (4) Laurent coefficients.
* **Mutation check:** 13 deliberate bugs (order, implicit pairs, signs, essential chains, scaling, pairing prime) were each detected by `tests/test_cycles.py`. Repeat this when touching the order or the implicit pairs.

## Cocycles, a drop-in for ripser.py, faster H2 (26 Dec 2026, branch `cocycles`)

* Why: ripser.py has by far the most users of the Rips packages. `perseus/compat.py` is plain Python on two private entry points (`_rips_f32`, `_flag_f32`).
* Rule kept: nothing ships that loses. `bench/ripser_py.py` first showed losses in H2 on noise, and a separate race on sparse matrices and vertex births a 40× loss. Hence the windowed coboundaries and neighbour lists (`docs/TECHNIQUES.md` §4.11). Race sparse input too after any change to the routing.
* **Traps:** a cocycle on an edge-collapsed complex is not one on the complex, so no collapse with cocycles. Over Q with maxdim ≥ 2 the H1 engine orders cells differently from the certified run, so its cocycles are not covered by the candidates (`docs/CERTIFICATE.md` §9). `perseus.compat` must keep rounding to float32: doubles split ties and add tiny bars ripser.py does not have.
* **Mutation check:** 11 changes to the new H2 code against the old engine as oracle, on barcodes, pairs, column counts and exact pivots: the 8 harmful ones were caught, the other 3 do not change the result.
* **Next:** giotto-ph's `ripser_parallel` interface (generators); cubical cycles.

## 3D and 4D cubical engine (26 Dec 2026, branch `cubical-compact`)

* Why: CubicalRipser 0.1.0 is multithreaded and had overtaken 6.1 in 3D on two threads. `docs/TECHNIQUES.md` §4.6 describes the new storage, pruning and threading.
* CubicalRipser is GPLv3 and Perseus is MIT: compare with it, but do not read its source while working on this engine.
* Lessons: compare with a build **without** `-march=native`, which is what the wheels are; `make` does not rebuild when only the flags change (use `make -B`). A faster matching with another cell order made V-paths 30% longer and was dropped.
* Not measured: more than two cores. Serial parts left: the union-finds of degrees 0 and d−1, sorting the critical cells within one dimension, collecting the bars.

## 4D white noise (31 Dec 2026, branch `cubical-noise-4d`)

* Why: CubicalRipser 0.1.1 (27 Dec 2026) is 20–25% faster than 0.1.0 and had overtaken us on 4D white noise.
* A profile showed about 950 instructions and 12 mispredicted branches per path cell, few cache misses, and false sharing between the threads' scratch vectors. `docs/TECHNIQUES.md` §4.6 describes the element matching and the new path walk.
* The choice of matching matters twice: for the time to find it and for the length of the V-paths. Measure "path cells visited" (`PERSEUS_DEBUG=1`) with any change to it.
* **Mutation check:** 12 deliberate bugs. Nine are caught by `tests/t_cubical_morse.cpp` with 300 trials. The other three only delay the merging of paths that meet: the sums cannot change, only the time.
* **Next, if needed:** the reduction in degree 1 is now the largest part on 48⁴ (long columns), then the paths.

## Čech, after the edge engine (26 Dec 2026)

* H1 with long bars in high dimension is settled by `cech_h1.hpp` (TECHNIQUES 4.13). H2 and H3 with long bars in d ≥ 7 are fast up to about 1,000 (H2) and 200 (H3) points, by brute force made cheap (`cech_dense.hpp`, TECHNIQUES 4.16, 26 Dec 2026). That is still n^4 and n^5. Beyond, the sweep of 4.13 (visit each cell at a lower bound for its critical cofaces, park it when it outlives the limit) should extend to triangles, with the scan of 4.16 as its kernel; the other plan is the duality in `docs/CECH_LONG_BARS.md` on branch `note-cech-long-bars`.
* **Rips, where others are or were faster (27 Dec 2026, `bench/rips_inprocess`).** In process, matrix in memory, F_2. H1: faster than RedZeD on all 18 inputs since the bitset store (TECHNIQUES 4.18). H2 and H3: faster than RedZeD on all 18 inputs that anyone finishes in 8 s, since the cocycle tables (4.19), the pass over all classes (4.20) and the H1 engine inside longer runs. Open:
  * 400 points on a flat torus in H3: two minutes and 1.1 GB with the pass and its paged labels (1 Jan 2027). Before, a single column grew until the memory was full; a column whose queue passes 256 MB now hands over to the pass. Most of the time goes into a million classes that are born and die in the same level: a shortcut for them would be next.
  * Settled for O(3) in H3 over Q (1 Jan 2027, whole process): the second condition of the collapse rule (TECHNIQUES 4.4) collapses first, as 6.1.0 always did. `o3_1024` 0.060 s against 0.066 s for 6.1.0, `o3_4096` 0.58 s against 0.71 s. Over F_2 both are 5 to 10% slower than 6.1.0, since the engine is built once to decide and again on the collapsed graph. After any change to the rule race large sparse graphs too (`bench/collapse_choice/gen_large.py`): the older sets have none in H3.
* H2 over Q of 3,096 points on O(3) at threshold 2.0034 takes seven minutes: 68 s for the exact run, the rest for 40 candidate primes, one run each (11 are bad, up to 1499). Over F_2 it is 13 s.
* H1 over Q on random metrics (450 points) takes more than 10 s, against 0.04 s over F_2.
* **Robustness (27 Dec 2026, branch `cech-robust`, TECHNIQUES 4.17).** Random clouds and exact integer grids do not test the filters. Lattices with a step like 1/7, rotated lattices and points 1e-15 apart do, and they gave wrong barcodes before. After any change to a filter run `t_cech_robust 6000 <seed>` with a few seeds, not only `make test-cech`.
* The Python module is one source file per family of engines (`python/src`, 27 Dec 2026): 2.6 GB of memory to compile the largest, instead of 4.8 GB for all in one. The cost is the number of coefficient types times engines per file. The command-line program is still a single file: 4.1 GB.
* Not done yet in the edge engine: parallel commits (the reductions, 20–40% of the sweep, run in order), and a version without the n × n matrix for more than 24,000 points.
* The plane has its own engine now (`cech_plane.hpp`, TECHNIQUES 4.15), faster than GUDHI on every input tried.
* GCC scalarises 512-bit compiler vectors in a translation unit not compiled for AVX-512, even inside a function with that target, so portable GCC builds use the AVX2 kernels. Clang does not have the problem.

## Tried and measured, not adopted (do not repeat without a new idea)

* **Planar engine (PR #2):**
  * compact node records indexed by filtration rank, and remapping through rank tables: slower;
  * a full-grid pointer-compression pass: slower on every input. Compression from the candidates' neighbours only is kept, and switched on automatically for large sparse inputs;
  * prefetch distance tuning and second-stage prefetch: no measurable change at 4096²;
  * pointing at the middle of the neighbour arc: no measurable change.
  * Running H0 and H1 on two threads conflicts with the H1-first skip; it would save about 0.35 s at 4096². Dropped: step 6 supersedes it.
* **Degree-1 reduction of white noise 48⁴ (before the bit tree):**
  * storing the reductions V instead of the reduced columns, as Ripser does: 5–9× more merged entries, 10× slower;
  * reducing degree 1 by homology: 83 s against 29 s.
* **Bit-tree threshold:** 128–512 entries measured alike; 2048 and 8192 were slower; 512 is the default.

## Test commands

* `make perseus`: the command-line binary.
* `make test-cubical`:
  * `t_cubical_morse` (gradient against classic over F_2, F_3, F_5 and Q, with certificates), also run with `PERSEUS_LONG_COLUMN=0`, which sends every column through the bit tree;
  * `t_bitcol` (the bit tree against a `std::map`, over F_2, F_3, F_7, multi-modular Q and Q64);
  * on PR #2, also `t_cubical_planar`.
* `python3 tests/run_tests.py B E F G`: differential tests. Sections A, C and D need Ripser, p2ref and Perseus 5, which are not on the test machine.
* `PYTHONPATH=<private target> PERSEUS=./perseus python3 tests/test_python.py`: Python tests.
* `PYTHONPATH=<private target> python3 tests/fuzz_cubical.py N [seed]`: fuzzing against CubicalRipser and between engines.
