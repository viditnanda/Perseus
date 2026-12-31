# The Q certificate

Perseus 6 reports the barcode over Q and the set of *bad primes*: the p for which the barcode over F_p
differs. This note says exactly what is guaranteed and why.

## 1. Candidates

Let D be the filtered boundary matrix and run any column reduction R = D V over Q (V upper unitriangular,
R reduced).

**Lemma 2.** If a prime p divides no numerator and no denominator of a pivot value, then the same reduction
taken mod p is a valid F_p reduction with the same pivots, hence the same barcode.

*Proof.* Every multiplier has a pivot value as denominator, so every intermediate entry is p-integral. An
addition whose multiplier vanishes mod p is the identity mod p. Each pivot is nonzero mod p and the entries
below it are zero, so every column keeps its lowest entry and the pairing is unchanged. ∎

So the bad primes lie among the prime factors of the pivot values, and each candidate is settled by a rerun
mod p. That rerun starts in the first degree where p divides a pivot, because lower degrees and their
clearing data are unchanged. §7 says which candidates are bad in terms of the filtration itself: exactly the
primes of torsion in its relative integral homology.

**Pivot values are invariants.** Let (i, j) be a pair. Let J be the paired columns c ≤ j with low(c) ≥ i,
and I their lows: the pairs nested in (i, j). Then R[I, J] is triangular, and Cauchy–Binet with the
unitriangular V gives det D[I, J] = det R[I, J] = ±∏_{c∈J} π(c). Removing (i, j) gives

    π(i, j) = ± det D[I, J] / det D[I \ i, J \ j].

The pivot values therefore depend only on D and the filtration order, not on the reduction. Lower-left
blocks map to lower-left blocks under anti-transposition, so cohomology gives the same values. The test
suite checks this exactly, in exact arithmetic, across all three explicit reduction directions
(`exact_oracle.py`: identical values on 150 random torsion-rich complexes). Two engines are annotation
algorithms rather than column reductions: forward cohomology, and the Rips H1 engine. For those the
identity is verified by these tests but not yet written up as a proof.

**The cubical Morse engine reduces a different matrix.** It reduces the Morse complex M of a filtered
discrete gradient (`cubical_morse.hpp`), not D. Its entries are integer sums over gradient paths. They need
not be ±1: in 4D, entries ±2 occur. M is filtered chain-homotopy equivalent to the cubical complex over Z,
because every matched pair lies inside one filtration step. So over every field F_p and over Q the two
barcodes are equal, and so the bad primes are the same. Lemma 2, applied to M, puts them among the prime
factors of M's pivot values. Those values are invariants of M, not of D. The *candidate* list can therefore
differ between the engines; for example, a pivot of 2 adds the candidate 2. Each candidate is settled by a
rerun, so the list of *bad* primes does not change. Before reducing, the engine deletes columns and rows of M that union-finds and apparent pairs have already settled over every ring
(`docs/TECHNIQUES.md` §4.6); the pairs and the pivot values stay the same. Fast mode bounds the minors of M by Hadamard, using
the norms of M's columns (the largest m of them, for pairs bounded by m).

## 2. Three ways to run the Q reduction

**proved** (`--mode proved`, the default; `--mode auto` is the same). Exact rational arithmetic. Each degree is
tried with int64 numerators and denominators, with every operation overflow-checked. A degree that overflows
is rerun exactly with rationals that stay in int64 while they fit and use big integers where they must
(`QHyb` in `ring.hpp`). The barcode and the pivot values are exact, so Lemma 2 applies as stated, and the
output says `"proof": true`. Until 19 Nov 2026 the default (`auto`) switched to fast mode when int64
overflowed, so on torsion-heavy inputs the default answer was not a proof; it no longer does.

**fast** (`--mode fast`, only when asked for). It is not a proof, and every output says so: a WARNING on
stderr, `"proof": false` and a `"warning"` entry in the JSON and in the Python certificate, and a Python
`UserWarning`. The reduction is carried modulo K primes drawn uniformly at random from
[2^61, 2^62). The primes are distinct. They come from ChaCha20 keyed by a fresh 256-bit seed from the
operating system's random source (`std::random_device`), and the seed is reported.

*Seeds.* The bound below is a probability over the seed, for a seed drawn after the input is fixed. It says
nothing about a seed chosen beforehand: for any given seed one can build an input that fools it. So
`--seed` reproduces a run (same primes, same answer) but does not certify it. Such runs report
`"barcode_certified": false`, `"seed_supplied": true`, `"complete": false`, and bad primes "conditional on
the supplied seed". The seed has 256 bits, so the seed space itself contributes at most 2^-256, and the
analysis treats ChaCha20's output as uniform, the standard assumption for a cryptographic generator.
Perseus 6.0's first build took 64-bit seeds into a non-cryptographic generator and certified runs with a
supplied seed; with a fixed seed an input can be built to defeat it.

*Faithfulness.* Each lane computes the Q reduction mod its prime, up to the first Q-pivot that the prime
divides: until then it drops exactly the entries that vanish mod p, and those additions are no-ops mod p.
If such a pivot vanishes in some lanes but not all, the run is flagged and repeated with fresh primes. It
goes wrong undetectably only if **every** lane prime divides a nonzero integer that the input fixes:

* the numerator of a Q-pivot, which makes the column look zero or its pivot move;
* numerator ∓ denominator of a non-unit Q-pivot, which makes it look like ±1, so it is never factored;
* a ≠ v·b for a wrong reconstruction a/b of a pivot v (see below).

*Bound.* Every minor of the matrix reduced in degree k has log2 |det| ≤ h_k, by Hadamard over rows or over
columns, whichever is smaller (engines record h_k). A positive integer below 2^(h+2) has at most
m = ⌊(h+2)/61⌋ prime factors in the window, and the window contains N ≥ 5.39·10^16 primes. This is a
rigorous lower bound from Dusart's estimates for π(x). Therefore

    Pr[wrong barcode or wrong candidate set] ≤ Σ_k 3 P_k (m_k / N)^K  +  Σ_reconstructed (m'/N)^2,

with P_k at most the number of pairs in degree k, the probability being over the fresh seed. The bound
holds for every input; there is no assumption about where the input came from. Perseus adds lanes until it
is below 2^-64 (`--target`) and reports it.

*Reconstruction.* A non-unit pivot is reconstructed by Wang's method from all lanes but two. It is accepted
only if it agrees with those two independent lanes. Degrees holding non-unit pivots are rerun with more
fresh lanes (4, 8, 16, 32) as needed, and each rerun must reproduce the pairing of the first run.

## 3. Classifying candidates

Candidates below 2^63 are settled by reruns over F_p, in parallel. Every candidate is rerun from the first
degree k0 in which it divides a pivot, reusing the Q run's clearing data below k0. This is valid by Lemma 2:
the prime divides no pivot in degrees below k0, so the F_p run agrees with the Q run there. It is essential
that k0 be the *first* such degree. A number that turns up in several degrees (say 3N in degree 1 and N in
degree 2) keeps the earliest. A rerun from a later degree would miss every change below it. The first build
of Perseus 6.0 could keep the later degree for a composite cofactor and miss its primes entirely when the
later degree showed no change.

Pivot values are factored by trial division, then by dividing out primes already found from other pivots,
then by Pollard–Brent rho with batched gcds, then by gcds between the leftover cofactors. Large primes and
unsplit composites are **not** factored further. Each such number N is classified by a single run modulo N
itself, using multi-limb Montgomery arithmetic:

**Lemma 3.** Run the reduction over Z/N, for N odd and possibly composite. Suppose every pivot is either a
unit mod N or, if it shares a factor with N, the run stops and reports gcd(pivot, N), splitting N. If the
run finishes without a split, then for every prime p dividing N it is a valid F_p run with the same pivots.
Hence all prime factors of N have the same barcode.

*Proof.* As for Lemma 2. A pivot that is a unit mod N is nonzero mod every p | N. A dropped entry is zero
mod N, hence mod p. An addition with a multiplier that vanishes mod p is the identity mod p. ∎

So the certificate can say "every prime factor of N is bad, with these interval changes" without knowing
the factors (`"every_prime_factor_of": true` in the JSON). It is still complete. A split refines N, and
the parts are classified in turn. Lemma 3 applies whether or not N is prime, so primes above 2^64, which
Miller–Rabin only identifies as probable primes (`"probable_prime": true`), need no primality proof.

**Classification by Howell sweeps (explicit complexes; the default since 19 Nov 2026).** For simplicial, cell and
simplicial-set inputs, the candidates below 2^63 are not rerun one by one. They are packed into squarefree moduli
m < 2^63, and each m is handled by one sweep of a boundary matrix over Z/m (`howell.hpp`, `torsion.hpp`). The sweep
takes the columns of d_j in filtration order and keeps a Howell basis of their span (Howell, *Spans in the module
(Z_m)^s*, Linear and Multilinear Algebra 19 (1986); Storjohann's thesis, ETH 2000, ch. 4). There is one vector per
row, the row of its lowest nonzero entry, whose entry there generates an ideal (d_r), d_r | m. A vector arriving on a
taken row is reduced when d_r divides its entry, and otherwise combined with the row's vector by an extended gcd.
Every basis vector u with d_r ≠ 1 also sends its annihilator multiple (m/d_r) u down to lower rows.

**Lemma 5.** Let m be squarefree and p | m. After the first c columns, the rows r with p ∤ d_r are exactly the lows
of a column reduction over F_p of those c columns. Hence the column at which p stops dividing d_r is the column paired
with r over F_p.

*Proof.* Z/m is the product of the fields F_q, q | m, and every step of the sweep acts componentwise. Under the
projection to F_p, a basis vector with p ∤ d_r keeps a unit on row r and zeros below. A vector with p | d_r becomes a
vector supported on lower rows, and it is a unit multiple of the projection of (m/d_r)u, because m/d_r is a unit mod p.
That annihilator multiple was inserted. By induction on the insertions, the projections of the basis vectors with
p ∤ d_r span the F_p-span of the columns so far, and they are in echelon form with distinct lowest rows. The lowest
rows of an echelon basis of the span of the first c columns are the lows of every column reduction of them. ∎

The F_p pairs of a prime are read off its sweep in the degrees where it divides a pivot value. In every other degree
they are the pairs of a *reference* sweep, modulo a prime ℓ ∈ [2^62, 2^63) dividing no pivot value. By Lemma 2,
F_ℓ, F_p in those degrees, and Q all have the same pairs at the level of values. The prime's F_p barcode is assembled
from these pairs and compared with the Q barcode. Before any prime is judged, the reference's own barcode must equal
the Q barcode in every degree it covers. If it does not, nothing is claimed and the candidates are rerun. Nothing in
this is random: it is exact arithmetic modulo known integers. `tests/t_howell.cpp` checks Lemma 5, and the length
formula of §7, against plain F_p reductions and brute-force enumeration of spans on random integer matrices. The test
suite checks that sweeps and reruns give identical bad primes and intervals.

*Cost, and when to sweep.* The sweeps cost one run per batch and degree, plus one reference run per degree. They do not use clearing, so they pay only when there are many candidates and the matrices reduce cheaply without it, as on Linial–Meshulam processes. On a Rips complex with a few candidates they can be a hundred times slower than reruns. `--classify-by auto` (the default) therefore decides by measured cost:
1. It reruns a sample of candidates (one per thread, at least two) and keeps their answers. Their mean time, times the number of remaining candidates, is the budget.
2. It runs the reference sweeps under that budget, and stops them if they alone exceed it.
3. It predicts the batch sweeps from the reference times, since they reduce the same matrices, and sweeps only if reference plus prediction beat the budget. A safety deadline abandons batches that run past twice their prediction.
4. With two candidates or fewer, it simply reruns.

A wrong guess costs at most about one rerun budget. `bench/classify_auto.py` checks this on Linial–Meshulam processes, chain complexes, Rips complexes and mixtures of the two (`docs/ROADMAP.md`, step 4). `--classify-by sweep` always sweeps, and `--classify-by rerun` always reruns. Candidates of at least 2^63, and composites that could not be split, are still settled by runs modulo N (Lemma 3).

## 4. What the output says

* `mode`: `proved`, `fast`, or `unimodular` (the planar engine, §5: no arithmetic needed).
* `guarantee.barcode_certified`: false only if every set of trial primes was unlucky, or two independent
  runs disagreed. Then nothing is claimed.
* `guarantee.log2_error_bound` (fast mode): the bound of §2.
* `bad_primes_status`: `complete` (every candidate classified), `candidates only` (`--no-classify`), or
  `incomplete`.
* `complete`: true when the barcode is certified and the bad primes are completely described.
* `torsion` (with `--torsion`; explicit complexes): the torsion of H_q(K_t; Z) at every value t where it changes
  (§7). `proof` there is the certificate's: the sweeps are exact, but the primes they follow come from the
  candidate list, which `--mode fast` only makes probable.

## 5. Planar inputs: a proof by total unimodularity

The planar engine (`cubical_2d.hpp`, `docs/TECHNIQUES.md` §4.7) handles top-cell filtrations of 2D grids
without periodic axes. Its certificate needs no arithmetic. The output says mode `unimodular`, with arithmetic
"none needed: totally unimodular boundary matrices". The argument has two steps.

**The engine reduces graph incidence matrices.**
* Degree 0 is the persistence of the filtered graph G0: its vertices are the present pixels and its edges join
  8-adjacent pixels. An edge enters with its later end. The closed squares of a set of pixels are connected
  exactly when the pixels are 8-connected, so H0 of the filtered complex X_s equals H0 of G0 at every s, over
  every coefficient ring, compatibly with inclusions.
* Degree 1 is, by Alexander duality in S², the degree-0 persistence of the complement, swept downwards. That is
  the filtered graph G1: its vertices are the pixels, the absent pixels and one node for the outside; its edges
  join 4-adjacent cells and border cells to the outside. Over any coefficient ring,
  H̃_1(X_s) ≅ H̃^0(S² − X_s), naturally in s.
* The union-finds are the standard reductions of the boundary matrices ∂_1 of G0 and G1. Each column has
  entries +1 and −1 in the rows of its two ends.

**Incidence matrices are totally unimodular.** The incidence matrix of a directed graph is totally unimodular:
every square minor is 0 or ±1 (Poincaré; Schrijver, *Theory of linear and integer programming*, §19.3). Every
pivot value of a reduction is a ratio of minors of the blocks of nested pairs (§1, "Pivot values are
invariants"). Here those are
±1, so no prime divides a pivot value. The rank of every block is the same over Q and over every F_p. The
barcode is therefore the same over Q and every F_p, and the set of bad primes is empty. The Q barcode itself is
exact: the union-find never forms a non-unit coefficient.

The same conclusion has a homological proof. For a filtration of subcomplexes of the plane, every relative
group H_q(X, A; Z) is torsion-free. By Alexander duality, H_1(A) → H_1(X) is dual to restriction
H̃^0(S² − A) → H̃^0(S² − X). That restriction is the pullback of locally constant functions along the map of
component sets, and its cokernel is free. H_2(X, A) ≅ ker(H_1(A) → H_1(X)) is free, and so is H_0(X, A).

Periodic 2D grids (a torus, cylinder or annulus) are not planar. They go to the classic engine, whose
certificate does the arithmetic of §2. A torus has no torsion, but its essential classes are not given by
duality in S². Three-dimensional inputs can have torsion: a (2,1) curve on the core of a solid torus gives Z/2.

## 6. Chain complexes over Z, magnitude homology and Laurent coefficients

**Integral outputs** (`--integral`, `--image`, `integral=True`, `image=(s, t)`). The integral homology of the whole
complex and the image of H_*(K_s; Z) → H_*(K_t; Z) are exact. Smith forms of sparse or nearly unimodular blocks
use the classical algorithm in int64 with overflow checks; other blocks use the modular algorithm of `smith.hpp`
(`TECHNIQUES.md` 5.3), every step of which is proved: the rank from below by a nonzero minor mod p and from above
by the vanishing of every bordered minor (Schur complement modulo primes whose product exceeds twice their
Hadamard bound), det B by the Chinese remainder theorem against the Hadamard bound, each solve by an exact
check B y = D b, and the rest by Smith forms over Z/N, which are reductions of the one over Z. Random right-hand
sides only affect the running time. Lattice quotients use column echelon forms in int64, repeated with bigints when
a check fails. They are computed on the residual
complex of the algebraic Morse reduction (`TECHNIQUES.md` 5.2), which is filtered chain homotopy equivalent to
the input over Z; the tests check on random complexes that the reduction changes neither the groups nor any
image. The F_p barcodes of the bad primes are reruns over F_p of the primes the Q certificate found, so they
carry the Q certificate's guarantee (and its seed, in fast mode). Primes that the certificate only knows as
"every prime factor of N" get no separate barcode; their intervals are in `bad_primes` as before.

**Every cell born at the same value.** With `--integral` (`integral=True`), if every residual cell is born at one
value b, no reduction over Q runs. By universal coefficients, H_k(K; F_p) has dimension free_k + t_k(p) + t_{k−1}(p),
where t_k(p) counts the torsion coefficients of H_k(K; Z) divisible by p, and H_k(K; Q) has dimension free_k. Every
class is born at b, so the barcode over Q is free_k bars [b, ∞) in degree k, and over F_p it has t_k(p) + t_{k−1}(p)
more. Within the residual complex the zero-length bars in degree k number rank d_{k+1} over the field, which is rank_Z d_{k+1} − t_k(p) over F_p.
Each cancelled Morse pair contributes one additional zero-length bar at its original degree and birth
over every field, even if the residual complex has smaller dimension.
So the bad primes are exactly the prime factors of the torsion coefficients in degrees up to maxdim, each first in
the lowest degree that has one, with the intervals above. The certificate says `"mode": "proved"`, with arithmetic
"derived from the integral homology", and has no pivot values. Torsion coefficients are put over a coprime base,
and each base element is factored by trial division and Pollard–Brent; what is not split is reported as
"every prime factor of N", which is exact here too, because every prime factor of a base element divides the same
coefficients. The same holds for the F_p barcodes of the bad primes. `--no-classify`, `--torsion` and representative cycles still
take the usual route.

**Magnitude homology.** MH_{k,l}(G; Z) is computed exactly: the complexes are enumerated in full, reduced over Z
by unit pairs, and the residual is put in Smith form. The torsion is exact, not inferred from ranks over fields.

**Laurent coefficients.** Lemma 2 holds over any discrete valuation ring O with fraction field K and residue
field k, with the same proof: if every pivot value of a reduction over K is a unit in O, the reduction is defined
over O and its reduction to k is a valid reduction with the same pivots. Perseus uses it twice.

* O = Q[t]_(f), f ∈ Q[t] irreducible, f ≠ t: residue field Q[t]/(f). A pivot value is a unit there unless f
  divides its numerator or its denominator. So the bad irreducibles are among the irreducible factors of
  the numerators and denominators of the pivot values over Q(t). Like the rational pivot values, these are
  ratios of minors of the filtered matrix, independent of the reduction.
* O = Z[t]_(p), the polynomials over Q whose denominators have content prime to p: residue field F_p(t).
  A pivot value c·a/b, with a and b primitive integer polynomials and c ∈ Q, is a unit unless p divides the
  numerator or the denominator of c (Gauss's lemma). So the bad primes of the barcode over F_p(t) are among the
  prime factors of those contents.

The polynomial candidates are not factored into irreducibles. Their gcd-free basis is computed, with linear factors
split off by the rational root test. Each basis element g is settled by a reduction over Q[t]/(g), run as if it
were a field. This is the analogue of Lemma 3. If a pivot is not invertible modulo g, the gcd splits g and the
parts are settled separately. If the run finishes, then for every irreducible factor f of g it is a valid run
over Q[t]/(f) with the same pivots, so all of them have the barcode it found. An entry with `"irreducible": true`
(degree 1, or degree 2 with a non-square discriminant) names one irreducible. `"every_irreducible_factor_of": true`
means the answer holds for every irreducible factor of the polynomial given.

For the homology of the whole complex over Q[t, t^-1], the Smith form is computed by row and column operations
that multiply by nonzero integers and powers of t, then divide by integer contents. If p divides none of these
integers and none of the contents of the final pivots, the same operations are invertible over Z_(p)[t, t^-1].
Then H_*( ; F_p[t, t^-1]) is the reduction mod p of the rational answer: the same free ranks, and the invariant
factors (primitive integer polynomials, so none vanishes mod p, and the divisibility chain survives) reduced mod p,
with units dropped. Every prime dividing a recorded integer is a candidate. Each candidate is settled by a Smith
form over F_p[t]. `homology_bad_primes` lists those where the answer is not the reduction. `complete` is false
only if some recorded integer could not be factored (`unresolved`).

What this is not: a computation of the Z[t, t^-1]-module. That ring has dimension 2, and its modules are not
determined by their fibres over Q and the F_p. Nor is it a computation over the residue fields F_p[t]/(h) or
over the Novikov ring Z((t)).

## 7. Which primes are bad: torsion in relative homology

Obayashi and Yoshiwaki proved that the degree-q persistence diagram of a finite filtration is the same over
every field if and only if H_q(K_j, K_i; Z) is free for all i < j and H_{q−1}(K_i; Z) is free for all i
(*Field choice problem in persistent homology*, Discrete Comput. Geom. 70 (2023) 645–670, Theorem 1.6). Luo
and Henselman-Petrusek proved that a pointwise free, finitely generated persistence module over a PID splits
into interval modules if and only if every structure map has free cokernel (*Interval decomposition of
persistence modules over a principal ideal domain*, arXiv:2310.07971). Their sequel extends this to infinite
index sets and, when every H_q(K_i; Z) and H_{q−1}(K_i; Z) is free, shows that the integral persistence
module splits if and only if the diagram is field-independent (arXiv:2511.07614, Theorem 5.1). These results
quantify over all fields at once. The certificate needs them one prime at a time: for which p does the
barcode over F_p differ from the one over Q? The refinement below answers this. It follows by localising at p.

Index the filtration by its distinct values, ∅ = K₋₁ ⊂ K₀ ⊂ … ⊂ K_N. This is the barcode Perseus compares,
so ties are absorbed. Groups with i = −1 are absolute: H_q(K_j, K₋₁) = H_q(K_j).

**Theorem 4 (field choice, one prime at a time).** Let p be a prime and q ≥ 0. The degree-q barcodes over
F_p and over Q agree if and only if

* (a) H_q(K_j, K_i; Z) has no p-torsion for every −1 ≤ i < j ≤ N, and
* (b) H_{q−1}(K_i; Z) has no p-torsion for every 0 ≤ i ≤ N.

Hence the barcodes agree in all degrees ≤ M if and only if H_q(K_j, K_i; Z) has no p-torsion for every
q ≤ M and every −1 ≤ i < j ≤ N; condition (b) in degree q is condition (a) with i = −1 in degree q − 1. So
the bad primes are exactly the primes dividing the order of the torsion subgroup of some relative group.
Taking all primes together recovers Obayashi–Yoshiwaki, because Q and the F_p are, up to isomorphism, the
prime fields, and a barcode over a field depends only on its characteristic.

*Proof.* Let R = Z_(p). This is a PID with residue field F_p and fraction field Q, and it is flat over Z, so
H(C ⊗ R) = H(C) ⊗ R. A finitely generated abelian group has no p-torsion exactly when its localisation at p
is torsion-free. It therefore suffices to count torsion over R. The degree-q barcode over a field F is
determined by the ranks β^{i,j}_q(F) = rank(H_q(K_i; F) → H_q(K_j; F)), for 0 ≤ i ≤ j ≤ N.

*Step 1 (ranks of matrices).* For −1 ≤ a ≤ b, let ∂^{a,b}_r : C_r(K_b) → C_{r−1}(K_b)/C_{r−1}(K_a) be
the induced map. This is an integer matrix, with columns the r-cells of K_b and rows the (r−1)-cells of
K_b − K_a. Write r_F for its rank over F. Let Z and B denote cycles and boundaries. Then
β^{i,j}_q = dim Z_q(K_i) − dim(Z_q(K_i) ∩ B_q(K_j)), and Z_q(K_i) ∩ B_q(K_j) = C_q(K_i) ∩ B_q(K_j). The
image of ∂^{i,j}_{q+1} is B_q(K_j)/(B_q(K_j) ∩ C_q(K_i)). So

    β^{i,j}_q(F) = dim C_q(K_i) − r_F(∂^{−1,i}_q) − r_F(∂^{−1,j}_{q+1}) + r_F(∂^{i,j}_{q+1}).

*Step 2 (one matrix).* Put an integer matrix A in Smith form over R: invertible matrices times
diag(p^{a_1}, …, p^{a_r}, 0, …). Then r_Q(A) = r and r_{F_p}(A) = #{k : a_k = 0}. So r_Q(A) − r_{F_p}(A)
is the number of a_k ≥ 1, which is the number of cyclic summands of the torsion of coker A ⊗ R.

*Step 3 (the cokernels are relative homology).* Let D = C(K_b)/C(K_a), a free complex. The map
C_r(K_a) → C_{r−1}(K_b) lands in C_{r−1}(K_a), so the image of ∂^{a,b}_r is B_{r−1}(D) and its cokernel is
D_{r−1}/B_{r−1}(D). In the exact sequence

    0 → H_{r−1}(D) → D_{r−1}/B_{r−1}(D) → B_{r−2}(D) → 0

the right-hand term is a submodule of the free module D_{r−2}. It is therefore free, and the sequence splits.
Hence tors coker ∂^{a,b}_r ≅ tors H_{r−1}(K_b, K_a), over Z and over R. Write t_r(a, b) for the number of
cyclic summands of tors H_r(K_b, K_a; R), with t_r(a, a) = 0.

*Combining.* Steps 1–3 give, for 0 ≤ i ≤ j ≤ N,

    β^{i,j}_q(Q) − β^{i,j}_q(F_p) = t_q(i, j) − t_{q−1}(−1, i) − t_q(−1, j).

(⇐) Under (a) and (b) every term on the right vanishes, so every rank agrees, and so do the barcodes.
(⇒) If the barcodes agree, take i = j. The left side vanishes, and t_q(i, i) = 0, so
t_{q−1}(−1, i) + t_q(−1, i) = 0. Both terms are non-negative, so both vanish: this is (b), and (a) for
i = −1. Then for i < j the identity gives t_q(i, j) = 0, which is the rest of (a). ∎

The identity is sharper than the theorem. Each rank β^{i,j}_q can only drop over F_p, and it drops by
exactly the torsion count above.

*Checks.* Checked independently: Smith forms of every K_t (FLINT) on Linial–Meshulam processes with n = 28
and 30 give exactly the bad primes Perseus reports: {2}, with torsion at a single step; {2, 7}, with torsion on
t ∈ [340, 360]; and none in the controls.

*Other engines.* The cubical Morse engine reduces the Morse complex M (§1). M is filtered chain-homotopy
equivalent to the cubical complex over Z, so both have the same relative groups, and the theorem applies to M
unchanged.

**What the pivot values already say.** Fix a degree r and values s < t, and take the value quadrant of ∂_r
whose rows are the (r−1)-cells born after s and whose columns are the r-cells born by t. This is ∂^{s,t}_r,
with zero rows added. By the pairing lemma, its rank is the number of pairs (σ, τ) with σ in the rows and τ in
the columns. The argument of §1 shows that these pairs index a nonsingular square minor with
det = ±∏ π, the product of their pivot values. It is a maximal minor, and the product of the elementary
divisors is the gcd of all maximal minors. So |tors H_{r−1}(K_t, K_s; Z)| divides ∏ π over the quadrant,
and p-torsion there requires p to divide that product.

This condition is necessary but not sufficient, because a single minor can be divisible by p even when the
gcd of all of them is not. It also excludes nothing in practice. On the two Linial–Meshulam instances of
`bench/certify_lm.py` (n = 70 and 90), every one of the 205 and 496 candidates divides some quadrant
product. Proving a candidate harmless needs the torsion orders themselves.

**Ties: Linial–Meshulam.** Here the whole 1-skeleton of the simplex has value 1 (vertices enter with their
edges), and triangles follow one per value. So K₀ is the 1-skeleton. For i ≥ 0 the quotient complex
C(K_j)/C(K_i) has no chains below degree 2, so H_q(K_j, K_i) vanishes for q < 2, and H_2(K_j, K_i) is a
subgroup of a free group. The absolute H_0 and H_2 are free, the latter because K_j has dimension 2. Only
H_1(K_t; Z) remains, so p is bad if and only if p divides |tors H_1(K_t; Z)| for some t. By Theorem 4, such a p changes the
barcode in degree 1, by (a), and in degree 2, by (b). On n = 90 each of the six bad primes changes exactly one
H_1 interval and one H_2 interval. All six come from transient torsion in H_1(K_t; Z) for t ∈ [3564, 3568).
The other 490 candidates divide particular minors but no torsion order.

**The torsion trajectory (`--torsion`).** Step 2 and Step 3 with a = −1 give, for every value t and prime p, the
number of cyclic summands of the p-part of tors H_q(K_t; Z):

    r_Q(t) − r_{F_p}(t),

the ranks of the columns of d_{q+1} born by t. More precisely, let the p-primary exponents be a_1, …, a_s. Over
Z_(p), d_{q+1} restricted to those columns has Smith form diag(p^{a_i}, units, 0), and coker ⊗ Z/p^k has length
k(n − r_Q) + Σ_i min(a_i, k), where n is the number of rows. That length is kn − log_p |span mod p^k|. For a Howell
basis modulo p^k, |span| = ∏_r p^{k − min(k, v_p(d_r))} (Howell, see §3). Therefore

    Σ_i min(a_i, k) = k r_Q(t) − Σ_r (k − min(k, v_p(d_r(t)))),

and the differences in k count the exponents ≥ k. Perseus sweeps modulo p for every prime it follows, then modulo
p^2, p^3, … (batched below 2^63, big integers beyond). It stops at the first k for which no t has an exponent
≥ k. r_Q(t) comes from the reference sweep of §3. The primes followed are the bad primes. By Theorem 4, a prime with
absolute torsion in a degree we report is bad, and only primes dividing a pivot value of degree q can have torsion in
H_q. Composites that could not be factored ("every prime factor of N") are followed as such, modulo N^k. If a
pivot ideal splits such an N, the output says the trajectory is incomplete.

The result is exact: every invariant factor of H_q(K_t; Z), at every t where the group changes, for every filtration
of an explicit complex, with or without ties. It was checked against FLINT Smith forms at every t on:
* Linial–Meshulam processes in dimensions 2 (n = 18, 24) and 3 (n = 12, 13);
* 20 random filtered chain complexes over Z, with tied and distinct values, invariant factors up to 1.7·10^7 and
  primes up to 701.

On the benchmark processes it was checked at 194 values, by exact elimination of unit entries followed by FLINT on
the residual. These were all t in the torsion windows and samples elsewhere. At n = 70, H_1(K_t; Z) passes through
Z/2 ⊕ Z/11618403313260425604101352 (2^3 · 3^2 · 43 · 1249 · 23561 · 80447 · 1585183289). At n = 90 it passes
through a cyclic group of order 1.09·10^50, which includes the 117-bit prime, for three steps before it dies. These
are the objects of the random-complex torsion studies of Kahle, Lutz, Newman and Parsons (*Cohen–Lenstra heuristics
for torsion in homology of random complexes*, Exp. Math. 2020), here at every step of the process rather than at its
end.

## 8. Representative cycles

`--cycles` / `cycles=True` (`cycles.hpp`) adds one cycle per bar. Fix the total order of the cells used by the
reduction, and let R = D V be the reduction of §1.

* A finite bar comes from a pair (s, t). Its cycle is the reduced column R_t = D V_t, which has latest cell s.
* An essential bar comes from an unpaired cell s with D V_s = 0. Its cycle is V_s, which has latest cell s.

**Proposition 5.** Over any field, for every filtration value u and degree k, the cycles of the bars [b, d) with
b ≤ u < d are a basis of H_k(K_u), and a cycle with d finite bounds in K_d.

*Proof.* The cells creating a class are the paired s and the unpaired s. Each of them carries exactly one of the
cycles above, and that cycle has s as its latest cell. The cycles carried by the k-cells of K_u therefore have
distinct latest cells, one for each creating cell, so they are a basis of Z_k(K_u). The R_t with t in K_u are a basis
of B_k(K_u), and they are among them. What is left is a basis of the quotient: the cycles with s in K_u and t absent
from K_u or missing, which are those of the bars alive at u. (A pair with equal births is never alive.) Finally R_t is
the boundary of V_t, which is supported on cells up to t. ∎

**Proposition 6.** Over Q, scale each cycle to a primitive integer vector. If a prime p divides no numerator and no
denominator of a pivot value, the same integer cycles read mod p satisfy Proposition 5 over F_p.

*Proof.* By Lemma 2, V and R are p-integral and their reductions mod p are an F_p reduction with the same pairs. The
latest coefficient of R_t is the pivot value π(s, t), and that of V_s is 1: both are p-units. So the scaling to a
primitive vector multiplies by a p-unit. Apply Proposition 5 to the reduction mod p. ∎

So the cycles hold modulo every prime *not* in the certificate's `candidates`. Three remarks.

* **The pivots used by a cycle are not enough.** Take loops a < b, then 2-cells x < y with ∂x = a + p b and ∂y = a.
  Over Q the pairs are (b, x) and (a, y), and the cycle of the second bar is a itself, found without using any pivot.
  Mod p, ∂x = a kills it already at x.
* **For a candidate prime, ask for it:** `--coeff p` gives cycles over F_p. This also covers the bars that exist only
  over F_p.
* **The certificate must come from the same matrix.** Cancelling unit pairs with equal births first
  (`chain.hpp`) keeps every barcode but changes the pivot values: with ∂e = 2v and ∂f = v, all born together, the
  prime 2 disappears from the list, while the pairing of the original matrix over F_2 is not the one over Q. With
  `--cycles` the certificate is therefore computed on the complex as given, without that reduction. An edge collapse of
  a Rips filtration is harmless: the collapsed filtration is contained in the original one at every value, the inclusion
  is an equivalence, and both the certificate and the cycles are computed on the collapsed one.

*How the pairing over Q is obtained.* By Lemma 2 it is the pairing over F_ℓ, for ℓ the smallest prime dividing no pivot
value. One run modulo ℓ records it, and the barcode of that run is compared with the certified one. The columns are then
computed over Q in exact arithmetic, and only those the requested bars need.

*Checks.* `tests/test_cycles.py` tests the statement of Proposition 5 itself, at every filtration value, on complexes
built by brute force in Python (for Čech too), over Q, F_p and mod non-candidate primes. It uses no cell order, pairing or pivot.

### 8.1 Čech and alpha

The Čech engines reduce a small complex M over Z, not the Čech complex K. The cycles of M are pushed to K by integer maps
φ_u: M_u → K_u, compatible in u, that are isomorphisms on homology over Z and hence over every field. Such maps carry
Propositions 5 and 6 from M to K, with the certificate of M. (For the edge and plane engines the statement is about degrees
0 and 1.) The maps are in `cech_cycles.hpp` and the engines:

* **Morse complexes.** φ(τ) is the critical simplex τ plus the gradient flow of its boundary. For a cycle z of M it is computed
  at once: as long as ∂z contains the lower half σ of a gradient pair (σ, σ ∪ m), subtract the multiple of σ ∪ m that cancels
  it. In the other faces of σ ∪ m either the ball is the same and they are upper halves, or the ball is smaller; so this ends. What
  is left of ∂z has no lower half and its critical part is ∂_M z = 0. A nonzero cycle cannot consist of upper halves alone
  (the gradient is acyclic), so ∂z = 0. The program checks this for every cycle. The added σ ∪ m have critical coefficient 0,
  so z stays primitive.
* **Edge engine.** M has a cell for every generator: a critical edge with the path that closes it in the minimum spanning tree.
  A relation is g_i = Σ c_j g_j from the death of g_i on; without relations of non-unit coefficient the cycles g_i − Σ c_j g_j
  already are the basis of Proposition 5, being unitriangular in the generators.
* **Plane.** The cycle of a bar is the boundary of the union of the triangles in the component of the dual graph that ends there.
  When the component ends at an edge of value s, every edge around it that is not yet swept has value at most s; when its highest
  triangle enters, the whole union is present. The boundaries of the living components are a basis by Alexander duality.

## 9. Representative cocycles

`--cocycles` / `cocycles=True` adds one cochain per bar. Keep the total order and the reduction R = D V of §8.

**Proposition 7.** Let (s, t) be a pair in degree k, or s an unpaired creating cell (then t = ∞). There is exactly one
k-cochain c_s that

1. is 1 on s, and is supported on s and on cells s' > s that are paired with some t' < t;
2. vanishes on R_{t'} for every t' < t.

It vanishes on every cell before s, it is a cocycle on K_u as long as t is not in K_u, and it is not one on K_u once t is.
For every u, the c_s of the bars alive at u restrict to a basis of H^k(K_u).

*Proof.* Go through the k-cells in increasing order. On cells before s, and on cells not allowed in (1), the value is 0. An
allowed cell s' is the latest cell of R_{t'}, so (2) gives its value from earlier ones. The remaining conditions concern
R_{t'} with s' < s, supported on cells before s, and hold. So c_s exists and is unique.

K_u is an initial segment of the order, and the R_{t'} with t' in K_u span B_k(K_u). If t is not in K_u these t' all precede t,
so c_s vanishes on B_k(K_u): it is a cocycle there. If t is in K_u, then c_s(R_t) is the coefficient of s in R_t, which is not 0.

Finally let z_s be the cycles of Proposition 5. For bars s, s' alive at u, c_s(z_{s'}) is 0 if s' < s, since z_{s'} is then
supported before s, and is not 0 if s' = s. The matrix is triangular with a non-zero diagonal. The z_{s'} are a basis of
H_k(K_u), so the c_s are a basis of its dual. ∎

**Two ways to get it for free.**

* *From the reduction of coboundaries.* Its column for s, processed from late cells to early ones, is a chain of s and of
  cells s' whose pivots t' come before t, and its coboundary has earliest cell t. So it satisfies (1) and (2): it is c_s.
* *From the H1 engine.* The engine keeps a linear map ρ from 1-chains to the span of the live creating edges: ρ(e) = 0 for an edge
  that joins two components, ρ(e) = e when e closes a cycle, and each triangle kills the latest edge g in ρ(∂ triangle) by
  subtracting a multiple. So ρ vanishes on every boundary so far, and ρ(e) only involves edges up to e. The coefficient of g in ρ(e),
  read just before g dies, is 1 for e = g, is 0 for every other edge still alive or joining components, and vanishes on every
  earlier boundary: it is c_g(e).

**Proposition 8.** Over Q, scaled to primitive integer vectors, the c_s read mod p represent the F_p bars, for every prime p that
divides no numerator or denominator of a pivot value.

*Proof.* As for Proposition 6: the reduced matrices are p-integral with the same pairs mod p, and the latest coefficients used to solve
for the values of c_s are p-units, so c_s is p-integral with c_s(s) = 1. ∎

**Remarks.**

* *Circular coordinates.* An integer 1-cocycle on K_u is a map from K_u to the circle. The usual route computes over F_p
  and lifts the values to integers, which can fail to give a cocycle. Over Q the integers come directly.
* *The order inside a level matters little.* Suppose the edges of a Rips filtration have distinct lengths and no other bar of degree 1 dies
  with that of s. Then on edges shorter than the death c_s does not depend on the order of the triangles, because the edges that
  die before are the same. So there it is also the cochain that Ripser returns (`tests/test_ripser_compat.py` checks this).
* *No edge collapse.* The collapsed filtration K' is contained in K. A cycle of K' is one of K, but a cocycle on K' need not
  extend by zero to one of K. With `--cocycles` the collapse is off.
* *The certificate must come from the same order.* Over Q, for maxdim ≥ 2, the certified run orders the cells of a level by cones, unlike the
  H1 engine. The barcode is the same but the pivot values, hence the candidates, may not be. The H1 shortcut is then not used.

*Checks.* `tests/test_cycles.py` tests the last two statements of Proposition 7 themselves, on brute-force complexes, over Q, over F_p and mod
non-candidate primes. On large complexes it samples the filtration values.
