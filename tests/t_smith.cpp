// Smith forms of dense integer matrices (smith.hpp, zlin::invariant_factors) on matrices whose answer is known by
// construction: A = U D V with U, V random unimodular and D block diagonal (diagonal entries s_1 | s_2 | ..., and
// companion blocks whose Smith form is (1, ..., 1, det)), padded with zero rows and columns.
//   g++ -std=c++17 -O2 -Iinclude tests/t_smith.cpp -o t_smith && ./t_smith [cases] [seed]
// Families: small chains, a repeated large prime (Z/q + Z/q, which one solve cannot see), large smooth parts,
// s_1 = ... = s_r, unimodular, zero matrices, and big rough factors from companion blocks (one or several copies),
// in every shape and rank. Each case runs the modular algorithm directly and the dispatching zlin entry point.
#include "perseus/zlin.hpp"
#include <cstdio>
#include <random>
#include <string>

using namespace perseus;
typedef std::vector<std::vector<int64_t>> IMat;
static int fails = 0, checks = 0;
static std::mt19937_64 rng;
static int64_t rnd(int64_t lo, int64_t hi) { return lo + (int64_t)(rng() % (uint64_t)(hi - lo + 1)); }

// exact determinant (Bareiss, BigInt) of a small integer matrix
static BigInt det_big(const IMat& M) {
    size_t n = M.size(); std::vector<std::vector<BigInt>> a(n, std::vector<BigInt>(n));
    for (size_t i = 0; i < n; ++i) for (size_t j = 0; j < n; ++j) a[i][j] = BigInt(M[i][j]);
    BigInt prev(1); int sign = 1;
    for (size_t k = 0; k + 1 < n; ++k) {
        if (a[k][k].is_zero()) {
            size_t p = k + 1; while (p < n && a[p][k].is_zero()) ++p;
            if (p == n) return BigInt(0);
            std::swap(a[k], a[p]); sign = -sign;
        }
        for (size_t i = k + 1; i < n; ++i) for (size_t j = k + 1; j < n; ++j) a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) / prev;
        prev = a[k][k];
    }
    BigInt d = a[n - 1][n - 1]; if (sign < 0) d = -d; return d;
}

// a random unimodular k x k matrix with small entries: P (L U), L unit lower and U unit upper with sparse +-1
// (dens = 0: a signed permutation matrix, which keeps the structure of D)
static IMat unimodular(size_t k, double dens) {
    IMat L(k, std::vector<int64_t>(k, 0)), U = L;
    std::uniform_real_distribution<double> ur(0, 1);
    for (size_t i = 0; i < k; ++i) { L[i][i] = U[i][i] = 1; for (size_t j = 0; j < i; ++j) { if (ur(rng) < dens) L[i][j] = rnd(-1, 1); if (ur(rng) < dens) U[j][i] = rnd(-1, 1); } }
    IMat M(k, std::vector<int64_t>(k, 0));
    for (size_t i = 0; i < k; ++i) for (size_t j = 0; j < k; ++j) { int64_t s = 0; for (size_t t = 0; t < k; ++t) s += L[i][t] * U[t][j]; M[i][j] = s; }
    if (dens == 0) for (size_t i = 0; i < k; ++i) if (rng() & 1) M[i][i] = -1;
    std::vector<size_t> perm(k); for (size_t i = 0; i < k; ++i) perm[i] = i; std::shuffle(perm.begin(), perm.end(), rng);
    IMat P(k); for (size_t i = 0; i < k; ++i) P[i] = M[perm[i]];
    return P;
}

// A = U D V with overflow checks (false if an entry leaves int64)
static bool product(const IMat& U, const IMat& D, const IMat& V, IMat& A) {
    size_t m = D.size(), n = m ? D[0].size() : 0;
    std::vector<std::vector<__int128>> T(m, std::vector<__int128>(n, 0));
    for (size_t i = 0; i < m; ++i) for (size_t k = 0; k < m; ++k) if (U[i][k]) for (size_t j = 0; j < n; ++j) if (D[k][j]) T[i][j] += (__int128)U[i][k] * D[k][j];
    A.assign(m, std::vector<int64_t>(n, 0));
    const __int128 LIM = (__int128)1 << 62;
    for (size_t i = 0; i < m; ++i) for (size_t j = 0; j < n; ++j) {
        __int128 s = 0;
        for (size_t k = 0; k < n; ++k) if (T[i][k] && V[k][j]) { s += T[i][k] * V[k][j]; if (s > LIM || s < -LIM) return false; }
        A[i][j] = (int64_t)s;
    }
    return true;
}

static std::string show(const std::vector<BigInt>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i) { std::string x = v[i].str(); s += (i ? "," : "") + (x.size() > 24 ? x.substr(0, 10) + "..(" + std::to_string(v[i].bits()) + "b)" : x); }
    return s + "]";
}
static bool same(const std::vector<BigInt>& a, const std::vector<BigInt>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) if (!(a[i] == b[i])) return false;
    return true;
}

static uint64_t random_prime(int bits) {
    while (true) { uint64_t x = (rng() >> (64 - bits)) | (1ULL << (bits - 1)) | 1; if (is_prime64(x)) return x; }
}

int main(int argc, char** argv) {
    int cases = argc > 1 ? atoi(argv[1]) : 300;
    rng.seed(argc > 2 ? atoll(argv[2]) : 20261230);
    const char* fam_names[] = {"small chain", "repeated large prime", "large smooth", "all equal", "unimodular", "zero", "companion", "repeated companion", "one rough", "two repeated primes", "unsorted diagonal"};
    int nfam = 11;
    long n_schur = 0, n_rough = 0;
    std::vector<int> per(nfam, 0), bad(nfam, 0);
    for (int c = 0; c < cases; ++c) {
        int fam = c % nfam;
        size_t m = (size_t)rnd(1, 48), n = (size_t)rnd(1, 48);
        if (c % 5 == 0) n = m;                                    // square ones, often full rank
        size_t K = std::min(m, n);
        size_t r = (c % 3 == 0) ? K : (size_t)rnd(0, (int64_t)K);
        if (fam == 5) r = 0;
        // D: diagonal entries and blocks on the leading r x r part
        IMat D(m, std::vector<int64_t>(n, 0));
        std::vector<BigInt> want;
        size_t pos = 0;
        auto put_diag = [&](const std::vector<int64_t>& s) { for (int64_t x : s) { D[pos][pos] = x; ++pos; } };
        if (fam == 0 || fam == 2 || fam == 3 || fam == 4 || fam == 1 || fam == 8 || fam == 9) {
            std::vector<int64_t> s(r, 1);
            int64_t cur = 1;
            for (size_t i = 0; i < r; ++i) {
                if (fam == 0) { int64_t f = rnd(0, 3) ? 1 : rnd(2, 12); if (cur < (1LL << 20)) cur *= f; }
                if (fam == 2) { int64_t f = (int64_t[]){1, 2, 3, 4, 6, 8, 9, 12, 16, 27}[rnd(0, 9)]; if (cur < (1LL << 26)) cur *= f; }
                s[i] = cur;
            }
            if (fam == 3 && r) { int64_t q = rnd(0, 1) ? (int64_t)random_prime(rnd(17, 34)) : rnd(2, 40); for (auto& x : s) x = q; }
            if (fam == 1 && r >= 2) {             // Z/q + Z/q times small powers of 2 below them
                int64_t q = (int64_t)random_prime(rnd(17, 34));
                for (size_t i = 0; i + 2 < r; ++i) s[i] = (int64_t)1 << std::min<size_t>(i / 3, 6);
                s[r - 2] = s[r - 1] = q << 6;
            }
            if (fam == 8 && r) { int64_t q = (int64_t)random_prime(rnd(20, 36)); s[r - 1] = s[r - 1] * q; }
            if (fam == 9 && r >= 3) {             // Z/q2 + Z/(q1 q2) + Z/(q1 q2): two rough primes, multiplicities 2 and 3
                int64_t q1 = (int64_t)random_prime(rnd(17, 22)), q2 = (int64_t)random_prime(rnd(17, 22));
                if (q1 == q2) q2 = (int64_t)random_prime(23);
                for (size_t i = 0; i + 3 < r; ++i) s[i] = 1;
                s[r - 3] = q2; s[r - 2] = s[r - 1] = q1 * q2;
            }
            put_diag(s);
            for (int64_t x : s) want.push_back(BigInt(x));
        } else if (fam == 10) {
            // diagonal entries made of known primes, not in chain form; the chain sorts the exponents prime by prime
            std::vector<int64_t> pr = {2, 3, (int64_t)random_prime(rnd(17, 21)), (int64_t)random_prime(rnd(17, 21))};
            if (pr[2] == pr[3]) pr[3] = (int64_t)random_prime(22);
            std::vector<std::vector<int>> ex(pr.size(), std::vector<int>(r, 0));
            std::vector<int64_t> d(r, 1);
            for (size_t i = 0; i < r; ++i) for (size_t k = 0; k < pr.size(); ++k) {
                int e = rnd(0, 3) == 0 ? (int)rnd(1, k < 2 ? 5 : 1) : 0;
                for (int t = 0; t < e && d[i] < (1LL << 36); ++t) { d[i] *= pr[k]; ex[k][i]++; }
            }
            put_diag(d);
            std::vector<BigInt> sv(r, BigInt(1));
            for (size_t k = 0; k < pr.size(); ++k) { std::sort(ex[k].begin(), ex[k].end()); for (size_t i = 0; i < r; ++i) for (int t = 0; t < ex[k][i]; ++t) sv[i] = sv[i] * BigInt(pr[k]); }
            want = sv;
        } else if (fam == 6 || fam == 7) {
            // companion blocks of size k: a on the diagonal, -1 above it, c in the corner; Smith form (1, .., 1, det)
            size_t k = std::max<size_t>(1, std::min<size_t>(r, (size_t)rnd(2, 14)));
            size_t copies = fam == 7 ? std::max<size_t>(1, std::min<size_t>(r / std::max<size_t>(k, 1), (size_t)rnd(2, 3))) : 1;
            if (copies * k > r) { copies = r / k; }
            if (copies == 0) { r = 0; }
            IMat C(k, std::vector<int64_t>(k, 0));
            int64_t a = rnd(2, 1 << 14), cc = rnd(1, 1 << 14);
            for (size_t i = 0; i < k; ++i) { C[i][i] = a; if (i + 1 < k) C[i][i + 1] = -1; }
            if (k > 1) C[k - 1][0] += cc; else C[0][0] += cc;
            BigInt d = det_big(C); d.neg = false;
            size_t ones = r - copies * k;                         // leading ones: identity
            for (size_t i = 0; i < ones; ++i) D[pos + i][pos + i] = 1;
            pos += ones;
            for (size_t t = 0; t < copies; ++t) { for (size_t i = 0; i < k; ++i) for (size_t j = 0; j < k; ++j) D[pos + i][pos + j] = C[i][j]; pos += k; }
            for (size_t i = 0; i < r - copies; ++i) want.push_back(BigInt(1));
            for (size_t t = 0; t < copies; ++t) want.push_back(d);
            if (d.is_zero()) { --c; continue; }
        }
        const bool structured = c % 7 == 3 || (fam == 10 && c % 2 == 0);               // permutations only: sparse, structured inputs
        IMat U = unimodular(m, structured ? 0 : rnd(0, 1) ? 0.3 : 0.08), V = unimodular(n, structured ? 0 : rnd(0, 1) ? 0.3 : 0.08), A;
        if (!product(U, D, V, A)) { --c; continue; }
        smith_dense::Stats st;
        std::vector<BigInt> got = smith_dense::invariant_factors(A, &st);
        std::vector<BigInt> got2 = zlin::invariant_factors(A);
        if (st.r && st.r < std::min(m, n)) ++n_schur;
        if (st.rough_bits) ++n_rough;
        per[fam]++; checks += 2;
        bool ok1 = same(got, want), ok2 = same(got2, want);
        if (!ok1 || !ok2) {
            ++fails; bad[fam]++;
            if (bad[fam] <= 3) printf("FAIL %s %zux%zu rank %zu: want %s\n  smith %s\n  zlin  %s\n", fam_names[fam], m, n, r, show(want).c_str(), show(got).c_str(), show(got2).c_str());
        }
    }
    // the dense extreme: a square block with one huge factor and two repeated companion blocks, larger
    for (int big = 0; big < 2; ++big) {
        size_t k = 12, copies = 2 + big, nb = 80;
        IMat D(nb, std::vector<int64_t>(nb, 0)), C(k, std::vector<int64_t>(k, 0));
        int64_t a = 9973 + big, cc = 4241;
        for (size_t i = 0; i < k; ++i) { C[i][i] = a; if (i + 1 < k) C[i][i + 1] = -1; }
        C[k - 1][0] += cc;
        BigInt d = det_big(C); d.neg = false;
        size_t pos = 0; std::vector<BigInt> want;
        for (; pos < nb - copies * k; ++pos) { D[pos][pos] = 1; want.push_back(BigInt(1)); }
        for (size_t t = 0; t < copies; ++t) { for (size_t i = 0; i < k; ++i) for (size_t j = 0; j < k; ++j) D[pos + i][pos + j] = C[i][j]; pos += k; }
        want.resize(nb - copies, BigInt(1)); for (size_t t = 0; t < copies; ++t) want.push_back(d);
        IMat A; IMat U = unimodular(nb, 0.2), V = unimodular(nb, 0.2);
        if (!product(U, D, V, A)) { printf("skip big %d (overflow)\n", big); continue; }
        auto t0 = std::chrono::steady_clock::now();
        std::vector<BigInt> got = smith_dense::invariant_factors(A);
        double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        ++checks; if (!same(got, want)) { ++fails; printf("FAIL big %d: want %s got %s\n", big, show(want).c_str(), show(got).c_str()); }
        else printf("  %zu x %zu with Z/q^%zu, q of %zu bits: %.3f s\n", nb, nb, copies, d.bits(), t);
    }
    // smooth parts beyond 2^62 in one invariant factor: the companion block with c = 0 has Smith form (1, .., 1, a^k)
    for (int64_t a : {2, 3, 6}) {
        size_t k = a == 2 ? 70 : a == 3 ? 45 : 30, nb = k + 6;
        IMat D(nb, std::vector<int64_t>(nb, 0));
        std::vector<BigInt> want;
        for (size_t i = 0; i < 6; ++i) { D[i][i] = i < 4 ? 1 : a; want.push_back(BigInt(D[i][i])); }
        for (size_t i = 0; i < k; ++i) { D[6 + i][6 + i] = a; if (i + 1 < k) D[6 + i][7 + i] = -1; }
        for (size_t i = 0; i + 1 < k; ++i) want.push_back(BigInt(1));
        BigInt ak(1); for (size_t i = 0; i < k; ++i) ak = ak * BigInt(a);
        want.push_back(ak);
        std::sort(want.begin(), want.end(), [](const BigInt& x, const BigInt& y) { return x < y; });
        IMat A; IMat U = unimodular(nb, 0.2), V = unimodular(nb, 0.2);
        if (!product(U, D, V, A)) { printf("skip smooth %lld (overflow)\n", (long long)a); continue; }
        std::vector<BigInt> got = smith_dense::invariant_factors(A);
        ++checks; if (!same(got, want)) { ++fails; printf("FAIL smooth %lld^%zu: want %s got %s\n", (long long)a, k, show(want).c_str(), show(got).c_str()); }
    }
    // the rank-profile prime divides every r x r minor: the rank must be found anyway (Schur check, next prime)
    {
        int64_t p0 = (1LL << 25) - 1; while (!is_prime64((uint64_t)p0)) p0 -= 2;
        for (int t = 0; t < 6; ++t) {
            size_t m = 3 + t, n = t % 2 ? 3 + t : 5 + t;
            IMat D(m, std::vector<int64_t>(n, 0)); std::vector<BigInt> want;
            size_t r = std::min(m, n) - (t % 3 == 2 ? 1 : 0);
            for (size_t i = 0; i < r; ++i) { D[i][i] = i + 1 < r ? 1 : p0 * (t + 1); want.push_back(BigInt(D[i][i])); }
            if (t == 5) for (size_t i = 0; i < r; ++i) { D[i][i] = p0; want[i] = BigInt(p0); }   // every entry a multiple of p0
            IMat A; IMat U = unimodular(m, 0.4), V = unimodular(n, 0.4);
            if (!product(U, D, V, A)) continue;
            std::vector<BigInt> got = smith_dense::invariant_factors(A);
            ++checks; if (!same(got, want)) { ++fails; printf("FAIL p0 case %d: want %s got %s\n", t, show(want).c_str(), show(got).c_str()); }
        }
    }
    // The branch modulo 10 loses its factor 2 on content division. The
    // branch modulo 3 has a different rank and cannot supply its diagonal.
    {
        IMat A = {{10,0,0,0}, {0,10,0,0}, {0,0,3,3}, {0,0,3,9}};
        auto d = smith_dense::local_snf(A, BigInt(30));
        ++checks;
        if (!same(d, {1,2,30,30})) { ++fails; printf("FAIL exhausted branch: %s\n", show(d).c_str()); }
    }
    // Every trial prime for Dixon lifting divides the determinant. The
    // dispatcher must still return the classical answer.
    {
        const auto& primes = smith_dense::lane_primes();
        IMat A(26, std::vector<int64_t>(26));
        std::vector<BigInt> want(26, BigInt(1));
        for (size_t i = 0; i < 26; ++i) {
            A[i][i] = (int64_t)primes[primes.size()-1-2*i] * primes[primes.size()-2-2*i];
            want.back() = want.back() * BigInt(A[i][i]);
        }
        ++checks;
        if (!same(zlin::invariant_factors(A), want)) { ++fails; printf("FAIL prime budget\n"); }
    }
    // Squared norms can exceed 128 bits with signed 64-bit input.
    {
        IMat A(5, std::vector<int64_t>(5, INT64_MIN));
        BigInt norm = BigInt(INT64_MIN) * BigInt(INT64_MIN) * BigInt(5);
        ++checks;
        if (!(smith_dense::hadamard_squared(A, 1, true) == norm * norm)) ++fails;
    }
    auto& C = smith_dense::counters();
    printf("  paths: %ld rank-deficient with Schur check, %ld with a rough part, %ld Z/N fallbacks (%ld contents, %ld splits), %ld big smooth, %ld solve retries, %ld rank retries\n",
           n_schur, n_rough, C.fallbacks, C.contents, C.splits, C.big_smooth, C.solve_retries, C.rank_retries);
    for (int f = 0; f < nfam; ++f) printf("  %-22s %4d cases, %d failed\n", fam_names[f], per[f], bad[f]);
    printf("%d checks, %d failed\n", checks, fails);
    return fails ? 1 : 0;
}
