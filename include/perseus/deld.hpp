// deld.hpp -- exact Delaunay triangulation of a point set in R^d (any d >= 2), by Bowyer–Watson insertion.
//
// The insphere decision is the ortho-ball predicate of cech3.hpp / cechd.hpp with k = d ("x is strictly inside
// the ball of σ"), under the same symbolic perturbation (infinitesimal power weights ranked lexicographically),
// so a triangulation built here and the Čech radius function computed by cechd.hpp see one generic point set.
// A symbolic point at infinity closes the convex hull: an infinite simplex (a hull facet F and ∞) conflicts
// with p iff p lies strictly beyond F, or on its hyperplane and strictly inside the ball of F (the rule CGAL
// uses). Finite simplices cache their circumcentre: the conflict test is |p - c|^2 - R^2 in floating point with
// a relative filter, and the exact predicate otherwise. Exact determinants use expansions (cech3.hpp) and a
// subset recursion (Laplace along rows), m 2^(m-1) products for an m x m matrix.
#pragma once
#include "ring.hpp"
#include "cech3.hpp"
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <random>
#include <stdexcept>
#include <cstring>

namespace perseus {
namespace deld {

using cech3::detail::FD; using cech3::detail::EX; using cech3::detail::Exp;
namespace D = cech3::detail;

// determinant of an m x m matrix (row-major) by the subset recursion; N = FD or EX
template <class N> N det_dp(const std::vector<N>& M, int m, std::vector<N>& f) {
    f.assign((size_t)1 << m, D::zero<N>()); f[0] = D::one<N>();
    for (unsigned mask = 1; mask < (1u << m); ++mask) {
        int r = __builtin_popcount(mask) - 1; N acc = D::zero<N>(); int pos = 0;
        for (int c = 0; c < m; ++c) if (mask >> c & 1) {
            N t = M[(size_t)r * m + c] * f[mask & ~(1u << c)];
            acc = ((r + pos) & 1) ? acc - t : acc + t; ++pos;
        }
        f[mask] = acc;
    }
    return f[(1u << m) - 1];
}

// the ortho-ball predicate for σ = (v_0..v_k), any k (see cechd.hpp OrthD): F < 0 iff x strictly inside
template <class N> struct OrthN {
    int k = 0, d = 0; std::vector<int> v; std::vector<N> u, G, adj; N det; std::vector<N> scratch, sub;
    void build(const double* X, int dd, const int* vs, int kk) {
        k = kk; d = dd; v.assign(vs, vs + k + 1); u.resize((size_t)k * d); G.resize((size_t)k * k); adj.resize((size_t)k * k);
        const double* A = X + (size_t)v[0] * d;
        for (int j = 0; j < k; ++j) { const double* B = X + (size_t)v[j + 1] * d; for (int c = 0; c < d; ++c) u[(size_t)j * d + c] = D::mkd<N>(B[c], A[c]); }
        for (int j = 0; j < k; ++j) for (int l = j; l < k; ++l) { N s = D::zero<N>(); for (int c = 0; c < d; ++c) s = s + u[(size_t)j * d + c] * u[(size_t)l * d + c]; G[(size_t)j * k + l] = s; G[(size_t)l * k + j] = s; }
        if (k == 0) { det = D::one<N>(); return; }
        if (k == 1) { adj[0] = D::one<N>(); det = G[0]; return; }
        sub.resize((size_t)(k - 1) * (k - 1));
        for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) {
            int a = 0; for (int r = 0; r < k; ++r) { if (r == i) continue; int b = 0; for (int c = 0; c < k; ++c) { if (c == j) continue; sub[(size_t)a * (k - 1) + b] = G[(size_t)r * k + c]; ++b; } ++a; }
            N mnr = det_dp(sub, k - 1, scratch);
            adj[(size_t)j * k + i] = ((i + j) & 1) ? D::zero<N>() - mnr : mnr;
        }
        det = D::zero<N>(); for (int l = 0; l < k; ++l) det = det + G[l] * adj[(size_t)l * k];
    }
    N F0(const double* X, int x, std::vector<N>& g) const {
        const double* A = X + (size_t)v[0] * d; const double* Y = X + (size_t)x * d;
        g.assign(k, D::zero<N>()); N yy = D::zero<N>();
        for (int c = 0; c < d; ++c) { N y = D::mkd<N>(Y[c], A[c]); yy = yy + y * y; for (int l = 0; l < k; ++l) g[l] = g[l] + u[(size_t)l * d + c] * y; }
        N t = D::zero<N>(); for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) t = t + g[j] * adj[(size_t)j * k + l] * G[(size_t)l * k + l];
        return det * yy - t;
    }
};

struct Stats { size_t simplices_created = 0, alive = 0, finite = 0; long long conflict_tests = 0, exact_insphere = 0, exact_orient = 0, symbolic = 0, scans = 0; double seconds = 0; };

class Triangulation {
public:
    int d = 0, n = 0, INF = 0;
    const double* X = nullptr;
    std::vector<int> V, Nb;              // (d+1) per simplex: vertices, neighbours (Nb[i] opposite V[i])
    std::vector<double> C, R2, H;        // finite: circumcentre, radius^2; infinite: hyperplane (d normal + 1 offset)
    std::vector<char> alive, wellc;      // alive; finite and well-conditioned (the cached centre is trustworthy)
    std::vector<char> hvalid; std::vector<signed char> hsign, osign; std::vector<double> HM, HE_;   // hull hyperplane cache
    Stats st;

    size_t maxCells = 0;        // > 0: give up (build returns false, capped = true) beyond this many cell slots
    bool capped = false;
    // false if the points do not affinely span R^d (or the cap was hit)
    bool build(const double* pts, int npts, int dim, uint64_t seed = 7) {
        auto T0 = std::chrono::steady_clock::now();
        X = pts; n = npts; d = dim; INF = n;
        detect_integral();
        D::Arena* saved = D::arena(); D::arena() = &arena_;
        struct Restore { D::Arena* a; ~Restore() { D::arena() = a; } } restore{saved};
        std::vector<int> init;
        if (!initial_simplex(init)) return false;
        start(init);
        std::vector<char> used(n, 0); for (int v : init) used[v] = 1;
        std::vector<int> order = insertion_order(seed, used);
        for (int p : order) { insert(p); if (maxCells && alive.size() > maxCells) { capped = true; return false; } }
        st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
        for (size_t s = 0; s < alive.size(); ++s) if (alive[s]) { st.alive++; if (finite((int)s)) st.finite++; }
        return true;
    }
    int test_compare() {     // test hook: -1 if degenerate; 2 if the lifted and Gram routes disagree
        detect_integral(); if (!INTG) return -1;
        std::vector<int> vs(d + 1); std::iota(vs.begin(), vs.end(), 0);
        if (orientO(vs.data()) == 0) return -1;
        calibrate();
        int a = sF * lifted_sign(vs.data(), d + 1) * orientO(vs.data());
        int b = inside_int(vs.data(), d, d + 1);
        return a == b ? 0 : 2;
    }
    bool finite(int s) const { const int* v = &V[(size_t)s * (d + 1)]; for (int i = 0; i <= d; ++i) if (v[i] == INF) return false; return true; }
    size_t size() const { return alive.size(); }

private:
    D::Arena arena_;
    std::vector<int> freeList; std::vector<unsigned> mark; unsigned stamp = 0; int last = 0;
    std::vector<int> conflict, stack, fresh, ridgeVerts; std::vector<double> gscratch;
    const double* P(int i) const { return X + (size_t)i * d; }

    // ------------------------------------------------------------ exact predicates
    // sign of det[v_1 - v_0, ..., v_d - v_0] (d points + ...): orientation of the d+1 points vs
    int orient_sign(const int* vs) {
        std::vector<FD> M((size_t)d * d); std::vector<FD> f;
        for (int i = 0; i < d; ++i) for (int c = 0; c < d; ++c) M[(size_t)i * d + c] = D::mkd<FD>(P(vs[i + 1])[c], P(vs[0])[c]);
        FD v = det_dp(M, d, f);
        if (std::fabs(v.v) > 1e-11 * v.m) return v.v > 0 ? 1 : -1;
        D::Scope sc; st.exact_orient++;
        std::vector<EX> E((size_t)d * d); std::vector<EX> g;
        for (int i = 0; i < d; ++i) for (int c = 0; c < d; ++c) E[(size_t)i * d + c] = D::mkd<EX>(P(vs[i + 1])[c], P(vs[0])[c]);
        return D::esign(det_dp(E, d, g).e);
    }
    int orient_with_point(const int* F, const double* q) {   // sign of orientation (F_0..F_{d-1}, q), q arbitrary
        std::vector<FD> M((size_t)d * d); std::vector<FD> f;
        for (int i = 0; i < d - 1; ++i) for (int c = 0; c < d; ++c) M[(size_t)i * d + c] = D::mkd<FD>(P(F[i + 1])[c], P(F[0])[c]);
        for (int c = 0; c < d; ++c) M[(size_t)(d - 1) * d + c] = D::mkd<FD>(q[c], P(F[0])[c]);
        FD v = det_dp(M, d, f);
        if (std::fabs(v.v) > 1e-11 * v.m) return v.v > 0 ? 1 : -1;
        D::Scope sc; st.exact_orient++;
        std::vector<EX> E((size_t)d * d); std::vector<EX> g;
        for (int i = 0; i < d - 1; ++i) for (int c = 0; c < d; ++c) E[(size_t)i * d + c] = D::mkd<EX>(P(F[i + 1])[c], P(F[0])[c]);
        for (int c = 0; c < d; ++c) E[(size_t)(d - 1) * d + c] = D::mkd<EX>(q[c], P(F[0])[c]);
        return D::esign(det_dp(E, d, g).e);
    }
    // ------------------------------------------------------------ integer exact arithmetic
    // If every coordinate is an integer of magnitude <= 2^20 (lattices, small integer data), exact decisions
    // use __int128: fraction-free (Bareiss) determinants, with a magnitude bound checked per call.
    bool INTG = false; std::vector<int64_t> XI; double Mbound = 0;
    typedef __int128 I128;
    void detect_integral() {
        INTG = true; double mx = 0;
        for (size_t i = 0; i < (size_t)n * d && INTG; ++i) { double v = X[i]; if (v != std::floor(v) || std::fabs(v) > 1048576.0) INTG = false; mx = std::max(mx, std::fabs(v)); }
        if (!INTG) return;
        XI.resize((size_t)n * d); for (size_t i = 0; i < (size_t)n * d; ++i) XI[i] = (int64_t)X[i];
        Mbound = 2 * mx;   // bound on a coordinate difference
        // Hadamard: every determinant the lifted test, the orientation test and their cofactors take has
        // absolute value at most the product of its row norms; below 2^60 one residue modulo a 62-bit prime
        // determines it (detmod), which is several times faster than Bareiss in __int128
        double g = (double)d * Mbound * Mbound, row = std::sqrt(g + g * g + 1.0);
        MOD = (d + 1) * std::log2(row) < 60;
    }
    bool MOD = false;
    // small integers (|x| < p) to Montgomery form: one reduction, no division
    static Mont<uint64_t, 1>::T mont_small(const Mont<uint64_t, 1>& R, int64_t x) {
        Mont<uint64_t, 1>::T t; uint64_t v = x >= 0 ? (uint64_t)x : R.m[0] - (uint64_t)(-x);
        t.v[0] = R.redc((u128)v * R.r2[0], 0); return t;
    }

    // exact determinant from its residue modulo p = 2^62 - 57 (prime), valid when |det| < 2^60 (MOD)
    static I128 detmod(const std::vector<I128>& A, int m) {
        static const Mont<uint64_t, 1> R({4611686018427387847ULL});
        typedef Mont<uint64_t, 1>::T T;
        static thread_local std::vector<T> Mv; Mv.resize((size_t)m * m); T* M = Mv.data();
        for (int i = 0; i < m * m; ++i) M[i] = mont_small(R, (int64_t)A[i]);
        T mult = R.one(); bool neg = false;
        for (int c = 0; c < m; ++c) {
            int piv = -1; for (int r = c; r < m; ++r) if (!R.is_zero(M[r * m + c])) { piv = r; break; }
            if (piv < 0) return 0;
            if (piv != c) { for (int j = 0; j < m; ++j) std::swap(M[piv * m + j], M[c * m + j]); neg = !neg; }
            const T pc = M[c * m + c];
            for (int r = c + 1; r < m; ++r) {
                const T f = M[r * m + c]; if (R.is_zero(f)) continue;
                for (int j = c + 1; j < m; ++j) M[r * m + j] = R.add(R.mul(M[r * m + j], pc), R.neg(R.mul(f, M[c * m + j])));
                mult = R.mul(mult, pc);       // row r was scaled by pc
            }
        }
        T det = R.one(); for (int c = 0; c < m; ++c) det = R.mul(det, M[c * m + c]);
        det = R.mul(det, R.inv(mult));
        uint64_t v; R.residues(det, &v);
        I128 x = v > (4611686018427387847ULL >> 1) ? (I128)v - (I128)4611686018427387847ULL : (I128)v;
        return neg ? -x : x;
    }
    // the integer route is safe if (k+1)! (d M^2)^(k+1) k^2 < 2^120
    bool int_ok(int k) const {
        if (!INTG) return false;
        double g = d * Mbound * Mbound; double b = (double)k * k; for (int i = 1; i <= k + 1; ++i) b *= i * g;
        return b < 1.3e36;
    }
    static I128 bareiss(std::vector<I128>& A, int m) {   // destroys A; exact determinant
        int sign = 1; I128 prev = 1;
        for (int c = 0; c < m; ++c) {
            int piv = -1; for (int r = c; r < m; ++r) if (A[(size_t)r * m + c] != 0) { piv = r; break; }
            if (piv < 0) return 0;
            if (piv != c) { for (int j = 0; j < m; ++j) std::swap(A[(size_t)piv * m + j], A[(size_t)c * m + j]); sign = -sign; }
            for (int r = c + 1; r < m; ++r) {
                for (int j = c + 1; j < m; ++j) A[(size_t)r * m + j] = (A[(size_t)r * m + j] * A[(size_t)c * m + c] - A[(size_t)r * m + c] * A[(size_t)c * m + j]) / prev;
                A[(size_t)r * m + c] = 0;
            }
            prev = A[(size_t)c * m + c];
        }
        return sign > 0 ? A[(size_t)(m - 1) * m + m - 1] : -A[(size_t)(m - 1) * m + m - 1];
    }
    static int sgn128(I128 v) { return v > 0 ? 1 : (v < 0 ? -1 : 0); }
    std::vector<I128> liftScratch;
    bool int_ok_lifted() const {     // Hadamard: (sqrt(d+1) * max row norm)^(d+1) < 2^120 for the lifted matrix
        if (!INTG) return false;
        double row = std::sqrt((double)d * Mbound * Mbound + std::pow(d * Mbound * Mbound, 2.0) + 1.0);
        return (d + 1) * std::log2(row) + 0.5 * (d + 1) * std::log2((double)d + 1) < 118;
    }
    // inside_int modulo p = 2^62 - 57 when Hadamard bounds put every quantity below 2^60; else -2 (not decided)
    int inside_mod(const int* vs, int k, int x) {
        static const Mont<uint64_t, 1> R({4611686018427387847ULL});
        typedef Mont<uint64_t, 1>::T T;
        const int64_t* A = &XI[(size_t)vs[0] * d];
        int64_t u[16][16], G[16][16], g[16], yy = 0;
        if (k > 15 || d > 16) return -2;
        for (int j = 0; j < k; ++j) { const int64_t* B = &XI[(size_t)vs[j + 1] * d]; for (int c = 0; c < d; ++c) u[j][c] = B[c] - A[c]; }
        for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) { int64_t z = 0; for (int c = 0; c < d; ++c) z += u[j][c] * u[l][c]; G[j][l] = z; }
        const int64_t* Y = &XI[(size_t)x * d];
        for (int l = 0; l < k; ++l) g[l] = 0;
        for (int c = 0; c < d; ++c) { int64_t y = Y[c] - A[c]; yy += y * y; for (int l = 0; l < k; ++l) g[l] += u[l][c] * y; }
        // bounds: |det| <= prod of row norms; every adjugate entry <= that product too (each row norm >= 1)
        double P = 1, gs = 0, Gd = 0;
        for (int j = 0; j < k; ++j) { double r = 0; for (int l = 0; l < k; ++l) r += (double)G[j][l] * G[j][l]; P *= std::max(1.0, std::sqrt(r)); gs += std::fabs((double)g[j]); Gd = std::max(Gd, std::fabs((double)G[j][j])); }
        const double hb = gs * P, Fb = P * (double)yy + k * hb * Gd, lim = 1.15e18;    // 2^60
        if (!(P < lim && hb + P < lim && Fb < lim)) return -2;
        st.exact_insphere++;
        // det and G^{-1} modulo p (Gauss-Jordan); adj = det G^{-1}
        T M[16][32]; for (int j = 0; j < k; ++j) for (int l = 0; l < 2 * k; ++l) M[j][l] = l < k ? mont_small(R, G[j][l]) : (l - k == j ? R.one() : R.zero());
        T det = R.one();
        for (int c = 0; c < k; ++c) {
            int piv = -1; for (int r = c; r < k; ++r) if (!R.is_zero(M[r][c])) { piv = r; break; }
            if (piv < 0) return -2;                                 // degenerate simplex: not expected here
            if (piv != c) { for (int l = 0; l < 2 * k; ++l) std::swap(M[piv][l], M[c][l]); det = R.neg(det); }
            det = R.mul(det, M[c][c]); T iv = R.inv(M[c][c]);
            for (int l = 0; l < 2 * k; ++l) M[c][l] = R.mul(M[c][l], iv);
            for (int r = 0; r < k; ++r) if (r != c && !R.is_zero(M[r][c])) { T f = M[r][c]; for (int l = 0; l < 2 * k; ++l) M[r][l] = R.add(M[r][l], R.neg(R.mul(f, M[c][l]))); }
        }
        auto val = [&](T a) { uint64_t v; R.residues(a, &v); return v > (4611686018427387847ULL >> 1) ? (I128)v - (I128)4611686018427387847ULL : (I128)v; };
        T h[16]; T t = R.zero(), sumAll = R.zero();
        for (int l = 0; l < k; ++l) {
            T s2 = R.zero(); for (int j = 0; j < k; ++j) s2 = R.add(s2, R.mul(mont_small(R, g[j]), M[j][k + l]));
            s2 = R.mul(s2, det);
            h[l] = s2; t = R.add(t, R.mul(s2, mont_small(R, G[l][l]))); sumAll = R.add(sumAll, s2);
        }
        I128 F = val(R.add(R.mul(det, mont_small(R, yy)), R.neg(t)));
        if (F != 0) return sgn128(F);
        st.symbolic++;
        std::pair<int, I128> co[18]; int nc = 0;
        co[nc++] = {x, val(det)};
        for (int l = 0; l < k; ++l) co[nc++] = {vs[l + 1], -val(h[l])};
        co[nc++] = {vs[0], val(R.add(sumAll, R.neg(det)))};
        std::sort(co, co + nc, [](const std::pair<int, I128>& a, const std::pair<int, I128>& b) { return a.first > b.first; });
        for (int i = 0; i < nc; ++i) if (co[i].second != 0) return sgn128(co[i].second);
        return 0;
    }
    int inside_int(const int* vs, int k, int x) {
        { int r = inside_mod(vs, k, x); if (r != -2) return r; }
        st.exact_insphere++;
        const int64_t* A = &XI[(size_t)vs[0] * d];
        std::vector<I128> u((size_t)k * d), G((size_t)k * k), adj((size_t)k * k), sub;
        for (int j = 0; j < k; ++j) { const int64_t* B = &XI[(size_t)vs[j + 1] * d]; for (int c = 0; c < d; ++c) u[(size_t)j * d + c] = B[c] - A[c]; }
        for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) { I128 z = 0; for (int c = 0; c < d; ++c) z += u[(size_t)j * d + c] * u[(size_t)l * d + c]; G[(size_t)j * k + l] = z; }
        I128 det;
        if (k == 1) { adj[0] = 1; det = G[0]; }
        else {
            for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) {
                sub.assign((size_t)(k - 1) * (k - 1), 0); int a = 0;
                for (int r = 0; r < k; ++r) { if (r == i) continue; int b = 0; for (int c = 0; c < k; ++c) { if (c == j) continue; sub[(size_t)a * (k - 1) + b] = G[(size_t)r * k + c]; ++b; } ++a; }
                I128 mn = bareiss(sub, k - 1); adj[(size_t)j * k + i] = ((i + j) & 1) ? -mn : mn;
            }
            det = 0; for (int l = 0; l < k; ++l) det += G[l] * adj[(size_t)l * k];
        }
        const int64_t* Y = &XI[(size_t)x * d];
        std::vector<I128> g(k, 0); I128 yy = 0;
        for (int c = 0; c < d; ++c) { I128 y = Y[c] - A[c]; yy += y * y; for (int l = 0; l < k; ++l) g[l] += u[(size_t)l * d + c] * y; }
        I128 t = 0; for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) t += g[j] * adj[(size_t)j * k + l] * G[(size_t)l * k + l];
        I128 F = det * yy - t;
        if (F != 0) return sgn128(F);
        st.symbolic++;
        std::vector<std::pair<int, I128>> co; co.push_back({x, det}); I128 sumAll = 0;
        for (int l = 0; l < k; ++l) { I128 h = 0; for (int j = 0; j < k; ++j) h += g[j] * adj[(size_t)j * k + l]; co.push_back({vs[l + 1], -h}); sumAll += h; }
        co.push_back({vs[0], sumAll - det});
        std::sort(co.begin(), co.end(), [](const std::pair<int, I128>& a, const std::pair<int, I128>& b) { return a.first > b.first; });
        for (auto& c : co) if (c.second != 0) return sgn128(c.second);
        return 0;
    }
    int orient_int(const int* F, int y) {       // sign of orientation (F_0..F_{d-1}, y) in integers
        std::vector<I128> M((size_t)d * d); const int64_t* A = &XI[(size_t)F[0] * d];
        for (int i = 0; i < d - 1; ++i) for (int c = 0; c < d; ++c) M[(size_t)i * d + c] = XI[(size_t)F[i + 1] * d + c] - A[c];
        for (int c = 0; c < d; ++c) M[(size_t)(d - 1) * d + c] = XI[(size_t)y * d + c] - A[c];
        st.exact_orient++; return sgn128(MOD ? detmod(M, d) : bareiss(M, d));
    }

    // Top simplices (k = d), integers: the lifted test. With rows (p - x, |p - x|^2 + δ_p, 1) for p in σ and
    // (0, δ_x, 1) for x, Λ = det is affine in δ, a constant-sign multiple of O(σ) (|x - c|^2 + δ_x - ρ^2), and so
    // of our F; its δ_p-coefficients are cofactors of the lifted column. sF = the sign relating them (calibrated).
    int sF = 0;
    I128 lifted_det(const int* vs, int x, int drop) {      // drop = -1: Λ0 (d+1 x d+1); else the cofactor minor
        const int m = d + 1; std::vector<I128>& M = liftScratch; M.assign((size_t)m * m, 0);
        const int64_t* Xx = &XI[(size_t)x * d];
        if (drop < 0) {      // Λ0 = ± det[(p - x), |p - x|^2] over p in σ (expanded along the x row)
            for (int r = 0; r <= d; ++r) { const int64_t* Pp = &XI[(size_t)vs[r] * d]; I128 q = 0; for (int c = 0; c < d; ++c) { I128 z = Pp[c] - Xx[c]; M[(size_t)r * m + c] = z; q += z * z; } M[(size_t)r * m + d] = q; }
            return MOD ? detmod(M, m) : bareiss(M, m);
        }
        // rows (q - x, 1) for q in σ ∪ {x} without the dropped one (d+1 rows; x's row is (0, 1))
        int r = 0;
        for (int i = 0; i <= d + 1; ++i) {
            if (i == drop) continue;
            if (i <= d) { const int64_t* Pp = &XI[(size_t)vs[i] * d]; for (int c = 0; c < d; ++c) M[(size_t)r * m + c] = Pp[c] - Xx[c]; }
            else for (int c = 0; c < d; ++c) M[(size_t)r * m + c] = 0;
            M[(size_t)r * m + d] = 1; ++r;
        }
        return MOD ? detmod(M, m) : bareiss(M, m);
    }
    int orientO(const int* vs) {      // sign of det[(v_i - v_0)] (exact, integers)
        std::vector<I128> M((size_t)d * d); const int64_t* A = &XI[(size_t)vs[0] * d];
        for (int i = 0; i < d; ++i) for (int c = 0; c < d; ++c) M[(size_t)i * d + c] = XI[(size_t)vs[i + 1] * d + c] - A[c];
        return sgn128(MOD ? detmod(M, d) : bareiss(M, d));
    }
    // sign of Λ as a polynomial in δ (Λ0, else the cofactor of the highest-ranked point with a nonzero one);
    // Λ0 = (-1)^? det over σ: the expansion sign along the x row (index d+1, column d+1) is (+1) for that entry
    int lifted_sign(const int* vs, int x) {
        I128 L0 = lifted_det(vs, x, -1);
        // Λ = (+1)·det(minor of the (x row, last col) entry) since that entry is 1 at position (d+1, d+1): sign +
        if (L0 != 0) return sgn128(L0);
        st.symbolic++;
        // the δ_p coefficient: cofactor of (row_p, col d) = (-1)^(row_p + d) det(M without row_p and col d);
        // the minor (rows (q - x, 1)) is what lifted_det(.., drop) computes, with x's row last
        std::vector<std::pair<int, int>> pts; for (int i = 0; i <= d; ++i) pts.push_back({vs[i], i}); pts.push_back({x, d + 1});
        std::sort(pts.begin(), pts.end(), [](const std::pair<int, int>& a, const std::pair<int, int>& b) { return a.first > b.first; });
        for (auto& pr : pts) {
            I128 mn = lifted_det(vs, x, pr.second);
            if (mn != 0) { int sg = sgn128(mn); return ((pr.second + d) & 1) ? -sg : sg; }
        }
        return 0;
    }
    void calibrate() {   // F < 0 (inside) for x = (1,..,1) and σ = (0, 10 e_1, .., 10 e_d): find sF with sign F = sF·sign(Λ)·sign(O)
        if (sF) return;
        std::vector<int64_t> save = XI; int nsave = n;
        XI.assign((size_t)(d + 2) * d, 0);
        for (int i = 1; i <= d; ++i) XI[(size_t)i * d + (i - 1)] = 10;
        for (int c = 0; c < d; ++c) XI[(size_t)(d + 1) * d + c] = 1;
        std::vector<int> vs(d + 1); std::iota(vs.begin(), vs.end(), 0);
        int sl = lifted_sign(vs.data(), d + 1), so = orientO(vs.data());
        sF = -sl * so;      // inside means F < 0
        XI.swap(save); n = nsave;
    }

    // the ortho-ball predicate, exactly (negative: x strictly inside the perturbed ball of vs[0..k])
    int inside_exact(const int* vs, int k, int x) {
        if (k == d && int_ok_lifted()) {
            calibrate(); st.exact_insphere++;
            return sF * lifted_sign(vs, x) * orientO(vs);
        }
        if (int_ok(k)) return inside_int(vs, k, x);
        D::Scope sc; st.exact_insphere++;
        OrthN<EX> O; O.build(X, d, vs, k); std::vector<EX> g; EX F = O.F0(X, x, g);
        int s = D::esign(F.e); if (s) return s;
        st.symbolic++;
        std::vector<std::pair<int, EX>> co; co.push_back({x, O.det}); EX sumAll = D::zero<EX>();
        for (int l = 0; l < k; ++l) { EX h = D::zero<EX>(); for (int j = 0; j < k; ++j) h = h + g[j] * O.adj[(size_t)j * k + l]; co.push_back({O.v[l + 1], D::zero<EX>() - h}); sumAll = sumAll + h; }
        co.push_back({O.v[0], sumAll - O.det});
        std::sort(co.begin(), co.end(), [](const std::pair<int, EX>& a, const std::pair<int, EX>& b) { return a.first > b.first; });
        for (auto& c : co) { int t = D::esign(c.second.e); if (t) return t; }
        return 0;
    }
    // does p conflict with simplex s (strictly inside its perturbed circumball / beyond its hull facet)?
    bool conflicts(int s, int p) {
        st.conflict_tests++;
        const int* v = &V[(size_t)s * (d + 1)];
        int inf = -1; for (int i = 0; i <= d; ++i) if (v[i] == INF) inf = i;
        if (inf < 0) {
            if (wellc[s]) {
                const double* c = &C[(size_t)s * d]; double q = 0; for (int j = 0; j < d; ++j) { double z = P(p)[j] - c[j]; q += z * z; }
                double pw = q - R2[s];
                if (std::fabs(pw) > 1e-9 * (q + R2[s])) return pw < 0;
            }
            if (d >= 2 && int_ok_lifted()) {
                calibrate(); st.exact_insphere++;
                if (!osign[s]) osign[s] = (signed char)orientO(v);
                return sF * lifted_sign(v, p) * osign[s] < 0;
            }
            return inside_exact(v, d, p) < 0;
        }
        // hull facet F = the finite vertices; p is beyond iff p and the opposite vertex y of the finite neighbour
        // across F lie strictly on opposite sides of aff F (y is on the inner side, exactly)
        int F[16]; int t = 0; for (int i = 0; i <= d; ++i) if (i != inf) F[t++] = v[i];
        if (!hvalid[s]) hyperplane(s, inf, F);
        const double* h = &H[(size_t)s * (d + 1)];
        double side = -h[d], err = HE_[s]; for (int j = 0; j < d; ++j) { side += h[j] * P(p)[j]; err += HM[(size_t)s * d + j] * std::fabs(P(p)[j]); }
        if (std::fabs(side) > 1e-12 * err * (d + 2)) return side > 0;
        int sp = (INTG && int_ok(d)) ? orient_int(F, p) : orient_with_point(F, P(p));
        if (sp != 0) return sp != hsign[s];
        // on the hull hyperplane: inside the ball of the facet. For p on aff F, its power with respect to the
        // circumsphere of F in aff F equals its power with respect to the circumsphere of F ∪ {y} (y the far
        // vertex of the finite neighbour), a d-dimensional lifted test; only exact zeros need the perturbation
        // scheme of the (d-1)-dimensional test
        if (MOD && d >= 2 && int_ok_lifted()) {
            int nb = Nb[(size_t)s * (d + 1) + inf], y = -1;
            for (int i = 0; i <= d; ++i) { int w = V[(size_t)nb * (d + 1) + i]; bool inF = false; for (int j = 0; j < d; ++j) if (F[j] == w) inF = true; if (!inF) y = w; }
            int vs2[17]; for (int j = 0; j < d; ++j) vs2[j] = F[j]; vs2[d] = y;
            I128 L0 = lifted_det(vs2, p, -1);
            if (L0 != 0) { calibrate(); st.exact_insphere++; return sF * sgn128(L0) * hsign[s] < 0; }
        }
        return inside_exact(F, d - 1, p) < 0;
    }
    // the hull hyperplane of infinite simplex s (filter data), oriented so that the inner side is negative
    void hyperplane(int s, int inf, const int* F) {
        int nb = Nb[(size_t)s * (d + 1) + inf];             // the finite simplex sharing F
        int y = -1; for (int i = 0; i <= d; ++i) { int w = V[(size_t)nb * (d + 1) + i]; bool inF = false; for (int j = 0; j < d; ++j) if (F[j] == w) inF = true; if (!inF) y = w; }
        int sy = (INTG && int_ok(d)) ? orient_int(F, y) : orient_with_point(F, P(y));   // exact; nonzero (nb is proper)
        hsign[s] = sy;
        double* h = &H[(size_t)s * (d + 1)]; double* hm = &HM[(size_t)s * d];
        std::vector<FD> sub((size_t)(d - 1) * (d - 1)); std::vector<FD> ff;
        for (int c = 0; c < d; ++c) {
            for (int i = 0; i < d - 1; ++i) { int b = 0; for (int cc = 0; cc < d; ++cc) if (cc != c) { sub[(size_t)i * (d - 1) + b] = D::mkd<FD>(P(F[i + 1])[cc], P(F[0])[cc]); ++b; } }
            FD mn = det_dp(sub, d - 1, ff); h[c] = ((c + d - 1) & 1) ? -mn.v : mn.v; hm[c] = mn.m;
        }
        // h . (x - F_0) has the sign of orient(F, x); flip so that the inner side (sign sy) is negative
        double off = 0, om = 0; for (int c = 0; c < d; ++c) { off += h[c] * P(F[0])[c]; om += hm[c] * std::fabs(P(F[0])[c]); }
        h[d] = off; HE_[s] = om;
        if (sy > 0) for (int c = 0; c <= d; ++c) h[c] = -h[c];
        hvalid[s] = 1;
    }

    // ------------------------------------------------------------ simplices
    int new_simplex(const int* v) {
        int s;
        if (!freeList.empty()) { s = freeList.back(); freeList.pop_back(); }
        else { s = (int)alive.size(); alive.push_back(0); wellc.push_back(0); hvalid.push_back(0); hsign.push_back(0); osign.push_back(0); HE_.push_back(0); V.resize(V.size() + d + 1); Nb.resize(Nb.size() + d + 1); C.resize(C.size() + d); R2.push_back(0); H.resize(H.size() + d + 1); HM.resize(HM.size() + d); }
        std::memcpy(&V[(size_t)s * (d + 1)], v, sizeof(int) * (d + 1));
        for (int i = 0; i <= d; ++i) Nb[(size_t)s * (d + 1) + i] = -1;
        alive[s] = 1; st.simplices_created++; osign[s] = 0;
        geometry(s);
        return s;
    }
    void geometry(int s) {
        const int* v = &V[(size_t)s * (d + 1)];
        int inf = -1; for (int i = 0; i <= d; ++i) if (v[i] == INF) inf = i;
        if (inf < 0) {   // circumcentre: 2 (x_i - x_0) . (c - x_0) = |x_i - x_0|^2, Gaussian elimination with pivoting
            std::vector<double>& A = gscratch; A.resize((size_t)d * (d + 1)); const double* x0 = P(v[0]);
            for (int i = 0; i < d; ++i) { const double* xi = P(v[i + 1]); double r = 0; for (int j = 0; j < d; ++j) { double a = xi[j] - x0[j]; A[(size_t)i * (d + 1) + j] = 2 * a; r += a * a; } A[(size_t)i * (d + 1) + d] = r; }
            double pmax = 0, pmin = 1e300;
            for (int col = 0; col < d; ++col) {
                int piv = col; for (int r = col + 1; r < d; ++r) if (std::fabs(A[(size_t)r * (d + 1) + col]) > std::fabs(A[(size_t)piv * (d + 1) + col])) piv = r;
                double pv = std::fabs(A[(size_t)piv * (d + 1) + col]); pmax = std::max(pmax, pv); pmin = std::min(pmin, pv);
                if (pv == 0) { wellc[s] = 0; return; }
                if (piv != col) for (int j = 0; j <= d; ++j) std::swap(A[(size_t)piv * (d + 1) + j], A[(size_t)col * (d + 1) + j]);
                for (int r = col + 1; r < d; ++r) { double f = A[(size_t)r * (d + 1) + col] / A[(size_t)col * (d + 1) + col]; if (f != 0) for (int j = col; j <= d; ++j) A[(size_t)r * (d + 1) + j] -= f * A[(size_t)col * (d + 1) + j]; }
            }
            double* c = &C[(size_t)s * d];
            for (int r = d - 1; r >= 0; --r) { double z = A[(size_t)r * (d + 1) + d]; for (int j = r + 1; j < d; ++j) z -= A[(size_t)r * (d + 1) + j] * c[j]; c[r] = z / A[(size_t)r * (d + 1) + r]; }
            double r2 = 0; for (int j = 0; j < d; ++j) { r2 += c[j] * c[j]; c[j] += x0[j]; }
            R2[s] = r2;
            wellc[s] = (pmin > 1e-5 * pmax) ? 1 : 0;       // conditioning guard for the cached centre
        } else { hvalid[s] = 0; wellc[s] = 0; }     // hull hyperplane: computed on first use
    }
    bool initial_simplex(std::vector<int>& init) {
        // greedy: add points that increase the affine rank (exact Gram determinant sign)
        init.clear(); if (n < d + 1) return false;
        init.push_back(0);
        for (int p = 1; p < n && (int)init.size() < d + 1; ++p) {
            init.push_back(p);
            OrthN<FD> O; O.build(X, d, init.data(), (int)init.size() - 1);
            bool indep;
            if (std::fabs(O.det.v) > 1e-11 * O.det.m) indep = O.det.v != 0;
            else { D::Scope sc; OrthN<EX> E; E.build(X, d, init.data(), (int)init.size() - 1); indep = D::esign(E.det.e) != 0; }
            if (!indep) init.pop_back();
        }
        return (int)init.size() == d + 1;
    }
    void start(const std::vector<int>& init) {
        int s0 = new_simplex(init.data());
        std::vector<int> ids(d + 1);
        for (int i = 0; i <= d; ++i) { std::vector<int> v = init; v[i] = INF; ids[i] = new_simplex(v.data()); }
        for (int i = 0; i <= d; ++i) { Nb[(size_t)s0 * (d + 1) + i] = ids[i]; Nb[(size_t)ids[i] * (d + 1) + i] = s0; }
        // infinite simplices: ids[i] has INF at i; its neighbour opposite vertex j (j != i) is ids[j]
        for (int i = 0; i <= d; ++i) for (int j = 0; j <= d; ++j) if (i != j) Nb[(size_t)ids[i] * (d + 1) + j] = ids[j];
        last = s0;
    }
    std::vector<int> insertion_order(uint64_t seed, const std::vector<char>& used) {
        std::vector<int> pts; for (int i = 0; i < n; ++i) if (!used[i]) pts.push_back(i);
        std::mt19937_64 R(seed); std::shuffle(pts.begin(), pts.end(), R);
        // BRIO rounds (sizes doubling), each sorted along a Morton curve
        std::vector<double> lo(d, 1e300), hi(d, -1e300);
        for (int i = 0; i < n; ++i) for (int c = 0; c < d; ++c) { lo[c] = std::min(lo[c], P(i)[c]); hi[c] = std::max(hi[c], P(i)[c]); }
        const int bits = std::max(1, 60 / d);
        auto morton = [&](int i) { uint64_t key = 0; std::vector<uint64_t> q(d);
            for (int c = 0; c < d; ++c) { double z = hi[c] > lo[c] ? (P(i)[c] - lo[c]) / (hi[c] - lo[c]) : 0; q[c] = (uint64_t)std::min(z * ((1ull << bits) - 1), (double)((1ull << bits) - 1)); }
            for (int b = bits - 1; b >= 0; --b) for (int c = 0; c < d; ++c) key = (key << 1) | ((q[c] >> b) & 1);
            return key; };
        std::vector<uint64_t> key(n); for (int i : pts) key[i] = morton(i);
        size_t beg = 0, sz = std::min<size_t>(pts.size(), 64);
        while (beg < pts.size()) {
            size_t end = std::min(pts.size(), beg + sz);
            std::sort(pts.begin() + beg, pts.begin() + end, [&](int a, int b) { return key[a] < key[b]; });
            beg = end; sz *= 2;
        }
        return pts;
    }
    int locate(int p) {
        int s = last; if (!alive[s]) { for (s = (int)alive.size() - 1; s >= 0 && !alive[s]; --s) {} }
        for (int steps = 0; steps < 4 * (int)alive.size() + 16; ++steps) {
            if (conflicts(s, p)) return s;
            // move to a neighbour of smaller power (finite) or that conflicts (infinite)
            int best = -1; double bp = 1e300;
            if (finite(s) && wellc[s]) { const double* c = &C[(size_t)s * d]; double q = 0; for (int j = 0; j < d; ++j) { double z = P(p)[j] - c[j]; q += z * z; } bp = q - R2[s]; }
            for (int i = 0; i <= d; ++i) {
                int u = Nb[(size_t)s * (d + 1) + i]; if (u < 0) continue;
                if (!finite(u)) { if (conflicts(u, p)) return u; continue; }
                if (!wellc[u]) continue;
                const double* c = &C[(size_t)u * d]; double q = 0; for (int j = 0; j < d; ++j) { double z = P(p)[j] - c[j]; q += z * z; }
                double pw = q - R2[u]; if (pw < bp) { bp = pw; best = u; }
            }
            if (best < 0) break;
            s = best;
        }
        st.scans++;
        for (size_t u = 0; u < alive.size(); ++u) if (alive[u] && conflicts((int)u, p)) return (int)u;
        throw std::runtime_error("deld: no conflicting simplex (internal error)");
    }
    void insert(int p) {
        int s = locate(p);
        if (mark.size() < alive.size()) mark.resize(alive.size() * 2 + 16, 0);
        ++stamp; conflict.clear(); stack.assign(1, s); mark[s] = stamp;
        // marks: stamp = in conflict, stamp ^ 0x80000000 = tested, not in conflict
        const unsigned NOT = stamp | 0x80000000u;
        while (!stack.empty()) {
            int u = stack.back(); stack.pop_back(); conflict.push_back(u);
            for (int i = 0; i <= d; ++i) {
                int w = Nb[(size_t)u * (d + 1) + i];
                if (mark[w] == stamp || mark[w] == NOT) continue;
                if (conflicts(w, p)) { mark[w] = stamp; stack.push_back(w); } else mark[w] = NOT;
            }
        }
        // new simplices on the cavity boundary
        fresh.clear();
        std::vector<int> nv(d + 1);
        for (int u : conflict) for (int i = 0; i <= d; ++i) {
            int w = Nb[(size_t)u * (d + 1) + i];
            if (mark[w] == stamp) continue;
            for (int j = 0; j <= d; ++j) nv[j] = V[(size_t)u * (d + 1) + j];
            nv[i] = p;
            int id = new_simplex(nv.data());
            if (mark.size() < alive.size()) mark.resize(alive.size() * 2 + 16, 0);
            mark[id] = 0;
            Nb[(size_t)id * (d + 1) + i] = w;
            for (int j = 0; j <= d; ++j) if (Nb[(size_t)w * (d + 1) + j] == u) Nb[(size_t)w * (d + 1) + j] = id;
            fresh.push_back(id);
        }
        // glue the new simplices along their ridges through p
        struct R { uint64_t h; int s, j, off; };
        std::vector<R> ridges; ridges.reserve(fresh.size() * d);
        std::vector<int>& RV = ridgeVerts; RV.clear();
        for (int id : fresh) {
            const int* v = &V[(size_t)id * (d + 1)]; int ip = -1; for (int j = 0; j <= d; ++j) if (v[j] == p) ip = j;
            for (int j = 0; j <= d; ++j) {
                if (j == ip) continue;
                int off = (int)RV.size();
                for (int k = 0; k <= d; ++k) if (k != j && k != ip) RV.push_back(v[k]);
                std::sort(RV.begin() + off, RV.end());
                uint64_t h = 1469598103934665603ull; for (int t = off; t < (int)RV.size(); ++t) { h ^= (uint64_t)(uint32_t)RV[t] + 0x9e37; h *= 1099511628211ull; }
                ridges.push_back({h, id, j, off});
            }
        }
        const int rl = d - 1;
        auto less = [&](const R& a, const R& b) { if (a.h != b.h) return a.h < b.h; return std::lexicographical_compare(RV.begin() + a.off, RV.begin() + a.off + rl, RV.begin() + b.off, RV.begin() + b.off + rl); };
        std::sort(ridges.begin(), ridges.end(), less);
        for (size_t i = 0; i + 1 < ridges.size(); ) {
            if (ridges[i].h == ridges[i + 1].h && std::equal(RV.begin() + ridges[i].off, RV.begin() + ridges[i].off + rl, RV.begin() + ridges[i + 1].off)) {
                Nb[(size_t)ridges[i].s * (d + 1) + ridges[i].j] = ridges[i + 1].s;
                Nb[(size_t)ridges[i + 1].s * (d + 1) + ridges[i + 1].j] = ridges[i].s;
                i += 2;
            } else ++i;
        }
        for (int u : conflict) { alive[u] = 0; freeList.push_back(u); }
        if (fresh.empty()) throw std::runtime_error("deld: empty cavity boundary (internal error)");
        last = fresh.back();
    }
};

}  // namespace deld
}  // namespace perseus
