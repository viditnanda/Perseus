// cech_dense.hpp -- all critical simplices of one dimension of the Čech radius function, by vectorised enumeration.
//
// A simplex τ is critical when its circumcentre is in its interior and no point lies strictly inside its ball. When
// neighbourhoods are no help (high dimension, or radii near the enclosing radius, where every set of points is a
// clique) all sets of j + 1 points have to be looked at. That is less than it sounds, once arranged well:
//
//  * Each τ is met from its longest edge ab (in a fixed total order of the edges). The other vertices lie in the
//    lens of ab, and by Jung's theorem R(τ)^2 <= j / (2 (j + 1)) |ab|^2.
//  * For a face σ of τ and a point y write p(y) for its power w.r.t. the circumball of σ, q(y) for its squared
//    distance to aff σ. A ball through σ with an interior point m of σ's ball outside has R^2 >= R(σ)^2 + p(m)^2 / 4 q(m).
//    If that is above Jung's bound, or above the threshold, no τ contains σ.
//  * The last vertex runs over whole rows of the distance matrix in single precision. The inverse C of the
//    Cayley-Menger matrix [0 1; 1 D] of σ gives everything as products with r = (1, |y - v_i|^2): C r = (p, μ), with μ the
//    barycentric coordinates of the projection of y, and r·C r = 2 q. τ = σ ∪ y has its centre inside iff p > 0 and
//    2 q λ_i > p μ_i for all i (λ those of the centre of σ), and m is in its ball iff 2 q p(m) < p (r_m·C r - |y - m|^2).
//    A few deep points m are tried in this loop, and settle nearly all y.
//  * Adding a vertex changes C by a matrix of rank one.
//
// Every single-precision test carries a bound for its rounding error and only dismisses what is clearly not
// critical. What remains is tested against all points; the caller gets the simplices that are clearly critical, and
// those left open for its exact predicates.
#pragma once
#include "cech_h1.hpp"
#include "crew.hpp"
#include <vector>
#include <array>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <limits>

namespace perseus {
namespace cech_dense {

struct Stats { long long faces = 0, scans = 0, left = 0, open = 0, critical = 0, loose = 0; };

#define PV_TYPES typedef typename Vec<VB>::F VF; typedef typename Vec<VB>::I VI; constexpr int V = VB / 4
namespace detail {
using cech_h1::detail::Vec; using cech_h1::detail::pv_any;
#ifndef PERSEUS_DENSE_MAXK
#define PERSEUS_DENSE_MAXK 11
#endif
constexpr int MAXK = PERSEUS_DENSE_MAXK, NB = 3, SLOTS = 32;   // vertices of σ at most; deep points tried in the scan, and kept for an edge
template <int K> struct ScanArgs {
    const float* row[K]; const float* deep[NB];
    float c0, lam[K], n0[K], N[K][K], sp, sl[K], lim; float pm[NB], mu[NB][K], sb[NB];
};
// the y in [from, to) that may complete σ to a critical simplex
template <int VB, int K> PV_INLINE int k_last(const ScanArgs<K>& s, int from, int to, int32_t* out) {
    PV_TYPES; int cnt = 0;
    for (int y = from; y < to; y += V) {                    // no early way out: the branches would be mispredicted
        VF D[K]; VI ok; { PV_LOAD(VF, x, s.row[0] + y); D[0] = x; ok = x <= s.lim; } for (int i = 1; i < K; ++i) { PV_LOAD(VF, x, s.row[i] + y); D[i] = x; ok &= (x <= s.lim); }
        VF p = s.lam[0] * D[0] + s.c0; for (int i = 1; i < K; ++i) p += s.lam[i] * D[i];
        ok &= (p > -s.sp); p = PV_MAX(p, VF{});
        VF mu[K], q = p; for (int i = 0; i < K; ++i) { VF m = s.N[i][0] * D[0] + s.n0[i]; for (int j = 1; j < K; ++j) m += s.N[i][j] * D[j]; mu[i] = m; q += D[i] * m; }
        for (int i = 0; i < K; ++i) ok &= (q * s.lam[i] - p * mu[i] > -s.sl[i]);
        for (int b = 0; b < NB; ++b) { PV_LOAD(VF, x, s.deep[b] + y); VF ip = s.pm[b] - x; for (int i = 0; i < K; ++i) ip += s.mu[b][i] * D[i]; ok &= ~(q * s.pm[b] - p * ip < -s.sb[b]); }
        if (!pv_any<VB>(ok)) continue;
        int32_t w[V]; __builtin_memcpy(w, &ok, VB); for (int i = 0; i < V; ++i) if (w[i]) out[cnt++] = y + i;
    }
    return cnt;
}
// For the points y < n of the rows r: p^2 / 4 q, a lower bound for the balls through σ that leave y out, if y is inside
// the ball of σ (rounding included), else 0. Kept: the largest one per slot, y going to slot y mod SLOTS.
template <int VB, int K> PV_INLINE void k_deep(const ScanArgs<K>& s, const float* const* r, float eq, int n, float* best, int32_t* who) {
    PV_TYPES; constexpr int G = SLOTS / V; VF N[G], Q[G]; VI M[G], at; for (int i = 0; i < V; ++i) at[i] = i;
    for (int g = 0; g < G; ++g) { N[g] = VF{}; Q[g] = VF{} + 1.0f; M[g] = VI{} - 1; }
    for (int y0 = 0; y0 < n; y0 += SLOTS) for (int g = 0; g < G; ++g, at = at + V) {
        const int y = y0 + g * V; VF D[K]; for (int i = 0; i < K; ++i) { PV_LOAD(VF, x, r[i] + y); D[i] = x; }
        VF p = s.lam[0] * D[0] + s.c0; for (int i = 1; i < K; ++i) p += s.lam[i] * D[i];
        p += s.sp; VI in = (p < 0) & (p > -3e38f);                                // not the vertices of σ, whose rows hold an infinity
        VF q = p; for (int i = 0; i < K; ++i) { VF m = s.N[i][0] * D[0] + s.n0[i]; for (int j = 1; j < K; ++j) m += s.N[i][j] * D[j]; q += D[i] * m; }
        q = PV_MAX(q, VF{}) + eq; const VF v = p * p; in &= (v * Q[g] > N[g] * q); N[g] = in ? v : N[g]; Q[g] = in ? q : Q[g]; M[g] = in ? at : M[g];
    }
    for (int g = 0; g < G; ++g) { const VF b = N[g] / (Q[g] + Q[g]); __builtin_memcpy(best + g * V, &b, VB); __builtin_memcpy(who + g * V, &M[g], VB); }
}
// Σ w_i |y - v_i|^2 against 2 R^2: y + 1 for some y clearly inside, 0 if all are clearly outside, -1 if neither
template <int VB, int K> PV_INLINE int k_empty(const float* const* row, const float* w, float lo, float hi, int n) {
    PV_TYPES; VI near = {}; constexpr int B = 128;
    for (int y0 = 0; y0 < n; y0 += B) {
        VI in = {};
        for (int y = y0; y < std::min(n, y0 + B); y += V) { VF s; { PV_LOAD(VF, x, row[0] + y); s = w[0] * x; } for (int i = 1; i < K; ++i) { PV_LOAD(VF, x, row[i] + y); s += w[i] * x; } in |= (s < lo); near |= (s < hi); }
        if (pv_any<VB>(in)) for (int y = y0; y < y0 + B; ++y) { float t = 0; for (int i = 0; i < K; ++i) t += w[i] * row[i][y]; if (t < lo * (1 + 1e-6f)) return y + 1; }
    }
    return pv_any<VB>(near) ? -1 : 0;
}
#undef PV_TYPES
template <int K> struct Kernels {
    int (*last)(const ScanArgs<K>&, int, int, int32_t*); void (*deep)(const ScanArgs<K>&, const float* const*, float, int, float*, int32_t*); int (*empty)(const float* const*, const float*, float, float, int);
#define PD_SET(NAME, VB, TARGET) \
    struct NAME { \
        TARGET static int last(const ScanArgs<K>& s, int a, int b, int32_t* o) { return k_last<VB, K>(s, a, b, o); } \
        TARGET static void deep(const ScanArgs<K>& s, const float* const* r, float e, int n, float* b, int32_t* w) { k_deep<VB, K>(s, r, e, n, b, w); } \
        TARGET static int empty(const float* const* r, const float* w, float lo, float hi, int n) { return k_empty<VB, K + 1>(r, w, lo, hi, n); } \
    };
    static Kernels table(int width);
};
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define PD_HAVE_WIDE 1
#endif
template <int K> struct Tables {
    typedef Kernels<K> T;
#ifdef PD_HAVE_WIDE
    PD_SET(V4, 64, PV_V4)
    PD_SET(V3, 32, PV_V3)
#endif
    PD_SET(V1, 16, )
};
template <int K> Kernels<K> Kernels<K>::table(int width) {
    typedef Tables<K> T; (void)width;
#ifdef PD_HAVE_WIDE
    if (width == 4) return {T::V4::last, T::V4::deep, T::V4::empty};
    if (width == 3) return {T::V3::last, T::V3::deep, T::V3::empty};
#endif
    return {T::V1::last, T::V1::deep, T::V1::empty};
}
}  // namespace detail

struct Cell { std::array<int32_t, detail::MAXK + 1> v; double r2; bool sure; };       // increasing vertices, the squared radius; sure: clearly critical

class Enumerator {
public:
    Stats st;
    // X: n rows of d coordinates, all distinct
    Enumerator(const double* X, int n_, int d, int threads = 1, int most = 4) : n(n_), stride((n_ + PAD - 1) / PAD * PAD), width(cech_h1::detail::Kernels::level(most)), crew(threads), S(crew.size()) {
        D.assign((size_t)n * n, 0.0); F.assign((size_t)n * stride + PAD, std::numeric_limits<float>::infinity());
        crew.each((size_t)n, 8, [&](size_t i, int) {
            const double* a = X + i * d; double* o = &D[i * n]; float* f = &F[i * stride];
            for (int j = 0; j < n; ++j) { const double* b = X + (size_t)j * d; double s = 0; for (int c = 0; c < d; ++c) { const double z = a[c] - b[c]; s += z * z; } o[j] = s; f[j] = (float)s; }
            f[i] = std::numeric_limits<float>::infinity();
        });
    }
    static double bytes_needed(double n) { return 12 * n * n; }
    static constexpr int MAXDIM = detail::MAXK;
    // the critical simplices with dim + 1 vertices and squared radius at most r2, in lexicographic order
    std::vector<Cell> run(int dim, double r2) {
        T2 = r2; for (Scratch& s : S) { s.out.clear(); s.st = Stats(); }
        go<2>(dim + 1);
        std::vector<Cell> all; for (Scratch& s : S) { all.insert(all.end(), s.out.begin(), s.out.end()); std::vector<Cell>().swap(s.out); st.faces += s.st.faces; st.scans += s.st.scans; st.left += s.st.left; st.open += s.st.open; st.critical += s.st.critical; st.loose += s.st.loose; }
        std::sort(all.begin(), all.end(), [](const Cell& a, const Cell& b) { return a.v < b.v; });
        return all;
    }
private:
    static constexpr int PAD = 64;
    struct Scratch { std::vector<Cell> out; Stats st; std::vector<int32_t> hit; };
    int n, stride, width; double T2 = 0; std::vector<double> D; std::vector<float> F; Crew crew; std::vector<Scratch> S;
    const float* row(int i) const { return &F[(size_t)i * stride]; }
    const double* drow(int i) const { return &D[(size_t)i * n]; }

    template <int TOP> void go(int top) {
        if (top != TOP) { if constexpr (TOP < detail::MAXK + 1) { go<TOP + 1>(top); return; } throw std::invalid_argument("cech: dimension of the cells"); }
        Walk<TOP> w0(*this);
        crew.each((size_t)n, 1, [&](size_t a, int t) { Walk<TOP> w(w0); w.S = &S[t]; w.from((int)a); });
    }
    // all critical simplices with TOP vertices, by longest edge
    template <int TOP> struct Walk {
        Enumerator& E; Scratch* S = nullptr; int n; double L = 0, bound = 0, thin[TOP + 1] = {}; float Lf = 0; int32_t v[TOP]; detail::Kernels<TOP - 1> K;
        int32_t cand[detail::SLOTS]; int nc = 0, killer = -1; alignas(64) float near[TOP][detail::SLOTS];           // points deep in the ball of ab, and their distances to v[i]
        explicit Walk(Enumerator& e) : E(e), n(e.n), K(detail::Kernels<TOP - 1>::table(e.width)) {}
        bool below(int i, int j) const {                            // the edge ij comes before ab = v[0] v[1]
            const float x = E.row(i)[j]; if (x != Lf) return x < Lf;
            if (i > j) std::swap(i, j);
            return i < v[0] || (i == v[0] && j < v[1]);
        }
        void from(int a) {
            v[0] = a; const double T = E.T2 * (1 + 1e-9);
            for (int b = a + 1; b < n; ++b) {
                v[1] = b; L = E.drow(a)[b]; Lf = E.row(a)[b]; if (L / 4 > T) continue;
                if (!(Lf > 1e-30f)) { all<2>(); continue; }                // squared distances leave the range of floats
                if constexpr (TOP == 2) edge(a, b);
                else {
                    bound = std::min(T, L * ((TOP - 1) / (2.0 * TOP)) * (1 + 1e-6));
                    const double h = 1 / (2 * L), C[3][3] = {{-L / 2, .5, .5}, {.5, -h, h}, {.5, h, -h}};
                    grow<2>(C);
                }
            }
        }
        void edge(int a, int b) {
            const float* r[2] = {E.row(a), E.row(b)}; const float w[2] = {1, 1}; const int e = K.empty(r, w, (float)(L * (1 - 1e-5)), (float)(L * (1 + 1e-5)), n);
            S->st.left++; if (e <= 0) put(L / 4, e == 0);
        }
        void put(double r2, bool sure) { Cell c; c.v.fill(-1); std::copy(v, v + TOP, c.v.begin()); std::sort(c.v.begin(), c.v.begin() + TOP); c.r2 = r2; c.sure = sure; S->out.push_back(c); (sure ? S->st.critical : S->st.open)++; }
        // σ = v[0..k), its inverse Cayley-Menger matrix; the simplices of TOP vertices that extend it
        template <int k> void grow(const double (&C)[k + 1][k + 1]) {
            constexpr float u = 6e-8f; S->st.faces++;
            // The entries of an inverse matrix have errors of about 1e-15 times the square of its size (measured with |ab|^2 as the
            // unit), and z and tq inherit them. The tests below have slacks of 1e-6 and 1e-7, so tq has to be larger than that by far.
            { double m = std::fabs(C[0][0]) / L; for (int i = 1; i <= k; ++i) { m = std::max(m, std::fabs(C[0][i])); for (int j = 1; j <= i; ++j) m = std::max(m, std::fabs(C[i][j]) * L); } thin[k] = std::max(1.0, m * m) * L; }
            detail::ScanArgs<k> s; const float c = (2 * k + 6) * u, Lm = Lf * (1 + 1e-6f); s.lim = Lf; s.c0 = (float)C[0][0];
            float M[k], sum = 0, P = -s.c0;
            for (int i = 0; i < k; ++i) {
                s.row[i] = E.row(v[i]); s.lam[i] = s.n0[i] = (float)C[0][i + 1]; float a = 0; for (int j = 0; j < k; ++j) { s.N[i][j] = (float)C[i + 1][j + 1]; a += std::fabs(s.N[i][j]); }
                M[i] = std::fabs(s.lam[i]) + Lm * a; sum += M[i]; P += Lm * std::fabs(s.lam[i]);
            }
            const float ep = c * P, e2 = ep + 2 * c * Lm * sum; s.sp = ep;
            for (int i = 0; i < k; ++i) s.sl[i] = std::fabs(s.lam[i]) * e2 + 2 * ep * M[i] + c * (2 * Lm * std::fabs(s.lam[i]) + 2 * P * M[i]);
            if (s.sl[0] > 0.01f * Lm) S->st.loose++;
            // the ball of σ has radius at most sqrt(3/8 ..) |ab|: the points inside are within 2 R of its vertices
            const float in = 4 * (float)bound / Lm > 1 ? 4 * (float)bound / Lm : 1;      // ratio of their squared distances to |ab|^2
            alignas(64) float best[detail::SLOTS]; int32_t who[detail::SLOTS]; const float* r[k]; const float spk = s.sp; s.sp = c * (-s.c0 + (P + s.c0) * in);
            for (int i = 0; i < k; ++i) r[i] = k == 2 ? s.row[i] : near[i];
            kernels<k>().deep(s, r, s.sp + 2 * c * in * in * Lm * sum, k == 2 ? n : nc, best, who); s.sp = spk;
            const double R2 = -C[0][0] / 2; float top = 0; for (int i = 0; i < detail::SLOTS; ++i) top = std::max(top, best[i]);
            if (R2 + top * (1 - 1e-5) > bound) return;
            if constexpr (k == 2) { nc = 0; for (int i = 0; i < detail::SLOTS; ++i) if (who[i] >= 0) { near[0][nc] = s.row[0][who[i]]; near[1][nc] = s.row[1][who[i]]; cand[nc++] = who[i]; } for (int i = nc; i < detail::SLOTS; ++i) near[0][i] = near[1][i] = std::numeric_limits<float>::infinity(); }
            const int first = k == 2 ? 0 : v[k - 1] + 1;
            if constexpr (k + 1 == TOP) {
                for (int b = 0; b < detail::NB; ++b) {                              // the deepest points, for the scan, and the last one that settled a simplex
                    int at = 0; for (int i = 1; i < detail::SLOTS; ++i) if (best[i] > best[at]) at = i;
                    if (!(best[at] > 0) && !(b == detail::NB - 1 && killer >= 0)) { s.deep[b] = s.row[0]; s.pm[b] = 0; s.sb[b] = std::numeric_limits<float>::infinity(); for (int j = 0; j < k; ++j) s.mu[b][j] = 0; continue; }
                    best[at] = 0; const int y = b == detail::NB - 1 && killer >= 0 ? killer : k == 2 ? who[at] : cand[who[at]]; double z[k + 1]; coords<k>(C, y, z);
                    s.deep[b] = E.row(y); s.pm[b] = (float)z[0]; float I = std::fabs(s.pm[b]) + 8 * Lm; for (int j = 0; j < k; ++j) { s.mu[b][j] = (float)z[j + 1]; I += Lm * std::fabs(s.mu[b][j]); }
                    s.sb[b] = std::fabs(s.pm[b]) * e2 + ep * I + c * (2 * Lm * std::fabs(s.pm[b]) + 2 * P * I);
                }
                if ((int)S->hit.size() < n + 16) S->hit.resize(n + 16);
                const int from = first & ~15, cnt = K.last(s, from, n, S->hit.data()); S->st.scans += n - from;
                for (int i = 0; i < cnt; ++i) if (S->hit[i] >= first) last<k>(C, S->hit[i]);
            } else {
                for (int y = first; y < n; ++y) {
                    bool ok = true; for (int i = 0; i < k && ok; ++i) ok = s.row[i][y] <= Lf && below(v[i], y);
                    if (!ok) continue;
                    double z[k + 1]; const double tq = coords<k>(C, y, z); v[k] = y;
                    if (!(tq > 1e-9 * thin[k])) { all<k + 1>(); continue; }           // too thin for this arithmetic
                    if (R2 + z[0] * z[0] / (2 * tq) > bound * (1 + 1e-6)) continue;
                    double C2[k + 2][k + 2]; for (int i = 0; i <= k; ++i) { for (int j = 0; j <= k; ++j) C2[i][j] = C[i][j] - z[i] * z[j] / tq; C2[i][k + 1] = C2[k + 1][i] = z[i] / tq; }
                    C2[k + 1][k + 1] = -1 / tq;
                    for (int i = 0; i < nc; ++i) near[k][i] = E.row(y)[cand[i]];
                    for (int i = nc; i < detail::SLOTS; ++i) near[k][i] = std::numeric_limits<float>::infinity();
                    grow<k + 1>(C2);
                }
            }
        }
        template <int k> const detail::Kernels<k>& kernels() { if constexpr (k + 1 == TOP) return K; else { static thread_local detail::Kernels<k> T[5]; auto& t = T[E.width]; if (!t.deep) t = detail::Kernels<k>::table(E.width); return t; } }
        template <int k> double coords(const double (&C)[k + 1][k + 1], int y, double* z) const {      // (p, μ); returns 2 q
            double r[k + 1]; r[0] = 1; for (int i = 0; i < k; ++i) r[i + 1] = E.drow(v[i])[y];
            double q = 0; for (int i = 0; i <= k; ++i) { double t = 0; for (int j = 0; j <= k; ++j) t += C[i][j] * r[j]; z[i] = t; q += t * r[i]; }
            return q;
        }
        template <int k> void all() {                               // every extension of v[0..k), left to the exact predicates
            if constexpr (k == TOP) put(-1, false);
            else for (int y = k == 2 ? 0 : v[k - 1] + 1; y < n; ++y) { bool ok = true; for (int i = 0; i < k && ok; ++i) ok = y != v[i] && below(v[i], y); if (ok) { v[k] = y; all<k + 1>(); } }
        }
        template <int k> void last(const double (&C)[k + 1][k + 1], int y) {
            for (int i = 0; i < k; ++i) if (!below(v[i], y)) return;
            S->st.left++; double z[k + 1]; const double tq = coords<k>(C, y, z); v[k] = y;
            if (!(tq > 1e-7 * thin[k])) { put(-1, false); return; }
            const double t = z[0] / tq, r2 = -C[0][0] / 2 + z[0] * t / 2; double lw = t; float w[k + 1]; const float* r[k + 1];
            if (r2 > bound * (1 + 1e-6)) return;
            for (int i = 0; i < k; ++i) { const double a = C[0][i + 1] - t * z[i + 1]; lw = std::min(lw, a); w[i] = (float)std::max(a, 0.0); r[i] = E.row(v[i]); }
            w[k] = (float)std::max(t, 0.0); r[k] = E.row(y);
            if (lw < -1e-7) return;
            const int e = K.empty(r, w, (float)(2 * r2 * (1 - 1e-5)), (float)(2 * r2 * (1 + 1e-5)), n); if (e > 0) { killer = e - 1; return; }
            put(r2, e == 0 && lw > 1e-7 && r2 <= E.T2 * (1 - 1e-9));
        }
    };
};

}  // namespace cech_dense
}  // namespace perseus
