// cech_h1.hpp -- H_0 and H_1 of the Čech (= alpha) filtration of points in R^d, any d: the edge engine.
//
// Input: n points. Output: a small filtered complex over Z with the same persistent H_0 and H_1, over every
// field and over Z. Its cells are the points, the critical edges and one relation per class that dies.
//
// Set-up. f(σ) is the squared diameter of the smallest enclosing ball of σ (4 r^2). An edge ab is crowded when
// a point m lies strictly inside its ball; then f(abm) = f(ab) and ab = am + mb from f(ab) on, a relation
// between shorter edges. The uncrowded edges outside the minimum spanning tree are the generators: with their
// tree paths they are a basis of the 1-cycles of every sublevel graph. Every edge has a normal form in the
// generators, and what is left to find is a set S of triangles whose boundaries span, at every level, the
// boundaries of all triangles. As in Velocech (Bjerkevik, Giunti, Schenfisch, Scolamiero) the search goes edge
// by edge: a triangle matters only while one of its edges has a nonzero normal form, so an edge is dropped as
// soon as its class is known to die. Differences:
//
//  * Sweep. Edges are visited in (nearly) increasing order of the least value a critical triangle on them can
//    have: the length for an uncrowded edge, and for a crowded edge ab the largest circle through a, b and one of
//    the points near a or b inside the ball of ab (type (ii) below), usually much larger. An edge looks at
//    its triangles only up to a limit a little above that value; if it is still nonzero there it is parked and
//    comes back when the sweep reaches the limit, by which time it has usually died. Long bars therefore never
//    trigger long searches, and most crowded edges are never looked at.
//  * Scans. All filters are one vectorised pass over two rows of a matrix of single-precision distances:
//    points inside the ball, triangles that cannot be critical, values.
//  * Each triangle once. A triangle already treated from another of its edges is skipped (Rec::lim).
//  * Threads. A visit is planned (normal form, bounds, scan, values) from the state at the start of a batch, and
//    committed (reduction of the triangles found) in order. An older state only knows later deaths, so a plan can
//    ask for triangles that have become useless but never misses one. Plans run in parallel.
//  * Relations over Z. Only pivots ±1 are eliminated; anything else is kept as an extra relation. When there is
//    none (nearly always) every pivot is a unit and the barcode is the same over every field.
//
// Which triangles may be left out (proof of completeness, by induction on f): τ = abc is
//   (i) obtuse, say at c: then c is inside the ball of ab, ab = am + mb is known for some m inside, and in the
//       tetrahedron abcm the faces acm, bcm have smaller f and abm is a known relation;
//  (ii) the strictly largest face of a tetrahedron abcx: ∂τ is a combination of smaller boundaries. This
//       covers x inside the ball of τ, in particular the test f(τ) < f(abm)-circle for m inside the ball of ab;
// (iii) such that all three edges have normal form 0 at f(τ);
//  (iv) treated. Every τ not of type (i), (ii) that some edge looks at below its limit is treated.
//
// Rounding. Values are the exact squared diameters correctly rounded to double. Rounding is monotone, so the
// output is the barcode of the exact filtration with its endpoints rounded: equal values stay equal and no order
// is ever wrong. Single-precision tests decide only when they are clear by a margin; every doubtful case falls to
// the side that costs work and not correctness. No general position is assumed.
#pragma once
#include "cech3.hpp"
#include "complex.hpp"
#include "crew.hpp"
#include "cech_cycles.hpp"
#include <vector>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <numeric>
#include <queue>
#include <memory>
#include <unordered_map>
#include <stdexcept>
#include <string>

namespace perseus {
namespace cech_h1 {

struct Unsupported : std::runtime_error { using std::runtime_error::runtime_error; };   // the caller takes another engine

struct Stats {
    size_t points = 0, duplicates = 0, critical_edges = 0, generators = 0, relations = 0, extra = 0;
    long long open = 0, visits = 0, parked = 0, climbs = 0, scans = 0, candidates = 0, link_skips = 0, seen_skips = 0, reduced = 0, zero = 0, swaps = 0, records = 0;
    double t_matrix = 0, t_edges = 0, t_order = 0, t_sweep = 0;
};

namespace detail {
namespace X3 = cech3::detail;

// ---------------------------------------------------------------- double-double and correct rounding
struct DD { double h, l; };
inline DD qts(double a, double b) { double x, y; X3::fast_two_sum(a, b, x, y); return {x, y}; }
inline DD add(DD a, DD b) { double s, e, t, f; X3::two_sum(a.h, b.h, s, e); X3::two_sum(a.l, b.l, t, f); e += t; DD r = qts(s, e); r.l += f; return qts(r.h, r.l); }
inline DD neg(DD a) { return {-a.h, -a.l}; }
inline DD mul(DD a, DD b) { double p, e; X3::two_prod(a.h, b.h, p, e); e += a.h * b.l + a.l * b.h; return qts(p, e); }
inline DD scale2(DD a, double c) { return {a.h * c, a.l * c}; }       // c a power of two
inline DD div(DD a, DD b) {
    double q1 = a.h / b.h; DD r = add(a, neg(mul(b, {q1, 0}))); double q2 = r.h / b.h;
    r = add(r, neg(mul(b, {q2, 0}))); double q3 = r.h / b.h; DD q = qts(q1, q2); return add(q, {q3, 0});
}
// |a_i - b_i|^2 for four pairs at once: exact differences and products, compensated sum of nonnegative terms.
// The relative error is about d^2 2^-106.
inline void sqdist4(const double* const a[4], const double* const b[4], int d, DD out[4]) {
    double s[4] = {0, 0, 0, 0}, r[4] = {0, 0, 0, 0};
    for (int c = 0; c < d; ++c) {
        double x[4], y[4]; for (int i = 0; i < 4; ++i) { x[i] = a[i][c]; y[i] = b[i][c]; }
        for (int i = 0; i < 4; ++i) {
            const double h = x[i] - y[i], bv = x[i] - h, l = (x[i] - (h + bv)) + (bv - y[i]);
            double p, e; X3::two_prod(h, h, p, e);
            const double t = s[i] + p, w = t - s[i];
            r[i] += ((s[i] - (t - w)) + (p - w)) + (e + 2 * h * l + l * l); s[i] = t;
        }
    }
    for (int i = 0; i < 4; ++i) out[i] = qts(s[i], r[i]);
}
inline DD sqdist(const double* a, const double* b, int d) { const double* A[4] = {a, a, a, a}; const double* B[4] = {b, b, b, b}; DD o[4]; sqdist4(A, B, d, o); return o[0]; }
inline X3::EX sqdist_ex(const double* a, const double* b, int d) {
    X3::EX s = X3::zero<X3::EX>();
    for (int c = 0; c < d; ++c) { X3::EX z = X3::mkd<X3::EX>(a[c], b[c]); s = s + z * z; }
    return s;
}
// a double-double with relative error below 2^-82, rounded to the nearest double. Returns false when the
// value is too close to a midpoint between two doubles to tell (the caller then decides exactly).
inline bool round_dd(DD v, double& out) {
    out = v.h; if (v.l == 0 || v.h == 0) return true;
    const double nb = std::nextafter(v.h, v.l > 0 ? INFINITY : -INFINITY);
    const double half = std::fabs(nb - v.h) * 0.5;
    return std::fabs(std::fabs(v.l) - half) > std::fabs(v.h) * 0x1p-80;
}
// v.h, or its neighbour, or (a tie) the even one, by the sign of (exact value - midpoint)
template <class Sign> inline double settle(DD v, Sign sgn_minus) {
    const double nb = std::nextafter(v.h, v.l > 0 ? INFINITY : -INFINITY), half = (nb - v.h) * 0.5;
    const int s = sgn_minus(v.h, half);
    if (s == 0) { uint64_t u; std::memcpy(&u, &v.h, 8); return (u & 1) ? nb : v.h; }
    return ((s > 0) == (nb > v.h)) ? nb : v.h;
}

// f of an edge and of a triangle (squared diameters of the smallest enclosing balls), exact and then rounded to
// the nearest double. They need an arena (cech3::detail::arena()) for the rare exact decision.
inline double rounded_edge(const double* a, const double* b, int d) {
    const DD v = sqdist(a, b, d); double r;
    if (!round_dd(v, r)) {
        X3::Scope sc; const X3::EX E = sqdist_ex(a, b, d);
        r = settle(v, [&](double h, double hf) { return X3::sgn_n(E - X3::EX{X3::const_exp(h)} - X3::EX{X3::const_exp(hf)}); });
    }
    return r;
}
// v: |ab|^2, |bc|^2, |ac|^2 in double-double
inline double rounded_triangle(const double* a, const double* b, const double* c, int d, const DD v[3]) {
    typedef X3::EX EX;
    const double* U[3] = {a, b, a}; const double* V[3] = {b, c, c};
    int o[3] = {0, 1, 2};
    std::sort(o, o + 3, [&](int i, int j) { return v[i].h != v[j].h ? v[i].h < v[j].h : v[i].l < v[j].l; });
    const DD x = v[o[0]], y = v[o[1]], z = v[o[2]];
    const DD t = add(add(x, y), neg(z));                         // <= 0: not acute, the longest side is a diameter
    if (t.h <= z.h * 0x1p-78) return rounded_edge(U[o[2]], V[o[2]], d);
    const DD xy4 = scale2(mul(x, y), 4), q = div(mul(xy4, z), add(xy4, neg(mul(t, t)))); double r;
    if (!round_dd(q, r)) {
        X3::Scope sc; EX E[3]; for (int i = 0; i < 3; ++i) E[i] = sqdist_ex(U[o[i]], V[o[i]], d);
        EX T = E[0] + E[1] - E[2], F = E[0] * E[1] * EX{X3::const_exp(4)}, den = F - T * T, num = F * E[2];
        r = settle(q, [&](double h, double hf) { return X3::sgn_n(num - den * EX{X3::const_exp(h)} - den * EX{X3::const_exp(hf)}); });
    }
    return r;
}

inline double rounded_triangle(const double* a, const double* b, const double* c, int d) {
    const double* U[4] = {a, b, a, a}; const double* V[4] = {b, c, c, c}; DD v[4]; sqdist4(U, V, d, v); return rounded_triangle(a, b, c, d, v);
}

// ---------------------------------------------------------------- vector kernels
// Written once with compiler vector extensions, for a vector of VB bytes; instantiated for AVX-512, AVX2 and the
// baseline, and chosen at run time (Kernels::get), so that a portable build is as fast as a native one.
constexpr int W = 64;                                           // block size: rows are padded, and scanned, by blocks of W floats
constexpr float TERR = 3e-7f;                                   // relative error of (p - q) + r for distances p, q, r, by the largest
constexpr float EPS = 4e-6f;                                    // margin of single-precision tests
template <int VB> struct Vec { typedef float F __attribute__((vector_size(VB))); typedef int32_t I __attribute__((vector_size(VB))); typedef int64_t L __attribute__((vector_size(VB))); typedef double D __attribute__((vector_size(VB))); };
#define PV_INLINE __attribute__((always_inline)) inline
#define PV_TYPES typedef typename Vec<VB>::F VF; typedef typename Vec<VB>::I VI; constexpr int V = VB / 4
#define PV_LOAD(T, v, p) T v; __builtin_memcpy(&v, (p), VB)
#define PV_MIN(a, b) ((a) < (b) ? (a) : (b))
#define PV_MAX(a, b) ((a) > (b) ? (a) : (b))
template <int VB> PV_INLINE bool pv_any(const typename Vec<VB>::I& m) { int64_t w[VB / 8]; __builtin_memcpy(w, &m, VB); int64_t o = 0; for (int i = 0; i < VB / 8; ++i) o |= w[i]; return o != 0; }

// out[j] = |A - B_j|^2 for the cnt points of a transposed block (coordinate c of point j at Bt[c * cnt + j])
template <int VB> PV_INLINE void k_sqdist(const double* A, const double* Bt, int d, int cnt, double* out) {
    for (int j = 0; j < cnt; ++j) out[j] = 0;
    for (int c = 0; c < d; ++c) { const double a = A[c]; const double* B = Bt + (size_t)c * cnt; for (int j = 0; j < cnt; ++j) { double z = a - B[j]; out[j] += z * z; } }
}
// |ac|^2 and |bc|^2 in double-double, as sqdist4 does it but over the coordinates: eight at a time, each lane with its own compensated
// sum, and the lanes added without loss at the end. Points are padded with zeros to a multiple of eight coordinates.
constexpr int CW = 8;
template <int VB> PV_INLINE void k_exact2(const double* a, const double* b, const double* c, int dp, double* out) {
    constexpr int V = VB / 8, R = CW / V; typedef typename Vec<VB>::D VD; const double* from[2] = {a, b};
    VD s[2][R] = {}, r[2][R] = {};
    for (int q = 0; q < dp; q += CW) for (int j = 0; j < R; ++j) {
        PV_LOAD(VD, y, c + q + j * V);
        for (int k = 0; k < 2; ++k) {
            PV_LOAD(VD, x, from[k] + q + j * V);
            const VD h = x - y, bv = x - h, l = (x - (h + bv)) + (bv - y), p = h * h; VD e;
            if constexpr (VB > 16) for (int i = 0; i < V; ++i) e[i] = __builtin_fma(h[i], h[i], -p[i]);
            else for (int i = 0; i < V; ++i) { double u, v; X3::two_prod(h[i], h[i], u, v); e[i] = v; }
            const VD t = s[k][j] + p, w = t - s[k][j];
            r[k][j] += ((s[k][j] - (t - w)) + (p - w)) + (e + 2 * h * l + l * l); s[k][j] = t;
        }
    }
    for (int k = 0; k < 2; ++k) {
        double S[CW], T[CW]; __builtin_memcpy(S, s[k], sizeof S); __builtin_memcpy(T, r[k], sizeof T);
        for (int m = CW / 2; m; m /= 2) for (int i = 0; i < m; ++i) { double x, e; X3::two_sum(S[i], S[i + m], x, e); S[i] = x; T[i] += T[i + m] + e; }
        const DD v = qts(S[0], T[0]); out[2 * k] = v.h; out[2 * k + 1] = v.l;
    }
}
// For one a, a point m (dam = |am|^2) and a block of W points b: raise L[b] to a lower bound for the squared
// diameter of the circle through a, b, m and set M[b] = m, wherever m is clearly inside the ball of ab.
template <int VB> PV_INLINE void k_raise(const float* Da, const float* Dm, float dam, int m, float* L, int32_t* M) {
    PV_TYPES; const float s = 1 - EPS; VI vm = {}; vm = vm + m;
    for (int b = 0; b < W; b += V) {
        PV_LOAD(VF, x, Da + b); PV_LOAD(VF, y, Dm + b); PV_LOAD(VF, l, L + b); PV_LOAD(VI, k, M + b);
        // x is the longest side; t < 0 carries an absolute error of a few ulps of x, which matters when the three
        // points are nearly collinear: the denominator is raised by what that can do
        VF t = (dam - x) + y, r = x * TERR - t, ab4 = 4 * dam * y, den = ab4 - t * t, q = ab4 * x / (PV_MAX(den, VF{}) + ab4 * 4e-6f + 2 * r * x * TERR);
        VI hit = (y + dam < x * s) & (q > l);
        l = hit ? q : l; k = hit ? vm : k; __builtin_memcpy(L + b, &l, VB); __builtin_memcpy(M + b, &k, VB);
    }
}
// a point c of the block with Da[c] + Db[c] < lim, or -1
template <int VB> PV_INLINE int k_inside(const float* Da, const float* Db, float lim) {
    PV_TYPES; VI any = {};
    for (int q = 0; q < W; q += V) { PV_LOAD(VF, x, Da + q); PV_LOAD(VF, y, Db + q); any |= (x + y < lim); }
    if (!pv_any<VB>(any)) return -1;
    for (int q = 0; q < W; ++q) if (Da[q] + Db[q] < lim) return q;
    return -1;
}
// For the edge ab with squared length x and distance rows A, B, over the listed blocks: g[c] = the squared diameter
// of the circle through a, b, c where the triangle is not clearly obtuse, +inf elsewhere. Returns the largest
// lower bound of a circle through a, b and a point clearly inside the ball of ab (0 if there is none); every
// critical triangle on ab has at least that value. Gives up early once the bound exceeds 'stop'.
template <int VB> PV_INLINE float k_scan(const float* A, const float* B, float x, const int32_t* blocks, int nb, float* g, float stop, float* least) {
    PV_TYPES; const float s = 1 - EPS; VF X = {}; X = X + x; VF I = {}; I = I + __builtin_inff(); VF L = {}, M = I; float lb = 0;
    for (int i = 0; i < nb; ++i) {
        VI ins = {};
        for (int c = blocks[i] * W, e = c + W; c < e; c += V) {
            PV_LOAD(VF, y, A + c); PV_LOAD(VF, z, B + c);
            VF lo = PV_MIN(X, y), hi = PV_MAX(X, y), a = PV_MIN(lo, z), h = PV_MAX(hi, z), m = PV_MIN(hi, z), b = PV_MAX(lo, m);
            VF t = (b - h) + a, ab4 = 4 * a * b, num = ab4 * h, den = ab4 - t * t;
            VI in = (y + z < X * s), bad = (X + y < z * s) | (X + z < y * s); ins |= in;
            VF q = num / (den + ab4 * 4e-6f); q = PV_MAX(q, h);
            VF at = t < 0 ? -t : t, low = num / (PV_MAX(den, VF{}) + ab4 * 4e-6f + 2 * (at + h * TERR) * h * TERR);      // see k_raise
            VF ql = in ? low : L; L = PV_MAX(L, ql);
            q = (in | bad) ? I : q; M = PV_MIN(M, q); __builtin_memcpy(g + c, &q, VB);
        }
        if (pv_any<VB>(ins)) { float w[V]; __builtin_memcpy(w, &L, VB); for (int j = 0; j < V; ++j) lb = lb > w[j] ? lb : w[j]; if (lb > stop) return lb; }
    }
    float w[V]; __builtin_memcpy(w, &M, VB); float r = __builtin_inff(); for (int j = 0; j < V; ++j) r = r < w[j] ? r : w[j]; *least = r;
    return lb;
}
template <int VB> PV_INLINE int k_select(const float* g, float lo, float hi, const int32_t* blocks, int nb, int32_t* out) {
    PV_TYPES; int k = 0;
    for (int i = 0; i < nb; ++i) {
        const int c = blocks[i] * W; VI any = {};
        for (int q = c; q < c + W; q += V) { PV_LOAD(VF, x, g + q); any |= (x >= lo) & (x < hi); }
        if (pv_any<VB>(any)) for (int q = c; q < c + W; ++q) { out[k] = q; k += (g[q] >= lo) & (g[q] < hi); }   // out has room for every point, and one is never taken
    }
    return k;
}
// blocks that can hold a point c with max(|ac|^2, |bc|^2) < up, given the least entry of every block of both rows
template <int VB> PV_INLINE int k_blocks(const float* ma, const float* mb, float up, int nb, int32_t* out) { int k = 0; for (int i = 0; i < nb; ++i) { out[k] = i; k += (ma[i] < up) & (mb[i] < up); } return k; }
// Candidates c = 0..k-1 (padded) with y = |ac|^2, z = |bc|^2, value g; a treated point r with (yr, zr, gr) and
// w = |cr|^2: alive[c] = 0 where abc is strictly the largest face of the tetrahedron abcr.
template <int VB> PV_INLINE void k_link(const float* y, const float* z, const float* g, const float* w, float yr, float zr, float gr, int k, int32_t* alive) {
    PV_TYPES; const VF Y = VF{} + yr, Z = VF{} + zr;
    for (int c = 0; c < k; c += V) {
        PV_LOAD(VF, p, y + c); PV_LOAD(VF, q, z + c); PV_LOAD(VF, G, g + c); PV_LOAD(VF, u, w + c); PV_LOAD(VI, al, alive + c);
        const VF below = G * (1 - 4 * EPS); VI ok = gr < below;
        for (int side = 0; side < 2; ++side) {
            const VF e = side ? q : p, f = side ? Z : Y;
            VF lo = PV_MIN(e, f), hi = PV_MAX(e, f), a = PV_MIN(lo, u), h = PV_MAX(hi, u), m = PV_MIN(hi, u), b = PV_MAX(lo, m), t = (b - h) + a, ab4 = 4 * a * b;
            ok &= (h < below) & ((t <= 0) | (ab4 * h < below * (ab4 - t * t)));
        }
        al &= ~ok; __builtin_memcpy(alive + c, &al, VB);
    }
}
#undef PV_TYPES

struct Kernels {
    void (*sqdist)(const double*, const double*, int, int, double*);
    void (*exact2)(const double*, const double*, const double*, int, double*);
    void (*raise)(const float*, const float*, float, int, float*, int32_t*);
    int (*inside)(const float*, const float*, float);
    float (*scan)(const float*, const float*, float, const int32_t*, int, float*, float, float*);
    int (*select)(const float*, float, float, const int32_t*, int, int32_t*);
    int (*blocks)(const float*, const float*, float, int, int32_t*);
    void (*link)(const float*, const float*, const float*, const float*, float, float, float, int, int32_t*);
#define PV_KERNELS(NAME, VB, ATTR) \
    struct NAME { \
        ATTR static void sqdist(const double* a, const double* b, int d, int c, double* o) { k_sqdist<VB>(a, b, d, c, o); } \
        ATTR static void exact2(const double* a, const double* b, const double* c, int d, double* o) { k_exact2<VB>(a, b, c, d, o); } \
        ATTR static void raise(const float* a, const float* m, float x, int i, float* L, int32_t* M) { k_raise<VB>(a, m, x, i, L, M); } \
        ATTR static int inside(const float* a, const float* b, float l) { return k_inside<VB>(a, b, l); } \
        ATTR static float scan(const float* a, const float* b, float x, const int32_t* bl, int nb, float* g, float s, float* l) { return k_scan<VB>(a, b, x, bl, nb, g, s, l); } \
        ATTR static int select(const float* g, float lo, float hi, const int32_t* bl, int nb, int32_t* o) { return k_select<VB>(g, lo, hi, bl, nb, o); } \
        ATTR static int blocks(const float* a, const float* b, float u, int nb, int32_t* o) { return k_blocks<VB>(a, b, u, nb, o); } \
        ATTR static void link(const float* y, const float* z, const float* g, const float* w, float yr, float zr, float gr, int k, int32_t* al) { k_link<VB>(y, z, g, w, yr, zr, gr, k, al); } \
        static Kernels table() { return {sqdist, exact2, raise, inside, scan, select, blocks, link}; } \
    };
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define PV_V4 __attribute__((target("avx512f,avx512bw,avx512dq,avx512vl,avx2,fma")))
#define PV_V3 __attribute__((target("avx2,fma")))
    PV_KERNELS(V4, 64, PV_V4)
    PV_KERNELS(V3, 32, PV_V3)
    PV_KERNELS(V1, 16, )
    // the widest the machine has, or narrower on request (tests): 1 = 128, 3 = 256, 4 = 512 bits
    static int level(int most = 4) {
        // GCC takes 512-bit vectors apart when the translation unit itself is not compiled for AVX-512 (2.6x slower
        // overall), and its 256-bit code is fine: a portable GCC build stops at AVX2
#if defined(__clang__) || defined(__AVX512F__)
        constexpr bool wide = true;
#else
        constexpr bool wide = false;
#endif
        if (wide && most >= 4 && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512dq") && __builtin_cpu_supports("avx512vl")) return 4;
        if (most >= 3 && __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return 3;
        return 1;
    }
    static Kernels get(int most = 4) { const int l = level(most); return l == 4 ? V4::table() : l == 3 ? V3::table() : V1::table(); }
#else
    PV_KERNELS(V1, 16, )
    static int level(int = 4) { return 1; }
    static Kernels get(int = 4) { return V1::table(); }
#endif
};
inline float row_max_finite(const float* p, int self, int n) { float r = 0; for (int c = 0; c < n; ++c) if (c != self) r = std::max(r, p[c]); return r; }

// ---------------------------------------------------------------- integer combinations of generators
struct Term { int32_t g, c; };
class Accumulator {                                             // dense coefficients, a 64-ary tree over the support
    std::vector<int32_t> co; std::vector<std::vector<uint64_t>> lv;
public:
    void init(size_t m) { co.assign(m + 1, 0); lv.clear(); size_t k = m / 64 + 1; for (;;) { lv.emplace_back(k, 0); if (k == 1) break; k = (k + 63) / 64; } }
    void add(int32_t g, int64_t c) {
        int64_t v = (int64_t)co[g] + c; if (v > INT32_MAX || v < -INT32_MAX) throw Unsupported("cech h1: coefficient overflow");
        co[g] = (int32_t)v; size_t i = (size_t)g;
        for (auto& L : lv) { uint64_t b = 1ull << (i & 63); i >>= 6; if (L[i] & b) break; L[i] |= b; }
    }
    // the largest generator with a nonzero coefficient, or -1
    int32_t top() {
        for (;;) {
            if (!lv.back()[0]) return -1;
            size_t i = 0; for (size_t k = lv.size(); k-- > 0;) i = i << 6 | (63 - __builtin_clzll(lv[k][i]));
            if (co[i]) return (int32_t)i;
            clear_bit(i);
        }
    }
    int32_t coef(int32_t g) const { return co[g]; }
    void remove(int32_t g) { co[g] = 0; clear_bit((size_t)g); }
private:
    void clear_bit(size_t i) { for (auto& L : lv) { uint64_t b = 1ull << (i & 63); i >>= 6; L[i] &= ~b; if (L[i]) break; } }
};

}  // namespace detail

class Engine {
    typedef std::vector<detail::Term> Col;
    static constexpr double INF = std::numeric_limits<double>::infinity();
public:
    Stats st;
    explicit Engine(int width = 4, int threads = 1) : K(detail::Kernels::get(width)), crew(threads), S(crew.size()) {}
    // pts: n * d coordinates. value(f / 4) turns a squared radius into the filtration value reported.
    template <class Val>
    FilteredComplex run(const std::vector<double>& pts, int dd, Val value) {
        d = dd;
        cech3::detail::Arena* saved = cech3::detail::arena(); cech3::detail::arena() = &arena_;
        struct Restore { cech3::detail::Arena* a; ~Restore() { cech3::detail::arena() = a; } } restore{saved};
        auto t0 = now(); prepare(pts);
        if (n >= 2) { matrix(); auto t1 = now(); st.t_matrix = secs(t0, t1); edges(); auto t2 = now(); st.t_edges = secs(t1, t2); order(); auto t3 = now(); st.t_order = secs(t2, t3); sweep(); st.t_sweep = secs(t3, now()); }
        return assemble(value);
    }
    static double bytes_needed(double n) { return 10 * n * n; }     // distances 4, records 2, bounds 2, visiting order 2

private:
    cech3::detail::Arena arena_;
    // what a thread needs to plan visits
    struct Scratch {
        detail::Accumulator acc, aux; std::vector<float> g, cy, cz, cg, cw; std::vector<int32_t> sel, blocks, alive;
        int32_t treated[8]; int ntreated = 0; cech3::detail::Arena arena; Stats st;
    };
    // makes the thread's own arena current for the exact predicates
    struct UseArena { cech3::detail::Arena* saved; explicit UseArena(Scratch& s) : saved(cech3::detail::arena()) { cech3::detail::arena() = &s.arena; } ~UseArena() { cech3::detail::arena() = saved; } };
    int n = 0, d = 0, stride = 0; double unit = 1;              // values are multiplied by 'unit' (a power of two)
    detail::Kernels K; mutable Crew crew; std::vector<Scratch> S; int nblk = 0; std::vector<float> near; std::vector<int32_t> nn; int NK = 0;
    std::vector<double> X, XP; int dp = 0;                      // the points; the same padded with zeros to dp coordinates
    std::vector<float> D;                // D: n rows, padded to whole vectors with +inf
    // pair (a < b): >= 0 its record; ZERO: normal form 0; <= -2: crowded, -2 - m the point m inside, not resolved yet
    std::vector<int32_t> info; static constexpr int32_t ZERO = -1;
    struct Crit { double f; int32_t a, b; };
    std::vector<Crit> crit, tree, gen;                          // critical edges; the spanning tree; the generators in order
    std::vector<double> death; std::vector<Col> col;            // g = Σ col[g] from death[g] on
    struct Extra { double t; Col c; };                          // relations whose leading coefficient is not ±1
    std::vector<Extra> extra; std::vector<int32_t> extraOf;     // extraOf[g]: the relation led by g with the smallest leading coefficient
    struct Rec { int32_t a, b; int64_t off; int32_t len; double lim; };   // lim: every triangle on ab with f < lim is accounted for
    std::vector<Rec> rec; std::vector<detail::Term> pool;
    std::vector<uint32_t> stream;                               // pairs in nearly increasing length
    detail::Accumulator acc;

    typedef std::chrono::steady_clock::time_point TP;
    static TP now() { return std::chrono::steady_clock::now(); }
    static double secs(TP a, TP b) { return std::chrono::duration<double>(b - a).count(); }
    const double* P(int i) const { return X.data() + (size_t)i * d; }
    const float* row(int i) const { return D.data() + (size_t)i * stride; }
    size_t pairIdx(int a, int b) const { if (a > b) std::swap(a, b); return (size_t)a * (2 * (size_t)n - a - 1) / 2 + (b - a - 1); }

    void prepare(const std::vector<double>& pts) {
        const int m = (int)(pts.size() / d); st.points = (size_t)m;
        std::vector<int> o(m); std::iota(o.begin(), o.end(), 0);
        auto less = [&](int a, int b) { return std::lexicographical_compare(pts.begin() + (size_t)a * d, pts.begin() + (size_t)(a + 1) * d, pts.begin() + (size_t)b * d, pts.begin() + (size_t)(b + 1) * d); };
        std::sort(o.begin(), o.end(), less);
        for (int i = 0; i < m; ++i) {
            if (i > 0 && !less(o[i - 1], o[i])) { st.duplicates++; continue; }
            X.insert(X.end(), pts.begin() + (size_t)o[i] * d, pts.begin() + (size_t)(o[i] + 1) * d);
        }
        spatial_order();
        n = (int)(X.size() / d); if (n >= 65536) throw Unsupported("cech h1: more than 65535 points");
    }

    // order the points by a k-d tree with leaves of W points, so that a block of a row is a small region
    void spatial_order() {
        const int m = (int)(X.size() / d); if (m <= detail::W) return;
        std::vector<int> o(m); std::iota(o.begin(), o.end(), 0); std::vector<std::pair<int, int>> todo{{0, m}};
        while (!todo.empty()) {
            const auto [lo, hi] = todo.back(); todo.pop_back(); if (hi - lo <= detail::W) continue;
            int ax = 0; double ext = -1;
            for (int c = 0; c < d; ++c) { double p = INF, q = -INF; for (int i = lo; i < hi; ++i) { const double v = X[(size_t)o[i] * d + c]; p = std::min(p, v); q = std::max(q, v); } if (q - p > ext) { ext = q - p; ax = c; } }
            const int mid = lo + ((hi - lo + 2 * detail::W - 1) / (2 * detail::W)) * detail::W;      // a multiple of W from the start
            std::nth_element(o.begin() + lo, o.begin() + mid, o.begin() + hi, [&](int i, int j) { const double u = X[(size_t)i * d + ax], v = X[(size_t)j * d + ax]; return u != v ? u < v : i < j; });
            todo.push_back({lo, mid}); todo.push_back({mid, hi});
        }
        std::vector<double> Y(X.size()); for (int i = 0; i < m; ++i) std::copy(&X[(size_t)o[i] * d], &X[(size_t)o[i] * d] + d, &Y[(size_t)i * d]);
        X.swap(Y);
    }

    void matrix() {
        stride = (n + detail::W - 1) / detail::W * detail::W;
        double ext = 0; for (int c = 0; c < d; ++c) { double lo = INF, hi = -INF; for (int i = 0; i < n; ++i) { lo = std::min(lo, P(i)[c]); hi = std::max(hi, P(i)[c]); } ext = std::max(ext, hi - lo); }
        int e; std::frexp(ext, &e); if (e > 400 || e < -400) throw Unsupported("cech h1: extreme coordinates");
        unit = std::ldexp(1.0, -2 * e);
        dp = (d + detail::CW - 1) / detail::CW * detail::CW; XP.assign((size_t)n * dp, 0); for (int i = 0; i < n; ++i) std::copy(P(i), P(i) + d, &XP[(size_t)i * dp]);
        D.assign((size_t)n * stride, INFINITY);
        const int BL = 256; std::vector<double> least1(crew.size(), INF);
        crew.each((size_t)(n + BL - 1) / BL, 1, [&](size_t bi, int th) {
            const int b0 = (int)bi * BL, cnt = std::min(BL, n - b0); std::vector<double> Bt((size_t)BL * d), buf(BL); double& least = least1[th];
            for (int c = 0; c < d; ++c) for (int j = 0; j < cnt; ++j) Bt[(size_t)c * cnt + j] = P(b0 + j)[c];
            for (int a = 0; a < b0 + cnt; ++a) {
                K.sqdist(P(a), Bt.data(), d, cnt, buf.data());
                float* R = &D[(size_t)a * stride + b0];
                for (int j = 0; j < cnt; ++j) { const double v = buf[j] * unit; R[j] = (float)v; if (b0 + j != a && v < least) least = v; }
            }
        });
        const double least = *std::min_element(least1.begin(), least1.end());
        if (least < 1e-28) throw Unsupported("cech h1: nearly coincident points");
        for (int a = 0; a < n; ++a) D[(size_t)a * stride + a] = INFINITY;       // so that no scan ever pairs an edge with its own end
        const int T = 64;                                       // mirror the upper blocks
        crew.each((size_t)(n + T - 1) / T, 1, [&](size_t ti, int) { const int i0 = (int)ti * T; for (int j0 = i0; j0 < n; j0 += T)
            for (int i = i0; i < std::min(n, i0 + T); ++i) for (int j = std::max(j0, i + 1); j < std::min(n, j0 + T); ++j) D[(size_t)j * stride + i] = D[(size_t)i * stride + j]; });
        nblk = stride / detail::W; near.resize((size_t)n * nblk);           // least entry of every block of every row
        crew.each((size_t)n, 16, [&](size_t a, int) { for (int k = 0; k < nblk; ++k) { const float* R = row((int)a) + k * detail::W; float m = R[0]; for (int i = 1; i < detail::W; ++i) m = R[i] < m ? R[i] : m; near[(size_t)a * nblk + k] = m; } });
    }

    double dist(int a, int b) const { double s = 0; const double* A = P(a); const double* B = P(b); for (int c = 0; c < d; ++c) { double z = A[c] - B[c]; s += z * z; } return s; }
    double value_edge(int a, int b) const { return detail::rounded_edge(P(a), P(b), d) * unit; }
    const double* PP(int i) const { return XP.data() + (size_t)i * dp; }
    double value_triangle(int a, int b, int c, const detail::DD& ab) const {
        double o[4]; K.exact2(PP(a), PP(b), PP(c), dp, o); const detail::DD v[3] = {ab, {o[2], o[3]}, {o[0], o[1]}};
        return detail::rounded_triangle(P(a), P(b), P(c), d, v) * unit;
    }

    // ---------------------------------------------------------------- crowded edges, spanning tree, generators
    std::vector<float> low;                                     // per pair: no critical triangle on it below this value
    void edges() {
        using detail::W;
        info.assign((size_t)n * (n - 1) / 2, ZERO); low.assign(info.size(), 0);
        NK = std::min(n - 1, 12); const int T = W;
        nn.resize((size_t)n * NK);
        crew.each((size_t)n, 16, [&](size_t ai, int) {
            const int a = (int)ai; std::vector<std::pair<float, int32_t>> cl; std::vector<std::pair<float, int>> bo(nblk);                           // the NK nearest points of a, nearest first
            const float* A = row(a); const float* R = &near[(size_t)a * nblk]; cl.clear(); float cut = INFINITY;
            for (int k = 0; k < nblk; ++k) bo[k] = {R[k], k};
            std::sort(bo.begin(), bo.end());
            for (const auto& bk : bo) {
                if (bk.first >= cut) break;
                for (int b = bk.second * W, e = std::min(n, b + W); b < e; ++b) if (A[b] < cut && b != a) cl.push_back({A[b], b});
                if ((int)cl.size() > NK) { std::nth_element(cl.begin(), cl.begin() + NK - 1, cl.end()); cl.resize(NK); cut = cl[NK - 1].first; }
            }
            std::sort(cl.begin(), cl.end()); for (int i = 0; i < NK; ++i) nn[(size_t)a * NK + i] = cl[i].second;
        });
        const float s = 1 - detail::EPS, u = 1 + detail::EPS;
        struct Open { int a, b; int32_t doubt; };
        std::vector<std::pair<int, int>> tiles; for (int i0 = 0; i0 < n; i0 += T) for (int j0 = i0; j0 < n; j0 += T) tiles.push_back({i0, j0});
        std::vector<std::vector<Crit>> found(crew.size()); std::vector<long long> opened(crew.size(), 0);
        std::vector<std::vector<float>> TL(2 * crew.size(), std::vector<float>(T * T)); std::vector<std::vector<int32_t>> TM(2 * crew.size(), std::vector<int32_t>(T * T));
        crew.each(tiles.size(), 1, [&](size_t ti, int th) {
            UseArena ua(S[th]); const int i0 = tiles[ti].first, j0 = tiles[ti].second; std::vector<Open> open;
            std::vector<float>& L1 = TL[2 * th]; std::vector<float>& L2 = TL[2 * th + 1]; std::vector<int32_t>& M1 = TM[2 * th]; std::vector<int32_t>& M2 = TM[2 * th + 1];
            const int i1 = std::min(n, i0 + T), j1 = std::min(n, j0 + T);
            std::fill(L1.begin(), L1.end(), 0.f); std::fill(L2.begin(), L2.end(), 0.f); std::fill(M1.begin(), M1.end(), -1); std::fill(M2.begin(), M2.end(), -1);
            for (int a = i0; a < i1; ++a) for (int i = 0; i < NK; ++i) { const int m = nn[(size_t)a * NK + i]; K.raise(row(a) + j0, row(m) + j0, row(a)[m], m, &L1[(size_t)(a - i0) * T], &M1[(size_t)(a - i0) * T]); }
            if (j0 != i0) for (int b = j0; b < j1; ++b) for (int i = 0; i < NK; ++i) { const int m = nn[(size_t)b * NK + i]; K.raise(row(b) + i0, row(m) + i0, row(b)[m], m, &L2[(size_t)(b - j0) * T], &M2[(size_t)(b - j0) * T]); }
            else { L2 = L1; M2 = M1; }
            open.clear();
            for (int a = i0; a < i1; ++a) {
                size_t e = a + 1 < n ? pairIdx(a, std::max(a + 1, j0)) : 0;
                for (int b = std::max(a + 1, j0); b < j1; ++b, ++e) {
                    const size_t p = (size_t)(a - i0) * T + (b - j0), q = (size_t)(b - j0) * T + (a - i0);
                    if (M1[p] < 0 && M2[q] < 0) { open.push_back({a, b, -1}); continue; }
                    low[e] = std::max(L1[p], L2[q]) * (1 - 4 * detail::EPS); info[e] = -2 - (L1[p] >= L2[q] ? M1[p] : M2[q]);
                }
            }
            opened[th] += (long long)open.size();
            for (int k = 0; k < nblk && !open.empty(); ++k) {   // is any point inside? block by block, to stay in cache
                const int c = k * W; size_t w = 0;
                for (const Open& o : open) {
                    const float* A = row(o.a); const float* B = row(o.b); const float x = A[o.b];
                    if (near[(size_t)o.a * nblk + k] + near[(size_t)o.b * nblk + k] >= x * u) { open[w++] = o; continue; }
                    int m = K.inside(A + c, B + c, x * s);
                    if (m >= 0) { const size_t e = pairIdx(o.a, o.b); info[e] = -2 - (c + m); low[e] = std::max(x, circle_low(A[c + m], B[c + m], x)); continue; }
                    Open r = o; if (r.doubt < 0 && (m = K.inside(A + c, B + c, x * u)) >= 0) r.doubt = c + m;
                    open[w++] = r;
                }
                open.resize(w);
            }
            for (const Open& o : open) {
                const int m = o.doubt >= 0 ? doubtful(o.a, o.b) : -1;
                if (m >= 0) { const size_t e = pairIdx(o.a, o.b); info[e] = -2 - m; low[e] = row(o.a)[o.b]; }
                else found[th].push_back({value_edge(o.a, o.b), o.a, o.b});
            }
        });
        for (int t = 0; t < crew.size(); ++t) { crit.insert(crit.end(), found[t].begin(), found[t].end()); st.open += opened[t]; }
        st.critical_edges = crit.size();
        std::sort(crit.begin(), crit.end(), [](const Crit& p, const Crit& q) { return p.f != q.f ? p.f < q.f : p.a != q.a ? p.a < q.a : p.b < q.b; });
        std::vector<int> uf(n); std::iota(uf.begin(), uf.end(), 0);
        auto find = [&](int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; };
        for (const Crit& e : crit) {
            const int p = find(e.a), q = find(e.b);
            if (p != q) { uf[p] = q; tree.push_back(e); continue; }          // normal form 0
            info[pairIdx(e.a, e.b)] = new_rec(e.a, e.b, {{(int32_t)gen.size(), 1}});
            gen.push_back(e);
        }
        st.generators = gen.size(); death.assign(gen.size(), INF); col.assign(gen.size(), {}); extraOf.assign(gen.size(), -1);
        acc.init(gen.size()); for (Scratch& s : S) { s.acc.init(gen.size()); s.aux.init(gen.size()); }
    }
    // lower bound for the squared diameter of the circle through a, b, m with m inside the ball of ab (x = |ab|^2)
    static float circle_low(float y, float z, float x) { const float t = (y - x) + z, e = x * detail::TERR, ab4 = 4 * y * z; return ab4 * x / (std::max(ab4 - t * t, 0.f) + ab4 * 4e-6f + 2 * (std::fabs(t) + e) * e) * (1 - 4 * detail::EPS); }
    // a point inside the ball of ab by the double-precision test that 'clearly obtuse' uses everywhere, or -1
    int doubtful(int a, int b) const {
        const float* A = row(a); const float* B = row(b); const float lim = A[b] * (1 + detail::EPS); const double x = dist(a, b);
        for (int c = 0; c < n; ++c) if (c != a && c != b && A[c] + B[c] < lim && dist(a, c) + dist(b, c) < x * (1 - 1e-10)) return c;
        return -1;
    }
    static uint32_t key(float f) { uint32_t u; std::memcpy(&u, &f, 4); return u >> 13; }           // steps of 2^-10 relative
    static float unkey(uint32_t k) { k <<= 13; float f; std::memcpy(&f, &k, 4); return f; }
    std::vector<size_t> bucket; uint32_t key0 = 0;              // stream[bucket[i] .. bucket[i + 1]) has key key0 + i
    void order() {                                              // counting sort of the edges to visit
        // beyond the squared diameter of a ball around some point that holds all others nothing is alive
        float all = INFINITY; for (int a = 0; a < n; ++a) all = std::min(all, detail::row_max_finite(row(a), a, n));
        all *= 4 * (1 + detail::EPS); float mn = INFINITY;
        for (const Crit& e : gen) low[pairIdx(e.a, e.b)] = row(e.a)[e.b];
        for (float& v : low) { if (v > all) v = 0; if (v > 0) mn = std::min(mn, v); }                // tree edges have low = 0
        if (mn == INFINITY) { bucket.assign(1, 0); return; }
        key0 = key(mn); std::vector<size_t> at((size_t)key(all) - key0 + 3, 0);
        for (float v : low) if (v > 0) at[key(v) - key0 + 1]++;
        for (size_t i = 1; i < at.size(); ++i) at[i] += at[i - 1];
        bucket = at; stream.resize(at.back());
        size_t e = 0; for (int a = 0; a + 1 < n; ++a) for (int b = a + 1; b < n; ++b, ++e) if (low[e] > 0) stream[at[key(low[e]) - key0]++] = (uint32_t)a * (uint32_t)n + (uint32_t)b;
        std::vector<float>().swap(low);
    }

    // ---------------------------------------------------------------- normal forms and reduction
    int32_t new_rec(int a, int b, const Col& c) {
        if (rec.size() >= (size_t)INT32_MAX) throw Unsupported("cech h1: too many records");
        Rec r{a, b, (int64_t)pool.size(), (int32_t)c.size(), 0}; pool.insert(pool.end(), c.begin(), c.end()); rec.push_back(r); st.records++;
        return (int32_t)rec.size() - 1;
    }
    void store(Rec& r, const Col& c) {
        if ((int)c.size() > r.len) { r.off = (int64_t)pool.size(); pool.insert(pool.end(), c.begin(), c.end()); }
        else std::copy(c.begin(), c.end(), pool.begin() + r.off);
        r.len = (int32_t)c.size();
    }
    // empty 'A' into 'out', eliminating every generator dead by time t
    void normalise(detail::Accumulator& A, double t, Col& out) const {
        out.clear();
        for (int32_t m; (m = A.top()) >= 0;) {
            const int32_t c = A.coef(m); A.remove(m);
            if (death[m] <= t) { for (const auto& e : col[m]) A.add(e.g, (int64_t)c * e.c); }
            else out.push_back({m, c});
        }
    }
    // a time from which the combination is zero (inf if one of its generators is alive)
    double zero_time(const detail::Term* e0, int32_t len, detail::Accumulator& aux) const {
        for (int32_t i = 0; i < len; ++i) if (death[e0[i].g] == INF) return INF;
        double t = 0; for (int32_t i = 0; i < len; ++i) aux.add(e0[i].g, e0[i].c);
        for (int32_t m; (m = aux.top()) >= 0;) {
            const int32_t c = aux.coef(m); aux.remove(m);
            if (t == INF) continue;
            if (death[m] == INF) { t = INF; continue; }
            t = std::max(t, death[m]); for (const auto& e : col[m]) aux.add(e.g, (int64_t)c * e.c);
        }
        return t;
    }
    double zero_time(const Rec& r) { return zero_time(&pool[r.off], r.len, S[0].aux); }
    // the record of the edge ab, resolved (ZERO, or a record id)
    std::vector<std::pair<int32_t, int32_t>> stk; Col tmp;
    int32_t resolve(int a, int b) {
        int32_t v = info[pairIdx(a, b)]; if (v >= ZERO) return v;
        stk.clear(); stk.push_back({a, b});
        while (!stk.empty()) {
            const auto [p, q] = stk.back(); int32_t& w = info[pairIdx(p, q)];
            if (w >= ZERO) { stk.pop_back(); continue; }
            const int m = -2 - w; const int32_t l = info[pairIdx(p, m)], r = info[pairIdx(m, q)];
            if (l < ZERO) { stk.push_back({p, m}); continue; }
            if (r < ZERO) { stk.push_back({m, q}); continue; }
            stk.pop_back();
            if (l == ZERO && r == ZERO) { w = ZERO; continue; }
            add_edge(p, m, 1); add_edge(m, q, 1);
            normalise(acc, (double)row(p)[q] * (1 - (double)detail::EPS), tmp);
            if (p > q) for (auto& e : tmp) e.c = -e.c;
            w = tmp.empty() ? ZERO : new_rec(std::min(p, q), std::max(p, q), tmp);
        }
        return info[pairIdx(a, b)];
    }
    void add_edge(int p, int q, int s) {                        // s * (the normal form of the edge from p to q), resolved
        const int32_t v = info[pairIdx(p, q)]; if (v == ZERO) return;
        if (p > q) s = -s;
        const Rec& r = rec[v]; for (int32_t i = 0; i < r.len; ++i) acc.add(pool[r.off + i].g, (int64_t)s * pool[r.off + i].c);
    }
    // the combination in 'acc' is zero from time t on. True if some generator got a new time of death.
    bool insert(double t) {
        bool changed = false; Col rest, old;
        for (int32_t m; (m = acc.top()) >= 0;) {
            int32_t c = acc.coef(m);
            if (death[m] <= t) { acc.remove(m); for (const auto& e : col[m]) acc.add(e.g, (int64_t)c * e.c); continue; }
            if (c == 1 || c == -1) {
                acc.remove(m); normalise(acc, t, rest); if (c == 1) for (auto& e : rest) e.c = -e.c;
                changed = true;
                if (death[m] == INF) { death[m] = t; col[m] = rest; return true; }
                st.swaps++; old.swap(col[m]); col[m] = rest;
                for (const auto& e : rest) acc.add(e.g, e.c);
                for (const auto& e : old) acc.add(e.g, -(int64_t)e.c);
                std::swap(t, death[m]); continue;
            }
            const int32_t x = extraOf[m];                       // a leading coefficient that is not a unit
            if (x >= 0 && extra[x].t <= t && c % extra[x].c[0].c == 0) { const int64_t k = c / extra[x].c[0].c; for (const auto& e : extra[x].c) acc.add(e.g, -k * e.c); continue; }
            Col whole; acc.remove(m); normalise(acc, t, rest); whole.push_back({m, c}); whole.insert(whole.end(), rest.begin(), rest.end());
            if (x >= 0 && extra[x].t > t && extra[x].c[0].c % c == 0) {
                Extra o = extra[x]; extra[x] = {t, whole}; const int64_t k = o.c[0].c / c;
                for (const auto& e : o.c) acc.add(e.g, e.c);
                for (const auto& e : whole) acc.add(e.g, -k * e.c);
                t = o.t; continue;
            }
            if (x < 0 || std::abs(extra[x].c[0].c) > std::abs(c)) extraOf[m] = (int32_t)extra.size();
            extra.push_back({t, whole}); return changed;
        }
        return changed;
    }

    // ---------------------------------------------------------------- the sweep
    struct Park { float key; int32_t r; bool operator<(const Park& o) const { return key > o.key; } };
    std::priority_queue<Park> parked;
    static constexpr double REACH = 4.0 / 3.0 * (1 + 1e-5);     // f(τ) <= 4/3 (longest edge)^2 for every triangle

    struct Cand { int32_t c; float g; double t; };
    struct Plan {
        int32_t r; double front;                                // the visit; front: the position of the sweep
        double limit = 0; float lb = 0, hi = 0;                 // triangles in [.., hi) are in 'cand' or known to be useless
        bool renewed = false, crowded = false; Col nf; std::vector<Cand> cand;
    };
    // What a visit has to look at, from the present state of the deaths; changes nothing but the scratch.
    void plan(Plan& p, Scratch& s) const {
        const Rec& R = rec[p.r]; const int a = R.a, b = R.b; const float x = row(a)[b]; s.st.visits++;
        const double known = std::max(R.lim, (double)x * (1 - (double)detail::EPS));
        p.cand.clear(); p.renewed = false; p.limit = std::max(p.front, (double)x) * REACH; p.lb = x; p.hi = 0;
        const detail::Term* nf = &pool[R.off]; int32_t len = R.len;
        if (!(len == 1 && death[nf[0].g] > known)) {            // else it is reduced already
            for (int32_t i = 0; i < len; ++i) s.acc.add(nf[i].g, nf[i].c);
            normalise(s.acc, known, p.nf); p.renewed = true; nf = p.nf.data(); len = (int32_t)p.nf.size();
            if (!len) return;
        }
        const double ub = zero_time(nf, len, s.aux); if (ub <= R.lim) return;
        const float top = (float)std::min(p.limit, ub) * (1 + detail::EPS);
        p.crowded = len != 1 || gen[nf[0].g].a != a || gen[nf[0].g].b != b;
        p.hi = top;
        const float* A = row(a); const float* B = row(b);
        if (p.crowded) {                                        // a better bound first: climb among near neighbours
            int m = -1; float best = 0;
            auto look = [&](int c) { if (A[c] + B[c] < x * (1 - detail::EPS)) { const float q = circle_low(A[c], B[c], x); if (q > best) { best = q; m = c; return true; } } return false; };
            for (int i = 0; i < NK; ++i) { look(nn[(size_t)a * NK + i]); look(nn[(size_t)b * NK + i]); }
            for (bool up = m >= 0; up && best <= top;) { const int32_t* N = &nn[(size_t)m * NK]; up = false; for (int i = 0; i < NK; ++i) up |= look(N[i]); }
            p.lb = std::max(p.lb, best); if (p.lb > top) { s.st.climbs++; return; }
        }
        scan(p, s, top, true);
    }
    // the candidates below 'top'; first: from the start (else only those from p.hi on, after a commit that left the edge alive)
    void scan(Plan& p, Scratch& s, float top, bool first) const {
        const Rec& R = rec[p.r]; const int a = R.a, b = R.b; const float x = row(a)[b]; const float* A = row(a); const float* B = row(b); float* G = s.g.data();
        const int nb = K.blocks(&near[(size_t)a * nblk], &near[(size_t)b * nblk], top, nblk, s.blocks.data()); float least = INFINITY;
        s.st.scans++;
        p.lb = std::max(p.lb, K.scan(A, B, x, s.blocks.data(), nb, G, p.crowded ? top : INFINITY, &least));
        // rows hold +inf at a and b themselves, which the scan sees as clearly obtuse
        if (p.lb > top || least > top) return;
        auto by_value = [G](int32_t u, int32_t v) { return G[u] < G[v] || (G[u] == G[v] && u < v); };
        // values of the candidates taken, all at once: what they need from memory is asked for ahead
        auto offer = [&](const int32_t* c, int k) {
            if (!k) return;
            double o[4]; K.exact2(PP(a), PP(a), PP(b), dp, o); const detail::DD ab{o[0], o[1]};
            if (k > 1) for (int i = 0; i < k; ++i) { __builtin_prefetch(&info[pairIdx(a, c[i])]); __builtin_prefetch(&info[pairIdx(b, c[i])]); }
            for (int i = 0; i < k; ++i) {
                if (seen(a, c[i], G[c[i]]) || seen(b, c[i], G[c[i]])) { s.st.seen_skips++; continue; }
                p.cand.push_back({c[i], G[c[i]], value_triangle(a, b, c[i], ab)});
            }
        };
        float lo = first ? std::max((float)R.lim, p.lb) * (1 - 4 * detail::EPS) : p.hi;
        if (first) {
            s.ntreated = 0;
            if (!p.crowded && least >= lo) {                    // the least triangles; usually they kill the edge
                const float hi = least * (1 + 4 * detail::EPS);
                const int k = K.select(G, least, hi, s.blocks.data(), nb, s.sel.data()); s.st.candidates += k;
                if (k > 1) std::sort(s.sel.begin(), s.sel.begin() + k, by_value);
                offer(s.sel.data(), k); for (int i = 0; i < k && s.ntreated < 8; ++i) s.treated[s.ntreated++] = s.sel[i];
                lo = hi;
                // certain to end it when ab is the longest side: leave the rest until it is needed
                const int c = s.sel[0]; if (A[c] < x && B[c] < x) { p.hi = hi; return; }
            }
        }
        p.hi = top; if (lo >= top) return;
        int k = K.select(G, lo, top, s.blocks.data(), nb, s.sel.data()); s.st.candidates += k;
        // increasing value; a point r taken removes every candidate c with abc the largest face of abcr
        std::sort(s.sel.begin(), s.sel.begin() + k, by_value);
        for (int i = 0; i < k; ++i) { const int c = s.sel[i]; s.cy[i] = A[c]; s.cz[i] = B[c]; s.cg[i] = G[c]; s.alive[i] = 1; }
        // 'from' on, the candidates still alive are moved up as the distances to r are fetched
        auto remove = [&](int r, float gr, int from) {
            const float* W = row(r); int w = from;
            for (int i = from; i < k; ++i) { const int32_t c = s.sel[i]; const int32_t al = s.alive[i]; s.sel[w] = c; s.cy[w] = s.cy[i]; s.cz[w] = s.cz[i]; s.cg[w] = s.cg[i]; s.cw[w] = W[c]; w += al; }
            s.st.link_skips += k - w; k = w; for (int i = from; i < k; ++i) s.alive[i] = 1;
            const int f = from / 16 * 16; for (int i = f; i < from; ++i) s.cw[i] = INFINITY;
            K.link(&s.cy[f], &s.cz[f], &s.cg[f], &s.cw[f], A[r], B[r], gr, k - f, &s.alive[f]);
        };
        if (first) for (int i = 0; i < s.ntreated && k > 0; ++i) remove(s.treated[i], G[s.treated[i]], 0);
        int passes = 0, taken = 0;
        for (int i = 0; i < k; ++i) {
            if (!s.alive[i]) { s.st.link_skips++; continue; }
            const int c = s.sel[i]; if (i + 1 < k && passes < 24) { remove(c, G[c], i + 1); ++passes; }
            s.sel[taken++] = c;
        }
        offer(s.sel.data(), taken);
    }
    // carry the visit out
    void commit(Plan& p) {
        const int32_t ri = p.r; const int a = rec[ri].a, b = rec[ri].b; const double lim = rec[ri].lim;
        if (p.renewed) store(rec[ri], p.nf);
        if (!rec[ri].len) { rec[ri].lim = INF; return; }
        double ub = zero_time(rec[ri]);
        if (ub <= lim) { rec[ri].lim = INF; return; }
        bool stop = false;
        auto treat = [&]() {
            for (const Cand& q : p.cand) {
                // in increasing value: the first candidate that comes too late for the edge ends the list
                if (q.g >= ub * (1 + (double)detail::EPS)) { stop = true; return; }
                if (seen(a, q.c, q.g) || seen(b, q.c, q.g)) { st.seen_skips++; continue; }
                if (q.t >= ub) continue;
                resolve(a, q.c); resolve(b, q.c); st.reduced++;
                add_edge(a, b, 1); add_edge(b, q.c, 1); add_edge(q.c, a, 1);
                if (insert(q.t)) ub = zero_time(rec[ri]); else st.zero++;
            }
        };
        treat();
        const float top = (float)std::min(p.limit, ub) * (1 + detail::EPS);
        if (!stop && p.hi > 0 && p.hi < top && p.lb <= top) { UseArena ua(S[0]); p.cand.clear(); scan(p, S[0], top, false); treat(); }
        if (ub <= p.limit) { rec[ri].lim = ub; return; }
        rec[ri].lim = std::max(p.limit, (double)p.lb * (1 - 2 * (double)detail::EPS)); st.parked++;
        if (ub > rec[ri].lim) parked.push({(float)rec[ri].lim, ri});
    }
    // visits waiting to be planned together. A parked edge comes back no earlier than 4/3 of the position of its
    // visit, so a batch that spans less than that never holds an edge twice.
    std::vector<Plan> batch; size_t waiting = 0;
    void enqueue(int32_t r, double front) {
        if (waiting && (waiting == batch.size() || front > batch[0].front * 1.3)) flush();
        batch[waiting].r = r; batch[waiting].front = front; ++waiting;
    }
    void flush() {
        crew.each(waiting, 8, [&](size_t i, int th) { UseArena ua(S[th]); plan(batch[i], S[th]); });
        for (size_t i = 0; i < waiting; ++i) commit(batch[i]);
        waiting = 0;
    }
    bool seen(int p, int q, float gc) const { const int32_t v = info[pairIdx(p, q)]; return v >= 0 && gc * (1 + 2 * (double)detail::EPS) < rec[v].lim && rec[v].lim != INF; }

    // A crowded edge is a combination of generators no longer than itself. If all of those are dead at the value where
    // it is due, its normal form is 0 there and it needs no visit. 'last' is the running maximum of the deaths in
    // order of birth, refreshed now and then: deaths only move down, so an old one is safe.
    std::vector<double> last; std::vector<int32_t> upto;          // upto[k]: generators at most as long as an edge with key key0 + k
    size_t done = 0;                                             // the first 'done' generators are dead at the position of the sweep
    void refresh(double x) {
        while (done < gen.size() && last[done + 1] <= x) ++done;
        double m = last[done]; for (size_t i = done; i < gen.size(); ++i) { m = std::max(m, death[i]); last[i + 1] = m; }
    }
    bool settled(float len, double x) const {
        const uint32_t k = key(len); if (k < key0) return last[upto[0]] <= x;
        return last[upto[std::min<size_t>(k - key0, upto.size() - 1)]] <= x;
    }
    void sweep() {
        for (Scratch& s : S) {
            s.g.assign(stride, 0); s.sel.assign(stride, 0); s.blocks.assign(nblk + 1, 0); s.alive.assign(stride + 64, 0);
            for (auto* p : {&s.cy, &s.cz, &s.cg, &s.cw}) p->assign(stride + 64, 0);
        }
        batch.resize(crew.size() == 1 ? 1 : 128 * (size_t)crew.size());
        last.assign(gen.size() + 1, INF); last[0] = 0; refresh(0); upto.assign(std::max<size_t>(1, bucket.size()), 0);
        for (size_t k = 0, i = 0; k < upto.size(); ++k) { const double hi = unkey(key0 + (uint32_t)k + 1) * (1 + 4 * (double)detail::EPS); while (i < gen.size() && gen[i].f <= hi) ++i; upto[k] = (int32_t)i; }
        double fresh = 0;
        for (size_t k = 0; k + 1 < bucket.size(); ++k) {
            const double x = unkey(key0 + (uint32_t)k);          // keys in [x, next)
            while (!parked.empty() && parked.top().key <= x) { const Park p = parked.top(); parked.pop(); enqueue(p.r, std::max(x, (double)p.key)); }
            if (bucket[k] == bucket[k + 1]) continue;
            if (x > fresh * 1.01) { flush(); refresh(x); fresh = x; if (last.back() <= x) break; }          // everything is dead
            for (size_t i = bucket[k]; i < bucket[k + 1]; ++i) {
                const uint32_t pq = stream[i]; const int a = (int)(pq / (uint32_t)n), b = (int)(pq % (uint32_t)n);
                const int32_t v = info[pairIdx(a, b)];
                if (v == ZERO || (v < ZERO && settled(row(a)[b], x))) continue;
                const int32_t r = resolve(a, b);
                if (r != ZERO) { rec[r].lim = x; enqueue(r, x); }       // no critical triangle on it below x
            }
        }
        for (;;) {
            if (parked.empty()) flush();
            if (parked.empty()) break;
            const Park p = parked.top(); if (waiting && p.key > batch[0].front * 1.3) { flush(); continue; }
            parked.pop(); enqueue(p.r, p.key);
        }
        for (Scratch& s : S) { st.visits += s.st.visits; st.scans += s.st.scans; st.climbs += s.st.climbs; st.candidates += s.st.candidates; st.link_skips += s.st.link_skips; st.seen_skips += s.st.seen_skips; }
    }

    // ---------------------------------------------------------------- representative cycles
public:
    // The complex built by assemble(), read in the 1-skeleton: the edge cells are the tree edges, then one cycle per
    // generator. The generator [a, b] is closed up by the tree path from b to a.
    struct Loops : cycles::ExpanderOf<Loops> {
        std::vector<int32_t> index;                                 // input index of a point
        std::vector<Crit> tree, gen; std::vector<Col> col;          // col: empty when there are extra relations
        std::vector<int32_t> up, depth;                             // the rooted spanning tree
        template <class A> void apply(int k, const Terms<A>& z, A& ar, cycles::Simplices<A>& out) {
            typedef typename A::T T;
            if (k == 0) { for (const auto& e : z) { out.v.push_back(index[e.first]); out.c.push_back(e.second); } return; }
            const int32_t base = (int32_t)(index.size() + tree.size());
            std::unordered_map<int32_t, T> path, gens; std::vector<int32_t> seq, pseq;    // coefficient of the edge from v to up[v]; of a generator
            auto add = [&ar](std::unordered_map<int32_t, T>& M, std::vector<int32_t>& order, int32_t i, const T& c, int64_t s) { const auto r = M.try_emplace(i); if (r.second) order.push_back(i); ar.axpy(r.first->second, c, s); };
            for (const auto& e : z) {
                const int32_t i = e.first - base; if (i < 0) throw std::logic_error("cycles: a tree edge in a cycle");
                add(gens, seq, i, e.second, 1);
                if (!col.empty()) for (const auto& t : col[i]) add(gens, seq, t.g, e.second, -(int64_t)t.c);
            }
            for (int32_t i : seq) {
                const T c = gens[i]; if (A::zero(c)) continue;
                int32_t a = gen[i].a, b = gen[i].b; out.v.push_back(index[a]); out.v.push_back(index[b]); out.c.push_back(c);
                while (a != b) { if (depth[a] >= depth[b]) { add(path, pseq, a, c, -1); a = up[a]; } else { add(path, pseq, b, c, 1); b = up[b]; } }
            }
            for (int32_t v : pseq) { const T& c = path[v]; if (!A::zero(c)) { out.v.push_back(index[v]); out.v.push_back(index[up[v]]); out.c.push_back(c); } }
        }
    };
    std::shared_ptr<cycles::Expander> expander(const std::vector<double>& pts) const {
        auto L = std::make_shared<Loops>(); L->index = cycles::input_index(X.data(), (size_t)n, pts, d); L->tree = tree; L->gen = gen; if (extra.empty()) L->col = col;
        std::vector<std::vector<int32_t>> adj(n); for (const Crit& e : tree) { adj[e.a].push_back(e.b); adj[e.b].push_back(e.a); }
        L->up.assign(n, -1); L->depth.assign(n, 0); std::vector<int32_t> q; if (n) q.push_back(0);
        for (size_t h = 0; h < q.size(); ++h) for (int32_t w : adj[q[h]]) if (w != L->up[q[h]]) { L->up[w] = q[h]; L->depth[w] = L->depth[q[h]] + 1; q.push_back(w); }
        return L;
    }
private:

    // ---------------------------------------------------------------- output
    // Points; tree edges with their boundaries; generators as cycles. With no extra relation the generators
    // g - Σ col[g] are also a filtered basis of the cycles, and each relation kills exactly one of them.
    template <class Val> FilteredComplex assemble(Val value) {
        FilteredComplex C;
        for (int i = 0; i < n; ++i) C.add_cell(0, 0.0, {});
        for (const Crit& e : tree) C.add_cell(1, value(e.f / unit / 4), {{e.a, -1}, {e.b, 1}});
        const int32_t base = (int32_t)C.size();
        for (const Crit& e : gen) C.add_cell(1, value(e.f / unit / 4), {});
        std::vector<std::pair<int32_t, int64_t>> bd;
        for (size_t i = 0; i < gen.size(); ++i) if (death[i] < INF) {
            bd.clear(); bd.push_back({base + (int32_t)i, 1});
            if (!extra.empty()) for (const auto& e : col[i]) bd.push_back({base + e.g, -(int64_t)e.c});
            C.add_cell(2, value(death[i] / unit / 4), bd); st.relations++;
        }
        for (const Extra& x : extra) { bd.clear(); for (const auto& e : x.c) bd.push_back({base + e.g, e.c}); C.add_cell(2, value(x.t / unit / 4), bd); }
        st.extra = extra.size();
        return C;
    }
};

}  // namespace cech_h1
}  // namespace perseus
