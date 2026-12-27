// cech3.hpp -- the Čech filtration of a point cloud in R^3, as its Morse complex over Z.
//
// In R^3 the Čech, Delaunay–Čech and alpha filtrations have the same barcode (Bauer–Edelsbrunner). The
// Čech radius function is a generalised discrete Morse function: the simplices sharing a minimum
// enclosing ball B form an interval [support, support ∪ interior points]. A simplex is critical iff its
// interval is a singleton, i.e. iff B has no point of X in its interior ("uncrowded", Bjerkevik–Giunti–
// Schenfisch–Scolamiero); critical simplices are Delaunay simplices. This builder
//
//   1. triangulates X (incremental Delaunay: Bowyer–Watson with a symbolic infinite vertex, BRIO/Morton
//      insertion order, a visibility walk, floating-point filters with exact expansion fallbacks),
//   2. reads off the critical edges, triangles and tetrahedra by local tests against the Delaunay star,
//   3. orders them by their exact squared radii (rational numbers; ties are found exactly),
//   4. computes the Morse boundary over Z of every critical cell by following the gradient: a crowded
//      simplex σ whose ball B has canonical interior point m is the lower half of the pair (σ, σ ∪ m), so
//      π(σ) = -[σ∪m : σ] Σ_{ρ ≠ σ} [σ∪m : ρ] π(ρ); if m ∈ σ it is the upper half and π(σ) = 0,
//
// and returns the Morse complex as a FilteredComplex. It is filtered chain homotopy equivalent over Z to
// the Čech filtration (Forman; Mischaikow–Nanda), so every Perseus backend -- Q with certified bad primes,
// F_p, integral homology, torsion -- applies to it unchanged. No filtered complex of non-critical simplices
// is ever formed, and only cells up to dimension maxdim + 1 are touched.
//
// General position is not assumed. Every combinatorial decision (Delaunay conflicts, crowdedness,
// obtuseness, criticality) is made by one family of exact predicates under a single symbolic perturbation:
// infinitesimal power weights ranked by the lexicographic order of the points (the perturbation CGAL uses
// for Delaunay triangulations), so the triangulation and the radius function see the same generic point
// set. Exact duplicates are removed; inputs of affine dimension < 3 are padded with far-away points whose
// cells come after every real cell and are discarded.
#pragma once
#include "complex.hpp"
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <random>
#include <memory>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <unordered_map>
#include <map>
#include <stdexcept>
#include <string>
#include <chrono>

namespace perseus {
namespace cech3 {

// The filtration value reported for a ball: r, r^2 (GUDHI's alpha convention) or 2r. 'unit': the coordinates were divided by it.
struct Scale {
    int kind = 0; double unit = 1;
    static const Scale Radius, Squared, Diameter;
    bool operator==(const Scale& o) const { return kind == o.kind; }
    double value(double r2) const { return kind == 1 ? r2 * unit * unit : kind == 0 ? std::sqrt(r2) * unit : 2 * std::sqrt(r2) * unit; }
};
inline const Scale Scale::Radius{0, 1}, Scale::Squared{1, 1}, Scale::Diameter{2, 1};

// Divides the coordinates by a power of two, exactly, so that the extent of the points is about 1, and records the factor in
// 'scale': the engines work with products of many coordinates (the vectorised ones in single precision), which would overflow or
// underflow otherwise. For the same reason coordinates are rounded to multiples of about 2^-128 of the extent, which leaves every
// coordinate above 2^-75 of it as it is and moves a radius by less than 1e-37 of it.
inline void normalise(std::vector<double>& x, int d, Scale& scale) {
    double ext = 0; const size_t D = (size_t)std::max(1, d);
    for (size_t c = 0; c < D && c < x.size(); ++c) {
        double lo = x[c], hi = x[c]; for (size_t i = c; i < x.size(); i += D) { if (!std::isfinite(x[i])) return; lo = std::min(lo, x[i]); hi = std::max(hi, x[i]); }
        ext = std::max(ext, hi / 2 - lo / 2);
        if (lo == hi) for (size_t i = c; i < x.size(); i += D) x[i] = 0;        // an exact translation
    }
    if (!(ext > 0)) return;
    int e; std::frexp(ext, &e);
    if (scale == Scale::Squared && (e > 505 || e < -480)) throw std::invalid_argument("cech: squared radii are out of the range of doubles here; ask for radii");
    if (e >= -4 && e <= 4) e = 0;
    if (e) { for (double& v : x) v = std::ldexp(v, -e); scale.unit *= std::ldexp(1.0, e); }
    for (double& v : x) if (std::fabs(v) < 0x1p-75 && v != 0) v = std::ldexp(std::nearbyint(std::ldexp(v, 128)), -128);
}

struct Stats {
    size_t input_points = 0, duplicates = 0, apex_points = 0;
    int affine_dim = 3;
    bool integral = false;                           // dyadic input: exact predicates in hardware arithmetic
    size_t delaunay_tets = 0;
    size_t critical[4] = {0, 0, 0, 0};               // critical vertices, edges, triangles, tetrahedra (real ones)
    long long exact_fallbacks = 0, symbolic_decisions = 0, rewrites = 0;
    double t_triangulate = 0, t_extract = 0, t_order = 0, t_morse = 0;
};

namespace detail {

// ---------------------------------------------------------------- exact arithmetic (Shewchuk expansions)
inline void two_sum(double a, double b, double& x, double& y) { x = a + b; double bv = x - a; double av = x - bv; y = (a - av) + (b - bv); }
inline void fast_two_sum(double a, double b, double& x, double& y) { x = a + b; double bv = x - a; y = b - bv; }
#if defined(FP_FAST_FMA) || defined(__FMA__) || defined(__ARM_FEATURE_FMA)
inline void two_prod(double a, double b, double& x, double& y) { x = a * b; y = std::fma(a, b, -x); }
#else
inline void split(double a, double& hi, double& lo) { const double c = 134217729.0 * a; const double ab = c - a; hi = c - ab; lo = a - hi; }
inline void two_prod(double a, double b, double& x, double& y) {
    x = a * b; double ah, al, bh, bl; split(a, ah, al); split(b, bh, bl);
    double e1 = x - (ah * bh), e2 = e1 - (al * bh), e3 = e2 - (ah * bl); y = (al * bl) - e3;
}
#endif

// Stack-discipline arena: expansions live in fixed chunks; every top-level exact predicate opens a Scope
// that releases its temporaries on return. One arena per builder (thread-local pointer).
struct Arena {
    std::vector<std::unique_ptr<double[]>> chunks; std::vector<size_t> cap; size_t ci = 0, off = 0;
    void add_chunk(size_t m) { chunks.emplace_back(new double[m]); cap.push_back(m); }
    double* alloc(size_t m) {
        if (chunks.empty()) add_chunk(std::max<size_t>(1 << 18, m));
        if (off + m > cap[ci]) {
            ci++; off = 0;
            if (ci == chunks.size()) add_chunk(std::max<size_t>(1 << 18, m));
            else if (cap[ci] < m) { chunks[ci].reset(new double[m]); cap[ci] = m; }
        }
        double* p = chunks[ci].get() + off; off += m; return p;
    }
};
inline Arena*& arena() { static thread_local Arena* a = nullptr; return a; }
struct Scope { size_t ci, off; Scope() : ci(arena()->ci), off(arena()->off) {} ~Scope() { arena()->ci = ci; arena()->off = off; } };

struct Exp { double* p = nullptr; int n = 0; };     // nonoverlapping, increasing magnitude, zero-eliminated
inline Exp new_exp(int cap) { Exp e; e.p = arena()->alloc((size_t)cap + 1); e.p[cap] = 0; return e; }   // +1: merges read one past the end
inline Exp const_exp(double v) { Exp e = new_exp(1); e.p[0] = v; e.n = 1; return e; }
inline int linear_sum(int elen, const double* e, int flen, const double* f, double* h) {
    double Q, q, hh, Qnew, R, enow = e[0], fnow = f[0], g0; int ei = 0, fi = 0, hi = 0;
    if ((fnow > enow) == (fnow > -enow)) { g0 = enow; enow = e[++ei]; } else { g0 = fnow; fnow = f[++fi]; }
    if ((ei < elen) && ((fi >= flen) || ((fnow > enow) == (fnow > -enow)))) { fast_two_sum(enow, g0, Qnew, q); enow = e[++ei]; }
    else { fast_two_sum(fnow, g0, Qnew, q); fnow = f[++fi]; }
    Q = Qnew;
    for (int count = 2; count < elen + flen; count++) {
        if ((ei < elen) && ((fi >= flen) || ((fnow > enow) == (fnow > -enow)))) { fast_two_sum(enow, q, R, hh); enow = e[++ei]; }
        else { fast_two_sum(fnow, q, R, hh); fnow = f[++fi]; }
        two_sum(Q, R, Qnew, q); Q = Qnew; if (hh != 0) h[hi++] = hh;
    }
    if (q != 0) h[hi++] = q;
    if ((Q != 0.0) || (hi == 0)) h[hi++] = Q;
    return hi;
}
inline int scale_expansion(int elen, const double* e, double b, double* h) {
    double Q, sum, hh, p1, p0; int hi = 0;
    two_prod(e[0], b, Q, hh); if (hh != 0) h[hi++] = hh;
    for (int i = 1; i < elen; i++) {
        two_prod(e[i], b, p1, p0); two_sum(Q, p0, sum, hh); if (hh != 0) h[hi++] = hh;
        fast_two_sum(p1, sum, Q, hh); if (hh != 0) h[hi++] = hh;
    }
    if ((Q != 0.0) || (hi == 0)) h[hi++] = Q;
    return hi;
}
inline Exp esum(const Exp& e, const Exp& f) { Exp h = new_exp(e.n + f.n); h.n = linear_sum(e.n, e.p, f.n, f.p, h.p); return h; }
inline Exp escale(const Exp& e, double b) { Exp h = new_exp(2 * e.n); h.n = scale_expansion(e.n, e.p, b, h.p); return h; }
inline Exp eneg(const Exp& e) { Exp h = new_exp(e.n); for (int i = 0; i < e.n; i++) h.p[i] = -e.p[i]; h.n = e.n; return h; }
inline Exp emul(const Exp& e, const Exp& f) {
    const Exp& a = e.n >= f.n ? e : f; const Exp& b = e.n >= f.n ? f : e;
    Exp acc = escale(a, b.p[0]); for (int j = 1; j < b.n; j++) acc = esum(acc, escale(a, b.p[j])); return acc;
}
inline int esign(const Exp& e) { for (int i = e.n; i-- > 0;) if (e.p[i] != 0) return e.p[i] > 0 ? 1 : -1; return 0; }
inline Exp ediff(double a, double b) {
    double x, y; two_sum(a, -b, x, y); Exp e = new_exp(2);
    if (y != 0) { e.p[0] = y; e.p[1] = x; e.n = 2; } else { e.p[0] = x; e.n = 1; }
    return e;
}

// numbers for the predicate templates: FD = double with a magnitude bound; EX = exact expansion
struct FD { double v, m; };
inline FD operator+(FD a, FD b) { return {a.v + b.v, a.m + b.m}; }
inline FD operator-(FD a, FD b) { return {a.v - b.v, a.m + b.m}; }
inline FD operator*(FD a, FD b) { return {a.v * b.v, a.m * b.m}; }
struct EX { Exp e; };
inline EX operator+(const EX& a, const EX& b) { return {esum(a.e, b.e)}; }
inline EX operator-(const EX& a, const EX& b) { return {esum(a.e, eneg(b.e))}; }
inline EX operator*(const EX& a, const EX& b) { return {emul(a.e, b.e)}; }
template <class N> N mkd(double a, double b);
template <> inline FD mkd<FD>(double a, double b) { double d = a - b; return {d, std::fabs(d)}; }
template <> inline EX mkd<EX>(double a, double b) { return {ediff(a, b)}; }
template <class N> N one();
template <> inline FD one<FD>() { return {1, 1}; }
template <> inline EX one<EX>() { return {const_exp(1.0)}; }
template <class N> N zero();
template <> inline FD zero<FD>() { return {0, 0}; }
template <> inline EX zero<EX>() { return {const_exp(0.0)}; }
inline int sgn_n(const FD& a) { return a.v > 0 ? 1 : (a.v < 0 ? -1 : 0); }
inline int sgn_n(const EX& a) { return esign(a.e); }

struct P3 { double x, y, z; };
inline P3 sub(const P3& a, const P3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline double dot(const P3& a, const P3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline P3 cross(const P3& a, const P3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

// Ortho-ball of a simplex σ = (v_0..v_k) in its affine hull, with the Gram matrix G of u_j = v_j - v_0 and
// its adjugate. For a point x, F = det(G) (π_x(c) - π_σ(c)), c the ortho-centre, is affine in the weights:
// F = F0 + Σ a_i δ_i; F < 0 iff x is strictly inside the (perturbed) ball.
template <class N> struct Orth {
    int k; int v[4]; N u[3][3], G[3][3], adj[3][3], det;
    void build(const P3* X, const int* vs, int kk) {
        k = kk; for (int i = 0; i <= k; i++) v[i] = vs[i];
        const P3& A = X[v[0]];
        for (int j = 0; j < k; j++) { const P3& B = X[v[j + 1]]; u[j][0] = mkd<N>(B.x, A.x); u[j][1] = mkd<N>(B.y, A.y); u[j][2] = mkd<N>(B.z, A.z); }
        for (int j = 0; j < k; j++) for (int l = 0; l < k; l++) G[j][l] = u[j][0] * u[l][0] + u[j][1] * u[l][1] + u[j][2] * u[l][2];
        if (k == 1) { adj[0][0] = one<N>(); det = G[0][0]; }
        else if (k == 2) { adj[0][0] = G[1][1]; adj[1][1] = G[0][0]; adj[0][1] = zero<N>() - G[0][1]; adj[1][0] = zero<N>() - G[1][0]; det = G[0][0] * G[1][1] - G[0][1] * G[1][0]; }
        else {
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
                int r0 = (i == 0) ? 1 : 0, r1 = (i == 2) ? 1 : 2, c0 = (j == 0) ? 1 : 0, c1 = (j == 2) ? 1 : 2;
                N m = G[r0][c0] * G[r1][c1] - G[r0][c1] * G[r1][c0]; adj[j][i] = ((i + j) & 1) ? zero<N>() - m : m;
            }
            det = G[0][0] * adj[0][0] + G[0][1] * adj[1][0] + G[0][2] * adj[2][0];
        }
    }
    N F0(const P3* X, int x, N* g) const {
        const P3& A = X[v[0]]; const P3& Y = X[x];
        N y[3] = {mkd<N>(Y.x, A.x), mkd<N>(Y.y, A.y), mkd<N>(Y.z, A.z)};
        N yy = y[0] * y[0] + y[1] * y[1] + y[2] * y[2];
        for (int l = 0; l < k; l++) g[l] = u[l][0] * y[0] + u[l][1] * y[1] + u[l][2] * y[2];
        N t = zero<N>(); for (int j = 0; j < k; j++) for (int l = 0; l < k; l++) t = t + g[j] * adj[j][l] * G[l][l];
        return det * yy - t;
    }
};

struct Tet { int v[4]; int nb[4]; };
struct Edge { int p, q; double g; };
struct Tri { int p, q, r; double g; };
struct Tet4 { int v[4]; double g; };
struct Qv { Exp num, den; bool iok = false; __int128 inum = 0, iden = 0; };   // exact squared radius num/den, den > 0
struct Span { int off, len; };                       // chain in the arena; len < 0: the single critical cell 'off'

} // namespace detail

class Builder {
    using P3 = detail::P3; using FD = detail::FD; using EX = detail::EX; using Exp = detail::Exp;
    using Tet = detail::Tet; using Qv = detail::Qv; using Span = detail::Span;
    static constexpr double EXACT_LIM = 9007199254740992.0;   // 2^53

public:
    Stats st;

    FilteredComplex run(const std::vector<double>& xyz, int maxdim, Scale scale) {
        if (xyz.size() % 3) throw std::invalid_argument("cech: points must have 3 coordinates");
        for (double v : xyz) if (!std::isfinite(v)) throw std::invalid_argument("cech: non-finite coordinate");
        maxdim = std::max(0, std::min(maxdim, 2));
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_;
        struct Restore { detail::Arena* a; ~Restore() { detail::arena() = a; } } restore{saved};
        n = (int)(xyz.size() / 3); st.input_points = (size_t)n;
        if (n == 0) return FilteredComplex();
        X.resize(n); for (int i = 0; i < n; ++i) X[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
        prepare_points();
        auto T0 = clock();
        triangulate();
        auto T1 = clock(); st.t_triangulate = secs(T0, T1);
        extract(maxdim);
        auto T2 = clock(); st.t_extract = secs(T1, T2);
        order_exactly(maxdim);
        auto T3 = clock(); st.t_order = secs(T2, T3);
        FilteredComplex C = assemble(maxdim, scale);
        st.t_morse = secs(T3, clock());
        return C;
    }

private:
    // ---------------------------------------------------------------- state
    detail::Arena arena_;
    int n = 0, INF = 0, nReal = 0;
    std::vector<P3> X;
    bool INTEGRAL = false; int SCALE_S = 0; int INSIDE_SIGN = 1;
    std::vector<int> rankOf; std::vector<uint32_t> pri;
    std::vector<Tet> tets; std::vector<int> freeList; std::vector<unsigned> stamp; unsigned curStamp = 0; int lastTet = 0;
    uint64_t rng_ = 0x9E3779B97F4A7C15ull;
    std::vector<int> nbStart, nbList; std::vector<unsigned> vmark; unsigned vstamp = 0; std::vector<int> bfsq;
    std::vector<detail::Edge> E; std::vector<detail::Tri> T; std::vector<detail::Tet4> TT;
    std::unordered_map<uint64_t, int> critE, critT, canonMemo;
    std::unordered_map<uint64_t, Span> memoE, memoT;
    std::vector<int32_t> chainId; std::vector<int64_t> chainCf;
    std::vector<std::pair<int32_t, int64_t>> acc_, tmp_;

    typedef std::chrono::steady_clock::time_point TP;
    static TP clock() { return std::chrono::steady_clock::now(); }
    static double secs(TP a, TP b) { return std::chrono::duration<double>(b - a).count(); }
    uint32_t rnd() { rng_ ^= rng_ << 13; rng_ ^= rng_ >> 7; rng_ ^= rng_ << 17; return (uint32_t)rng_; }

    // ---------------------------------------------------------------- exact predicates
    int orient_exact(const P3& a, const P3& b, const P3& c, const P3& d) {
        using namespace detail; Scope s; st.exact_fallbacks++;
        Exp u[3] = {ediff(b.x, a.x), ediff(b.y, a.y), ediff(b.z, a.z)}, v[3] = {ediff(c.x, a.x), ediff(c.y, a.y), ediff(c.z, a.z)}, w[3] = {ediff(d.x, a.x), ediff(d.y, a.y), ediff(d.z, a.z)};
        return esign(det3(u, v, w));
    }
    static detail::Exp det3(const Exp u[3], const Exp v[3], const Exp w[3]) {
        using namespace detail;
        Exp c0 = esum(emul(v[1], w[2]), eneg(emul(v[2], w[1])));
        Exp c1 = esum(emul(v[2], w[0]), eneg(emul(v[0], w[2])));
        Exp c2 = esum(emul(v[0], w[1]), eneg(emul(v[1], w[0])));
        return esum(esum(emul(u[0], c0), emul(u[1], c1)), emul(u[2], c2));
    }
    int insphere_exact(const P3* pts[4], const P3& e) {
        using namespace detail; Scope s; st.exact_fallbacks++;
        Exp r[4][3], L[4];
        for (int i = 0; i < 4; i++) {
            r[i][0] = ediff(pts[i]->x, e.x); r[i][1] = ediff(pts[i]->y, e.y); r[i][2] = ediff(pts[i]->z, e.z);
            L[i] = esum(esum(emul(r[i][0], r[i][0]), emul(r[i][1], r[i][1])), emul(r[i][2], r[i][2]));
        }
        Exp M0 = det3(r[1], r[2], r[3]), M1 = det3(r[0], r[2], r[3]), M2 = det3(r[0], r[1], r[3]), M3 = det3(r[0], r[1], r[2]);
        return esign(esum(esum(eneg(emul(L[0], M0)), emul(L[1], M1)), esum(eneg(emul(L[2], M2)), emul(L[3], M3))));
    }
    // orient(a,b,c,d) = sign det[b-a, c-a, d-a]
    int orient(const P3& a, const P3& b, const P3& c, const P3& d) {
        const double ux = b.x - a.x, uy = b.y - a.y, uz = b.z - a.z, vx = c.x - a.x, vy = c.y - a.y, vz = c.z - a.z, wx = d.x - a.x, wy = d.y - a.y, wz = d.z - a.z;
        const double m0 = vy * wz, m1 = vz * wy, m2 = vz * wx, m3 = vx * wz, m4 = vx * wy, m5 = vy * wx;
        const double det = ux * (m0 - m1) + uy * (m2 - m3) + uz * (m4 - m5);
        const double perm = std::fabs(ux) * (std::fabs(m0) + std::fabs(m1)) + std::fabs(uy) * (std::fabs(m2) + std::fabs(m3)) + std::fabs(uz) * (std::fabs(m4) + std::fabs(m5));
        const double err = 1e-14 * perm;
        if (det > err) return 1;
        if (det < -err) return -1;
        if (INTEGRAL && perm < EXACT_LIM) return det > 0 ? 1 : (det < 0 ? -1 : 0);   // integers: the evaluation was exact
        return orient_exact(a, b, c, d);
    }
    static double d3(double ux, double uy, double uz, double vx, double vy, double vz, double wx, double wy, double wz, double& perm) {
        const double m0 = vy * wz, m1 = vz * wy, m2 = vz * wx, m3 = vx * wz, m4 = vx * wy, m5 = vy * wx;
        perm = std::fabs(ux) * (std::fabs(m0) + std::fabs(m1)) + std::fabs(uy) * (std::fabs(m2) + std::fabs(m3)) + std::fabs(uz) * (std::fabs(m4) + std::fabs(m5));
        return ux * (m0 - m1) + uy * (m2 - m3) + uz * (m4 - m5);
    }
    int insphere_raw(const P3* pts[4], const P3& e) {
        double r[4][3], L[4];
        for (int i = 0; i < 4; i++) { r[i][0] = pts[i]->x - e.x; r[i][1] = pts[i]->y - e.y; r[i][2] = pts[i]->z - e.z; L[i] = r[i][0] * r[i][0] + r[i][1] * r[i][1] + r[i][2] * r[i][2]; }
        double p0, p1, p2, p3;
        const double M0 = d3(r[1][0], r[1][1], r[1][2], r[2][0], r[2][1], r[2][2], r[3][0], r[3][1], r[3][2], p0);
        const double M1 = d3(r[0][0], r[0][1], r[0][2], r[2][0], r[2][1], r[2][2], r[3][0], r[3][1], r[3][2], p1);
        const double M2 = d3(r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[3][0], r[3][1], r[3][2], p2);
        const double M3 = d3(r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[2][0], r[2][1], r[2][2], p3);
        const double det = -L[0] * M0 + L[1] * M1 - L[2] * M2 + L[3] * M3;
        const double perm = L[0] * p0 + L[1] * p1 + L[2] * p2 + L[3] * p3;
        const double err = 1e-13 * perm;
        if (det > err) return 1;
        if (det < -err) return -1;
        if (INTEGRAL && perm < EXACT_LIM) return det > 0 ? 1 : (det < 0 ? -1 : 0);
        return insphere_exact(pts, e);
    }
    int insphere_signed(const P3* q[4], const P3& p) { return INSIDE_SIGN * insphere_raw(q, p); }

    // the perturbed ortho-ball predicate: sign of F (negative: x strictly inside the ortho-ball of σ)
    static bool exact_ok(const FD& a) { return a.m < EXACT_LIM; }
    static bool exact_ok(const EX&) { return true; }
    template <class N> int decide_coeffs(const detail::Orth<N>& O, const N* g, int k, int x) {   // F0 == 0
        std::pair<int, N> co[5]; int nc = 0; co[nc++] = {x, O.det};
        N sumAll = detail::zero<N>();
        for (int l = 0; l < k; l++) {
            N h = detail::zero<N>(); for (int j = 0; j < k; j++) h = h + g[j] * O.adj[j][l];
            co[nc++] = {O.v[l + 1], detail::zero<N>() - h}; sumAll = sumAll + h;
        }
        co[nc++] = {O.v[0], sumAll - O.det};
        const int* rk = rankOf.data();
        std::sort(co, co + nc, [rk](const std::pair<int, N>& a, const std::pair<int, N>& b) { return rk[a.first] > rk[b.first]; });
        for (int i = 0; i < nc; i++) { if (!exact_ok(co[i].second)) return 2; int t = detail::sgn_n(co[i].second); if (t) return t; }
        return 0;
    }
    int inside_sign_exact(const int* vs, int k, int x) {
        detail::Scope s; st.exact_fallbacks++;
        detail::Orth<EX> O; O.build(X.data(), vs, k); EX g[3]; EX F = O.F0(X.data(), x, g);
        int sg = detail::esign(F.e); if (sg) return sg;
        st.symbolic_decisions++;
        return decide_coeffs(O, g, k, x);
    }
    int inside_sign(const detail::Orth<FD>& O, const int* vs, int k, int x) {
        FD g[3]; FD f = O.F0(X.data(), x, g);
        if (std::fabs(f.v) > 1e-10 * f.m) return f.v < 0 ? -1 : 1;
        if (INTEGRAL && f.m < EXACT_LIM) {
            if (f.v != 0) return f.v < 0 ? -1 : 1;
            st.symbolic_decisions++; int d = decide_coeffs(O, g, k, x); if (d != 2) return d;
        }
        return inside_sign_exact(vs, k, x);
    }
    bool inside(const int* vs, int k, int x) { detail::Orth<FD> O; O.build(X.data(), vs, k); return inside_sign(O, vs, k, x) < 0; }
    int obtuse_vertex(int p, int q, int r) {   // vertex strictly inside the ball of the opposite edge, or -1
        int e[2];
        e[0] = q; e[1] = r; if (inside(e, 1, p)) return 0;
        e[0] = p; e[1] = r; if (inside(e, 1, q)) return 1;
        e[0] = p; e[1] = q; if (inside(e, 1, r)) return 2;
        return -1;
    }
    bool collinear(const P3& a, const P3& b, const P3& c) {
        using namespace detail; Scope s;
        Exp u[3] = {ediff(b.x, a.x), ediff(b.y, a.y), ediff(b.z, a.z)}, v[3] = {ediff(c.x, a.x), ediff(c.y, a.y), ediff(c.z, a.z)};
        Exp w0 = esum(emul(u[1], v[2]), eneg(emul(u[2], v[1]))), w1 = esum(emul(u[2], v[0]), eneg(emul(u[0], v[2]))), w2 = esum(emul(u[0], v[1]), eneg(emul(u[1], v[0])));
        return esign(w0) == 0 && esign(w1) == 0 && esign(w2) == 0;
    }

    // ---------------------------------------------------------------- input preparation
    bool lex_less(int a, int b) const {
        const P3& A = X[a]; const P3& B = X[b];
        if (A.x != B.x) return A.x < B.x;
        if (A.y != B.y) return A.y < B.y;
        if (A.z != B.z) return A.z < B.z;
        return a < b;
    }
    static uint64_t spread(uint64_t v) {
        v &= 0x1fffff; v = (v | v << 32) & 0x1f00000000ffffull; v = (v | v << 16) & 0x1f0000ff0000ffull;
        v = (v | v << 8) & 0x100f00f00f00f00full; v = (v | v << 4) & 0x10c30c30c30c30c3ull; v = (v | v << 2) & 0x1249249249249249ull; return v;
    }
    std::vector<uint64_t> morton_keys() const {
        double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
        for (int t = 0; t < n; ++t) { const double c[3] = {X[t].x, X[t].y, X[t].z}; for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], c[a]); hi[a] = std::max(hi[a], c[a]); } }
        std::vector<uint64_t> k(n);
        for (int t = 0; t < n; ++t) {
            const double c[3] = {X[t].x, X[t].y, X[t].z}; uint64_t q[3];
            for (int a = 0; a < 3; ++a) { double s = hi[a] > lo[a] ? (c[a] - lo[a]) / (hi[a] - lo[a]) : 0; q[a] = (uint64_t)std::min(2097151.0, s * 2097151.0); }
            k[t] = spread(q[0]) | (spread(q[1]) << 1) | (spread(q[2]) << 2);
        }
        return k;
    }
    void prepare_points() {
        // exact duplicates contribute only zero-length bars
        std::sort(X.begin(), X.end(), [](const P3& a, const P3& b) { return a.x < b.x || (a.x == b.x && (a.y < b.y || (a.y == b.y && a.z < b.z))); });
        X.erase(std::unique(X.begin(), X.end(), [](const P3& a, const P3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }), X.end());
        st.duplicates = (size_t)n - X.size(); n = (int)X.size();
        // Morton labels: spatial neighbours become memory neighbours
        { std::vector<uint64_t> k = morton_keys(); std::vector<int> id(n); std::iota(id.begin(), id.end(), 0);
          std::sort(id.begin(), id.end(), [&](int a, int b) { return k[a] < k[b]; });
          std::vector<P3> Y(n); for (int t = 0; t < n; ++t) Y[t] = X[id[t]]; X.swap(Y); }
        // dyadic input: an exact power-of-two scaling makes every coordinate an integer
        { int smax = 0; bool ok = true; double mx = 0;
          for (auto& p : X) { const double c[3] = {p.x, p.y, p.z};
              for (double v : c) { int s = 0; while (s <= 24 && std::ldexp(v, s) != std::floor(std::ldexp(v, s))) s++; if (s > 24) { ok = false; break; } smax = std::max(smax, s); mx = std::max(mx, std::fabs(v)); }
              if (!ok) break; }
          if (ok && std::ldexp(mx, smax) < 1048576.0) { INTEGRAL = true; SCALE_S = smax; for (auto& p : X) { p.x = std::ldexp(p.x, smax); p.y = std::ldexp(p.y, smax); p.z = std::ldexp(p.z, smax); } } }
        st.integral = INTEGRAL;
        nReal = n;
        // affine dimension < 3: far apex points, whose cells all come after every real cell
        int i2 = -1, i3 = -1;
        if (n >= 3) for (int k = 2; k < n; k++) if (!collinear(X[0], X[1], X[k])) { i2 = k; break; }
        if (i2 >= 0) for (int k = 2; k < n; k++) if (orient(X[0], X[1], X[i2], X[k]) != 0) { i3 = k; break; }
        st.affine_dim = (n == 1) ? 0 : (i2 < 0) ? 1 : (i3 < 0) ? 2 : 3;
        if (st.affine_dim < 3) {
            double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
            for (auto& p : X) { const double c[3] = {p.x, p.y, p.z}; for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], c[a]); hi[a] = std::max(hi[a], c[a]); } }
            double diag = std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
            if (diag == 0) diag = 1;
            // a ball around a simplex with an apex vertex has radius >= L/(2 sqrt 3) > diag >= every real radius
            double L = std::ceil(8 * diag + 1);
            std::vector<P3> B; B.push_back(X[0]); if (st.affine_dim >= 1) B.push_back(X[1]); if (st.affine_dim >= 2) B.push_back(X[i2]);
            while (B.size() < 4) {
                double score[3] = {1, 1, 1};
                if (B.size() == 2) { P3 d = detail::sub(B[1], B[0]); double dd = std::sqrt(detail::dot(d, d)); score[0] = 1 - std::fabs(d.x) / dd; score[1] = 1 - std::fabs(d.y) / dd; score[2] = 1 - std::fabs(d.z) / dd; }
                if (B.size() == 3) { P3 nn = detail::cross(detail::sub(B[1], B[0]), detail::sub(B[2], B[0])); score[0] = std::fabs(nn.x); score[1] = std::fabs(nn.y); score[2] = std::fabs(nn.z); }
                int ax[3] = {0, 1, 2}; std::sort(ax, ax + 3, [&](int a, int b) { return score[a] > score[b]; });
                bool added = false;
                for (int a : ax) {
                    P3 c = X[0]; if (a == 0) c.x += L; else if (a == 1) c.y += L; else c.z += L;
                    bool indep = B.size() == 1 ? true : B.size() == 2 ? !collinear(B[0], B[1], c) : orient(B[0], B[1], B[2], c) != 0;
                    if (indep) { B.push_back(c); X.push_back(c); added = true; break; }
                }
                if (!added) throw std::runtime_error("cech: could not complete the input to a 3-dimensional point set");
            }
            n = (int)X.size();
        }
        st.apex_points = (size_t)(n - nReal);
        INF = n; X.resize(n + 1);
        pri.resize(n); std::iota(pri.begin(), pri.end(), 0u);   // canonical points: a fixed random priority (any fixed order is valid)
        { std::mt19937 pg(987654321u); std::shuffle(pri.begin(), pri.end(), pg); }
        { P3 a{0, 0, 0}, b{1, 0, 0}, c{0, 1, 0}, d{0, 0, 1}, e{0.1, 0.1, 0.1}; const P3* q[4] = {&a, &b, &c, &d};
          bool integ = INTEGRAL; INTEGRAL = false; INSIDE_SIGN = insphere_raw(q, e); INTEGRAL = integ; }
        { std::vector<int> idx(n); std::iota(idx.begin(), idx.end(), 0); std::sort(idx.begin(), idx.end(), [&](int a, int b) { return lex_less(a, b); });
          rankOf.assign(n + 1, 0); for (int r = 0; r < n; r++) rankOf[idx[r]] = r; }
    }

    // ---------------------------------------------------------------- Delaunay triangulation
    static bool is_inf(const Tet& t, int INF) { return t.v[0] == INF || t.v[1] == INF || t.v[2] == INF || t.v[3] == INF; }
    bool is_inf(const Tet& t) const { return is_inf(t, INF); }
    int orient_sub(const Tet& t, int i, const P3& p) {   // orientation with slot i replaced by p
        const P3* q[4]; for (int k = 0; k < 4; k++) q[k] = (k == i) ? &p : &X[t.v[k]];
        return orient(*q[0], *q[1], *q[2], *q[3]);
    }
    int off_plane(const P3& a, const P3& b, const P3& c, P3& q) {   // a representable point off the plane abc
        double s = 1 + std::fabs(a.x) + std::fabs(a.y) + std::fabs(a.z);
        P3 cand[3] = {{a.x + s, a.y, a.z}, {a.x, a.y + s, a.z}, {a.x, a.y, a.z + s}};
        for (auto& x : cand) { int o = orient(a, b, c, x); if (o != 0) { q = x; return o; } }
        return 0;
    }
    int incircle_in_plane(const P3& a, const P3& b, const P3& c, const P3& p) {   // p coplanar with abc
        P3 q; int o = off_plane(a, b, c, q);
        const P3* pts[4] = {&a, &b, &c, &q};
        return o * insphere_signed(pts, p);
    }
    bool conflict(const Tet& t, int pid) {
        const P3& p = X[pid];
        for (int k = 0; k < 4; k++) if (t.v[k] == INF) {
            int o = orient_sub(t, k, p); if (o != 0) return o > 0;
            int f[3], m = 0; for (int j = 0; j < 4; j++) if (j != k) f[m++] = t.v[j];
            int ic = incircle_in_plane(X[f[0]], X[f[1]], X[f[2]], p); if (ic != 0) return ic > 0;
            P3 q; off_plane(X[f[0]], X[f[1]], X[f[2]], q);
            int base = orient(X[f[0]], X[f[1]], X[f[2]], q);
            int ids[4] = {f[0], f[1], f[2], pid}; std::sort(ids, ids + 4, [&](int a, int b) { return lex_less(a, b); });
            for (int i = 3; i >= 1; i--) {
                if (ids[i] == pid) return false;
                for (int j = 0; j < 3; j++) if (f[j] == ids[i]) {
                    const P3* r[3] = {&X[f[0]], &X[f[1]], &X[f[2]]}; r[j] = &p;
                    int oo = orient(*r[0], *r[1], *r[2], q); if (oo != 0) return oo == base;
                }
            }
            return false;
        }
        const P3* q[4] = {&X[t.v[0]], &X[t.v[1]], &X[t.v[2]], &X[t.v[3]]};
        int s = insphere_signed(q, p); if (s != 0) return s > 0;
        int ids[5] = {t.v[0], t.v[1], t.v[2], t.v[3], pid}; std::sort(ids, ids + 5, [&](int a, int b) { return lex_less(a, b); });
        for (int i = 4; i >= 2; i--) {
            if (ids[i] == pid) return false;
            for (int k = 0; k < 4; k++) if (t.v[k] == ids[i]) { int o = orient_sub(t, k, p); if (o != 0) return o > 0; }
        }
        return false;
    }
    int new_tet() {
        if (!freeList.empty()) { int t = freeList.back(); freeList.pop_back(); return t; }
        tets.push_back(Tet()); stamp.push_back(0); return (int)tets.size() - 1;
    }
    int locate(const P3& p, int t) {
        for (;;) {
            const Tet& Tt = tets[t];
            if (is_inf(Tt)) return t;
            int r = rnd() & 3, moved = -1;
            for (int k = 0; k < 4; k++) { int i = (r + k) & 3; if (orient_sub(Tt, i, p) < 0) { moved = Tt.nb[i]; break; } }
            if (moved < 0) return t;
            t = moved;
        }
    }
    struct BFacet { int v[4]; int i, out, outSlot; };
    std::vector<int> cavity; std::vector<BFacet> bnd; std::vector<std::pair<uint64_t, int>> inner;
    void insert_point(int pid) {
        const P3& p = X[pid];
        int t0 = locate(p, lastTet);
        if (!conflict(tets[t0], pid)) {
            bool found = false;
            for (int k = 0; k < 4 && !found; k++) { int u = tets[t0].nb[k]; if (conflict(tets[u], pid)) { t0 = u; found = true; } }
            if (!found) {
                std::vector<char> fr(tets.size(), 0); for (int x : freeList) fr[x] = 1;
                for (size_t u = 0; u < tets.size() && !found; u++) if (!fr[u] && conflict(tets[u], pid)) { t0 = (int)u; found = true; }
            }
            if (!found) throw std::runtime_error("cech: Delaunay insertion found no conflicting tetrahedron");
        }
        ++curStamp; cavity.clear(); bnd.clear();
        cavity.push_back(t0); stamp[t0] = curStamp;
        auto boundary = [&](int t, int i, int u) {
            BFacet b; std::memcpy(b.v, tets[t].v, sizeof b.v); b.i = i; b.out = u; b.outSlot = -1;
            for (int j = 0; j < 4; j++) if (tets[u].nb[j] == t) b.outSlot = j;
            bnd.push_back(b);
        };
        for (size_t a = 0; a < cavity.size(); a++) {
            int t = cavity[a];
            for (int i = 0; i < 4; i++) {
                int u = tets[t].nb[i];
                if (stamp[u] == curStamp) continue;
                if (stamp[u] == curStamp + 0x80000000u) { boundary(t, i, u); continue; }
                if (conflict(tets[u], pid)) { stamp[u] = curStamp; cavity.push_back(u); }
                else { stamp[u] = curStamp + 0x80000000u; boundary(t, i, u); }
            }
        }
        for (auto& b : bnd) stamp[b.out] = 0;
        for (int t : cavity) freeList.push_back(t);
        inner.clear();
        int someFinite = -1;
        for (auto& b : bnd) {
            int nt = new_tet(); Tet& Tn = tets[nt];
            std::memcpy(Tn.v, b.v, sizeof Tn.v); Tn.v[b.i] = pid;
            Tn.nb[b.i] = b.out; tets[b.out].nb[b.outSlot] = nt; stamp[nt] = 0;
            for (int k = 0; k < 4; k++) {
                if (k == b.i) continue;
                int a = -1, c = -1; for (int m = 0; m < 4; m++) { if (m == k || m == b.i) continue; if (a < 0) a = Tn.v[m]; else c = Tn.v[m]; }
                if (a > c) std::swap(a, c);
                inner.push_back({(uint64_t)a * (uint64_t)(n + 1) + (uint64_t)c, nt * 4 + k});
            }
            if (someFinite < 0 && !is_inf(Tn)) someFinite = nt;
        }
        std::sort(inner.begin(), inner.end());
        for (size_t a = 0; a + 1 < inner.size(); a += 2) {
            int x = inner[a].second, y = inner[a + 1].second;
            tets[x >> 2].nb[x & 3] = y >> 2; tets[y >> 2].nb[y & 3] = x >> 2;
        }
        lastTet = someFinite >= 0 ? someFinite : (int)tets.size() - 1;
    }
    void triangulate() {
        // BRIO rounds (random, doubling), each sorted along a Morton curve
        std::vector<uint64_t> mk = morton_keys();
        std::vector<int> order(n); std::iota(order.begin(), order.end(), 0);
        { std::mt19937_64 gen(12345); std::shuffle(order.begin(), order.end(), gen); }
        { size_t hiI = (size_t)n; while (hiI > 0) { size_t loI = hiI / 2; if (hiI < 64) loI = 0;
              std::sort(order.begin() + loI, order.begin() + hiI, [&](int x, int y) { return mk[x] < mk[y]; }); hiI = loI; } }
        tets.reserve((size_t)7 * n); stamp.reserve((size_t)7 * n);
        int a = order[0], b = -1, c = -1, d = -1; size_t ib = 0, ic = 0;
        for (size_t k = 1; k < order.size(); k++) { const P3& P = X[order[k]]; if (P.x != X[a].x || P.y != X[a].y || P.z != X[a].z) { b = order[k]; ib = k; break; } }
        if (b >= 0) for (size_t k = 1; k < order.size(); k++) { if (k == ib) continue; if (!collinear(X[a], X[b], X[order[k]])) { c = order[k]; ic = k; break; } }
        if (c >= 0) for (size_t k = 1; k < order.size(); k++) { if (k == ib || k == ic) continue; if (orient(X[a], X[b], X[c], X[order[k]]) != 0) { d = order[k]; break; } }
        if (b < 0 || c < 0 || d < 0) throw std::runtime_error("cech: internal error (affine dimension < 3 after padding)");
        if (orient(X[a], X[b], X[c], X[d]) < 0) std::swap(c, d);
        Tet init[5];
        init[0] = {{a, b, c, d}, {-1, -1, -1, -1}};
        for (int i = 0; i < 4; i++) { Tet t = init[0]; t.v[i] = INF; int j = (i + 1) & 3, k = (i + 2) & 3; std::swap(t.v[j], t.v[k]); init[1 + i] = t; }
        for (auto& t : init) { int id = new_tet(); tets[id] = t; }
        std::map<std::array<int, 3>, std::pair<int, int>> fk;
        for (int t = 0; t < 5; t++) for (int i = 0; i < 4; i++) {
            std::array<int, 3> f; int m = 0; for (int k = 0; k < 4; k++) if (k != i) f[m++] = tets[t].v[k];
            std::sort(f.begin(), f.end());
            auto it = fk.find(f);
            if (it == fk.end()) fk[f] = {t, i}; else { tets[t].nb[i] = it->second.first; tets[it->second.first].nb[it->second.second] = t; }
        }
        lastTet = 0;
        std::vector<char> used(n, 0); used[a] = used[b] = used[c] = used[d] = 1;
        for (int v : order) if (!used[v]) insert_point(v);
    }

    // ---------------------------------------------------------------- critical cells
    // an exact squared radius as a double, to a few units in the last place. 'refine' orders by such values wherever they differ by
    // more than 1e-11, so every approximate radius has to be better than that.
    static double approx(const Qv& q) {
        if (q.iok) return (double)q.inum / (double)q.iden;
        double a = 0, b = 0; for (int i = 0; i < q.num.n; ++i) a += q.num.p[i]; for (int i = 0; i < q.den.n; ++i) b += q.den.p[i]; return a / b;
    }
    uint64_t key2(int a, int b) const { if (a > b) std::swap(a, b); return (uint64_t)a * (uint64_t)n + (uint64_t)b; }
    uint64_t key3(int a, int b, int c) const { int s[3] = {a, b, c}; std::sort(s, s + 3); return ((uint64_t)s[0] * (uint64_t)n + (uint64_t)s[1]) * (uint64_t)n + (uint64_t)s[2]; }
    static void circumcentre(const P3& A, const P3& B, const P3& C, P3& cc) {   // relative to A, in the plane of ABC
        P3 a = detail::sub(B, A), b = detail::sub(C, A), axb = detail::cross(a, b); double den = 2 * detail::dot(axb, axb);
        P3 w = {detail::dot(a, a) * b.x - detail::dot(b, b) * a.x, detail::dot(a, a) * b.y - detail::dot(b, b) * a.y, detail::dot(a, a) * b.z - detail::dot(b, b) * a.z};
        cc = detail::cross(w, axb); cc = {cc.x / den, cc.y / den, cc.z / den};
    }
    void extract(int maxdim) {
        std::vector<std::vector<std::pair<int, char>>> adj(n);   // p -> (q > p, crowded?)
        std::vector<char> alive(tets.size(), 1); for (int t : freeList) alive[t] = 0;
        static const int ED[6][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}, {1, 2, 0, 3}, {1, 3, 0, 2}, {2, 3, 0, 1}};
        for (size_t ti = 0; ti < tets.size(); ti++) {
            if (!alive[ti]) continue;
            const Tet& t = tets[ti];
            if (is_inf(t)) continue;
            st.delaunay_tets++;
            if (maxdim >= 2) {   // critical tetrahedron: no vertex inside the ortho-ball of the opposite facet (Delaunay: empty ball)
                bool crit = true;
                for (int j = 0; j < 4 && crit; j++) { int fv[3], m = 0; for (int k = 0; k < 4; k++) if (k != j) fv[m++] = t.v[k]; if (inside(fv, 2, t.v[j])) crit = false; }
                if (crit) {
                    const P3& A = X[t.v[0]]; P3 u = detail::sub(X[t.v[1]], A), v = detail::sub(X[t.v[2]], A), w = detail::sub(X[t.v[3]], A);
                    P3 vw = detail::cross(v, w), wu = detail::cross(w, u), uv = detail::cross(u, v); double D = detail::dot(u, vw);
                    double uu = detail::dot(u, u), vv = detail::dot(v, v), ww = detail::dot(w, w);
                    P3 x = {(uu * vw.x + vv * wu.x + ww * uv.x) / (2 * D), (uu * vw.y + vv * wu.y + ww * uv.y) / (2 * D), (uu * vw.z + vv * wu.z + ww * uv.z) / (2 * D)};
                    detail::Tet4 q; for (int k = 0; k < 4; k++) q.v[k] = t.v[k];
                    std::sort(q.v, q.v + 4); q.g = detail::dot(x, x);
                    if (!(D * D > 1e-4 * uu * vv * ww)) { detail::Scope sc; q.g = approx(exact_tet(q.v)); }     // thin: D is mostly rounding
                    TT.push_back(q);
                }
            }
            for (auto& e : ED) {   // edges: crowded iff a vertex of the star lies in the diametral ball
                int p = t.v[e[0]], q = t.v[e[1]]; if (p > q) std::swap(p, q);
                int ev[2] = {p, q}; char crowded = 0;
                for (int s = 2; s < 4; s++) if (inside(ev, 1, t.v[e[s]])) crowded = 1;
                auto& L = adj[p]; bool found = false;
                for (auto& pr : L) if (pr.first == q) { pr.second |= crowded; found = true; break; }
                if (!found) L.push_back({q, crowded});
            }
            if (maxdim >= 1) for (int i = 0; i < 4; i++) {   // triangles: acute, and neither opposite vertex in the ortho-ball
                int u = t.nb[i];
                if (!is_inf(tets[u]) && u < (int)ti) continue;   // each face once
                int f[3], m = 0; for (int k = 0; k < 4; k++) if (k != i) f[m++] = t.v[k];
                if (obtuse_vertex(f[0], f[1], f[2]) >= 0) continue;
                if (inside(f, 2, t.v[i])) continue;
                if (!is_inf(tets[u])) {
                    int o = -1; for (int k = 0; k < 4; k++) { int v = tets[u].v[k]; if (v != f[0] && v != f[1] && v != f[2]) o = v; }
                    if (inside(f, 2, o)) continue;
                }
                P3 cc; circumcentre(X[f[0]], X[f[1]], X[f[2]], cc); double g = detail::dot(cc, cc);
                int s[3] = {f[0], f[1], f[2]}; std::sort(s, s + 3);
                { const P3 a = detail::sub(X[f[1]], X[f[0]]), b = detail::sub(X[f[2]], X[f[0]]), ab = detail::cross(a, b);
                  if (!(detail::dot(ab, ab) > 1e-4 * detail::dot(a, a) * detail::dot(b, b))) { detail::Scope sc; g = approx(exact_tri(s[0], s[1], s[2])); } }
                T.push_back({s[0], s[1], s[2], g});
            }
        }
        for (int p = 0; p < n; p++) for (auto& pr : adj[p]) if (!pr.second) { P3 d = detail::sub(X[pr.first], X[p]); E.push_back({p, pr.first, 0.25 * detail::dot(d, d)}); }
        nbStart.assign(n + 1, 0);
        for (int p = 0; p < n; p++) for (auto& pr : adj[p]) { nbStart[p + 1]++; nbStart[pr.first + 1]++; }
        for (int p = 0; p < n; p++) nbStart[p + 1] += nbStart[p];
        nbList.assign(nbStart[n], 0);
        { std::vector<int> pos(nbStart.begin(), nbStart.end() - 1);
          for (int p = 0; p < n; p++) for (auto& pr : adj[p]) { nbList[pos[p]++] = pr.first; nbList[pos[pr.first]++] = p; } }
        vmark.assign(n, 0);
        std::vector<Tet>().swap(tets); std::vector<unsigned>().swap(stamp); std::vector<int>().swap(freeList);
    }

    // ---------------------------------------------------------------- exact squared radii and their order
    struct QI { bool ok; __int128 num, den; };
    static detail::Exp sq3(const Exp a[3]) { using namespace detail; return esum(esum(emul(a[0], a[0]), emul(a[1], a[1])), emul(a[2], a[2])); }
    static void cross_e(const Exp a[3], const Exp b[3], Exp c[3]) {
        using namespace detail;
        c[0] = esum(emul(a[1], b[2]), eneg(emul(a[2], b[1]))); c[1] = esum(emul(a[2], b[0]), eneg(emul(a[0], b[2]))); c[2] = esum(emul(a[0], b[1]), eneg(emul(a[1], b[0])));
    }
    void de(int q, int p, Exp d[3]) const { d[0] = detail::ediff(X[q].x, X[p].x); d[1] = detail::ediff(X[q].y, X[p].y); d[2] = detail::ediff(X[q].z, X[p].z); }
    void fde(int q, int p, FD d[3]) const { d[0] = detail::mkd<FD>(X[q].x, X[p].x); d[1] = detail::mkd<FD>(X[q].y, X[p].y); d[2] = detail::mkd<FD>(X[q].z, X[p].z); }
    static FD fsq3(const FD a[3]) { return a[0] * a[0] + a[1] * a[1] + a[2] * a[2]; }
    static void fcross(const FD a[3], const FD b[3], FD c[3]) { c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0]; }
    QI mkqi(FD num, FD den) const {
        if (!INTEGRAL || num.m >= EXACT_LIM || den.m >= EXACT_LIM) return {false, 0, 0};
        return {true, (__int128)(long long)num.v, (__int128)(long long)den.v};
    }
    static Qv from_qi(const QI& q) { Qv r; r.iok = true; r.inum = q.num; r.iden = q.den; return r; }
    Qv exact_edge(int p, int q) {
        { FD d[3]; fde(q, p, d); QI i = mkqi(fsq3(d), FD{4, 4}); if (i.ok) return from_qi(i); }
        Exp d[3]; de(q, p, d); Qv r; r.num = sq3(d); r.den = detail::const_exp(4.0); return r;
    }
    Qv exact_tri(int p, int q, int r) {
        { FD a[3], b[3], c[3], x[3]; fde(q, p, a); fde(r, p, b); fde(r, q, c); fcross(a, b, x);
          QI i = mkqi(fsq3(a) * fsq3(b) * fsq3(c), FD{4, 4} * fsq3(x)); if (i.ok) return from_qi(i); }
        Exp a[3], b[3], c[3], x[3]; de(q, p, a); de(r, p, b); de(r, q, c); cross_e(a, b, x);
        Qv o; o.num = detail::emul(detail::emul(sq3(a), sq3(b)), sq3(c)); o.den = detail::escale(sq3(x), 4.0); return o;
    }
    Qv exact_tet(const int* v) {
        { FD u[3], w1[3], w2[3], vw[3], wu[3], uv[3], Xv[3]; fde(v[1], v[0], u); fde(v[2], v[0], w1); fde(v[3], v[0], w2);
          fcross(w1, w2, vw); fcross(w2, u, wu); fcross(u, w1, uv); FD uu = fsq3(u), vv = fsq3(w1), ww = fsq3(w2);
          for (int i = 0; i < 3; i++) Xv[i] = uu * vw[i] + vv * wu[i] + ww * uv[i];
          FD D = u[0] * vw[0] + u[1] * vw[1] + u[2] * vw[2]; QI i = mkqi(fsq3(Xv), FD{4, 4} * D * D); if (i.ok) return from_qi(i); }
        Exp u[3], w1[3], w2[3], vw[3], wu[3], uv[3], Xv[3]; de(v[1], v[0], u); de(v[2], v[0], w1); de(v[3], v[0], w2);
        cross_e(w1, w2, vw); cross_e(w2, u, wu); cross_e(u, w1, uv); Exp uu = sq3(u), vv = sq3(w1), ww = sq3(w2);
        using namespace detail;
        for (int i = 0; i < 3; i++) Xv[i] = esum(esum(emul(uu, vw[i]), emul(vv, wu[i])), emul(ww, uv[i]));
        Exp D = esum(esum(emul(u[0], vw[0]), emul(u[1], vw[1])), emul(u[2], vw[2]));
        Qv o; o.num = sq3(Xv); o.den = escale(emul(D, D), 4.0); return o;
    }
    static int cmp_q(const Qv& a, const Qv& b) {
        if (a.iok && b.iok) { __int128 l = a.inum * b.iden, r = b.inum * a.iden; return l < r ? -1 : (l > r ? 1 : 0); }
        using namespace detail; Scope s;
        Exp an = a.iok ? const_exp((double)(long long)a.inum) : a.num, ad = a.iok ? const_exp((double)(long long)a.iden) : a.den;
        Exp bn = b.iok ? const_exp((double)(long long)b.inum) : b.num, bd = b.iok ? const_exp((double)(long long)b.iden) : b.den;
        return esign(esum(emul(an, bd), eneg(emul(bn, ad))));
    }
    // L sorted by (approximate value, lex): sort each run of numerically close values exactly; exactly equal
    // values get one representative double, and the doubles are made non-decreasing along the exact order.
    template <class S, class FQ, class Lex> void refine(std::vector<S>& L, FQ fq, Lex lex) {
        size_t i = 0; double prev = -1;
        while (i < L.size()) {
            size_t j = i + 1;
            while (j < L.size() && L[j].g - L[j - 1].g <= 1e-11 * std::fabs(L[j].g)) j++;
            if (j > i + 1) {
                detail::Scope s;
                std::vector<std::pair<Qv, S>> run; for (size_t k = i; k < j; k++) run.push_back({fq(L[k]), L[k]});
                bool allEq = true; for (size_t k = 1; k < run.size() && allEq; k++) if (cmp_q(run[k].first, run[0].first) != 0) allEq = false;
                if (allEq) std::stable_sort(run.begin(), run.end(), [&](const std::pair<Qv, S>& a, const std::pair<Qv, S>& b) { return lex(a.second, b.second); });
                else std::stable_sort(run.begin(), run.end(), [&](const std::pair<Qv, S>& a, const std::pair<Qv, S>& b) { int c = cmp_q(a.first, b.first); return c < 0 || (c == 0 && lex(a.second, b.second)); });
                double rep = 0;
                for (size_t k = i; k < j; k++) {
                    L[k] = run[k - i].second;
                    if (k == i || (!allEq && cmp_q(run[k - i].first, run[k - i - 1].first) != 0)) rep = std::max(L[k].g, prev);
                    L[k].g = rep; prev = rep;
                }
            } else { L[i].g = std::max(L[i].g, prev); prev = L[i].g; }
            i = j;
        }
    }
    void order_exactly(int maxdim) {
        auto lexE = [](const detail::Edge& a, const detail::Edge& b) { return a.p < b.p || (a.p == b.p && a.q < b.q); };
        auto lexT = [](const detail::Tri& a, const detail::Tri& b) { return a.p < b.p || (a.p == b.p && (a.q < b.q || (a.q == b.q && a.r < b.r))); };
        auto lexTT = [](const detail::Tet4& a, const detail::Tet4& b) { return std::lexicographical_compare(a.v, a.v + 4, b.v, b.v + 4); };
        std::sort(E.begin(), E.end(), [&](const detail::Edge& a, const detail::Edge& b) { return a.g < b.g || (a.g == b.g && lexE(a, b)); });
        refine(E, [&](const detail::Edge& e) { return exact_edge(e.p, e.q); }, lexE);
        if (maxdim >= 1) {
            std::sort(T.begin(), T.end(), [&](const detail::Tri& a, const detail::Tri& b) { return a.g < b.g || (a.g == b.g && lexT(a, b)); });
            refine(T, [&](const detail::Tri& t) { return exact_tri(t.p, t.q, t.r); }, lexT);
        }
        if (maxdim >= 2) {
            std::sort(TT.begin(), TT.end(), [&](const detail::Tet4& a, const detail::Tet4& b) { return a.g < b.g || (a.g == b.g && lexTT(a, b)); });
            refine(TT, [&](const detail::Tet4& t) { return exact_tet(t.v); }, lexTT);
        }
    }

    // ---------------------------------------------------------------- gradient flow over Z
    template <class InBall, class Test> int ball_search(const int* seeds, int ns, InBall in_ball, Test test) {
        // the Delaunay graph restricted to the points of a closed ball is connected
        if (++vstamp == 0) { std::fill(vmark.begin(), vmark.end(), 0u); vstamp = 1; }
        bfsq.clear(); for (int i = 0; i < ns; i++) { vmark[seeds[i]] = vstamp; bfsq.push_back(seeds[i]); }
        int best = -1;
        for (size_t h = 0; h < bfsq.size(); h++) {
            int y = bfsq[h];
            for (int a = nbStart[y]; a < nbStart[y + 1]; a++) {
                int z = nbList[a]; if (vmark[z] == vstamp) continue; vmark[z] = vstamp;
                if (!in_ball(z)) continue;
                bfsq.push_back(z);
                if ((best < 0 || pri[z] < pri[best]) && test(z)) best = z;
            }
        }
        return best;
    }
    int canonical_edge(int p, int q) {   // the canonical point strictly inside the (perturbed) ball of pq
        uint64_t kk = key2(p, q);
        auto it = canonMemo.find(kk); if (it != canonMemo.end()) return it->second;
        const P3& A = X[p]; const P3& B = X[q]; P3 ab = detail::sub(B, A); const double slack = 1e-9 * detail::dot(ab, ab); int ev[2] = {p, q};      // differences only: the edge may be tiny
        detail::Orth<FD> O; O.build(X.data(), ev, 1);
        int m = ball_search(ev, 2, [&](int z) { return detail::dot(detail::sub(X[z], A), detail::sub(X[z], B)) <= slack; }, [&](int z) { return inside_sign(O, ev, 1, z) < 0; });
        canonMemo.emplace(kk, m); return m;
    }
    int canonical_tri(int p, int q, int r) {   // ... of the minimum enclosing ball of pqr (its vertices count if inside)
        int ov = obtuse_vertex(p, q, r);
        if (ov >= 0) { int tv[3] = {p, q, r}; return canonical_edge(tv[(ov + 1) % 3], tv[(ov + 2) % 3]); }
        P3 cc; circumcentre(X[p], X[q], X[r], cc);
        const P3 a = detail::sub(X[q], X[p]), b = detail::sub(X[r], X[p]), ab = detail::cross(a, b); const double sin2 = detail::dot(ab, ab) / (detail::dot(a, a) * detail::dot(b, b));
        double rr = detail::dot(cc, cc) * (1 + 1e-9 + 1e-14 / sin2); int tv[3] = {p, q, r};      // a thin triangle: the centre is less accurate
        detail::Orth<FD> O; O.build(X.data(), tv, 2);
        return ball_search(tv, 3, [&](int z) { P3 d = detail::sub(detail::sub(X[z], X[p]), cc); return !(detail::dot(d, d) > rr); }, [&](int z) { return inside_sign(O, tv, 2, z) < 0; });
    }
    // chains: entries (critical cell, coefficient), sorted by cell
    void add_span(std::vector<std::pair<int32_t, int64_t>>& acc, int64_t s, const Span& sp) {
        if (sp.len == 0) return;
        tmp_.clear(); size_t i = 0;
        auto put = [&](int32_t id, int64_t c) { if (c != 0) tmp_.push_back({id, c}); };
        if (sp.len < 0) {
            while (i < acc.size() && acc[i].first < sp.off) tmp_.push_back(acc[i++]);
            if (i < acc.size() && acc[i].first == sp.off) { put(sp.off, acc[i].second + s); i++; } else put(sp.off, s);
        } else {
            for (int j = 0; j < sp.len; j++) {
                int32_t id = chainId[sp.off + j]; int64_t c = s * chainCf[sp.off + j];
                while (i < acc.size() && acc[i].first < id) tmp_.push_back(acc[i++]);
                if (i < acc.size() && acc[i].first == id) { put(id, acc[i].second + c); i++; } else put(id, c);
            }
        }
        while (i < acc.size()) tmp_.push_back(acc[i++]);
        acc.swap(tmp_);
    }
    Span store(const std::vector<std::pair<int32_t, int64_t>>& v) {
        Span s{(int)chainId.size(), (int)v.size()};
        for (auto& e : v) { chainId.push_back(e.first); chainCf.push_back(e.second); }
        return s;
    }
    static int64_t face_sign(const int* s, int len, int v) { for (int i = 0; i < len; i++) if (s[i] == v) return (i & 1) ? -1 : 1; return 0; }
    // π of the oriented edge (p < q), as a chain of critical edges
    Span chain_edge(int p, int q) {
        uint64_t kk = key2(p, q);
        auto c = critE.find(kk); if (c != critE.end()) return Span{c->second, -1};
        auto m = memoE.find(kk); if (m != memoE.end()) return m->second;
        st.rewrites++;
        int x = canonical_edge(p, q);
        if (x < 0) throw std::runtime_error("cech: internal error (a crowded edge without an interior point)");
        int s[3] = {p, q, x}; std::sort(s, s + 3);
        int64_t eps = face_sign(s, 3, x);                    // [pqx : pq]
        int64_t sp = face_sign(s, 3, p), sq = face_sign(s, 3, q);
        Span a = chain_edge(std::min(q, x), std::max(q, x)); // face without p
        Span b = chain_edge(std::min(p, x), std::max(p, x)); // face without q
        acc_.clear(); add_span(acc_, -eps * sp, a); add_span(acc_, -eps * sq, b);
        Span res = store(acc_); memoE.emplace(kk, res); return res;
    }
    // π of the oriented triangle (p < q < r), as a chain of critical triangles
    Span chain_tri(int p, int q, int r) {
        uint64_t kk = key3(p, q, r);
        auto c = critT.find(kk); if (c != critT.end()) return Span{c->second, -1};
        auto m = memoT.find(kk); if (m != memoT.end()) return m->second;
        st.rewrites++;
        int x = canonical_tri(p, q, r);
        if (x < 0) throw std::runtime_error("cech: internal error (a crowded triangle without an interior point)");
        Span res{0, 0};
        if (x != p && x != q && x != r) {                    // lower half of (pqr, pqrx); upper halves flow to 0
            int s[4] = {p, q, r, x}; std::sort(s, s + 4);
            int64_t eps = face_sign(s, 4, x);
            const int tv[3] = {p, q, r};
            Span part[3]; int64_t sg[3];
            for (int i = 0; i < 3; i++) {                    // the faces of pqrx other than pqr: drop one vertex of pqr
                int f[3], k = 0; for (int j = 0; j < 4; j++) if (s[j] != tv[i]) f[k++] = s[j];
                part[i] = chain_tri(f[0], f[1], f[2]); sg[i] = -eps * face_sign(s, 4, tv[i]);
            }
            std::vector<std::pair<int32_t, int64_t>> acc; acc.swap(acc_); acc.clear();
            for (int i = 0; i < 3; i++) add_span(acc, sg[i], part[i]);
            res = store(acc); acc.swap(acc_);
        }
        memoT.emplace(kk, res); return res;
    }

    FilteredComplex assemble(int maxdim, Scale scale) {
        const double U = std::ldexp(1.0, -2 * SCALE_S);
        auto val = [&](double g2) { return scale.value(g2 * U); };
        auto real = [&](const int* v, int k) { for (int i = 0; i < k; i++) if (v[i] >= nReal) return false; return true; };
        FilteredComplex C;
        std::vector<std::pair<int32_t, int64_t>> bd;
        for (int v = 0; v < nReal; ++v) C.add_cell(0, 0.0, bd);
        st.critical[0] = (size_t)nReal;
        // edges
        critE.reserve(E.size() * 2);
        for (size_t i = 0; i < E.size(); ++i) critE[key2(E[i].p, E[i].q)] = (int)i;
        std::vector<int32_t> edgeCell(E.size(), -1);
        for (size_t i = 0; i < E.size(); ++i) {
            const int v[2] = {E[i].p, E[i].q}; if (!real(v, 2)) continue;
            bd.assign({{(int32_t)E[i].q, 1}, {(int32_t)E[i].p, -1}});
            edgeCell[i] = C.add_cell(1, val(E[i].g), bd); st.critical[1]++;
        }
        auto translate = [&](const std::vector<std::pair<int32_t, int64_t>>& chain, const std::vector<int32_t>& cell) {
            bd.clear(); double mx = 0;
            for (auto& e : chain) {
                int32_t c = cell[e.first];
                if (c < 0) throw std::runtime_error("cech: internal error (a real cell flows to a padding cell)");
                bd.push_back({c, e.second}); mx = std::max(mx, C.birth[c]);
            }
            return mx;
        };
        if (maxdim >= 1) {
            critT.reserve(T.size() * 2);
            for (size_t i = 0; i < T.size(); ++i) critT[key3(T[i].p, T[i].q, T[i].r)] = (int)i;
            std::vector<int32_t> triCell(T.size(), -1);
            for (size_t i = 0; i < T.size(); ++i) {
                const int v[3] = {T[i].p, T[i].q, T[i].r}; if (!real(v, 3)) continue;
                Span a = chain_edge(v[1], v[2]), b = chain_edge(v[0], v[2]), c = chain_edge(v[0], v[1]);
                acc_.clear(); add_span(acc_, 1, a); add_span(acc_, -1, b); add_span(acc_, 1, c);
                std::vector<std::pair<int32_t, int64_t>> chain = acc_;
                double mx = translate(chain, edgeCell);
                triCell[i] = C.add_cell(2, std::max(val(T[i].g), mx), bd); st.critical[2]++;
            }
            if (maxdim >= 2) {
                for (size_t i = 0; i < TT.size(); ++i) {
                    const int* v = TT[i].v; if (!real(v, 4)) continue;
                    Span f[4] = {chain_tri(v[1], v[2], v[3]), chain_tri(v[0], v[2], v[3]), chain_tri(v[0], v[1], v[3]), chain_tri(v[0], v[1], v[2])};
                    acc_.clear(); for (int j = 0; j < 4; j++) add_span(acc_, (j & 1) ? -1 : 1, f[j]);
                    std::vector<std::pair<int32_t, int64_t>> chain = acc_;
                    double mx = translate(chain, triCell);
                    C.add_cell(3, std::max(val(TT[i].g), mx), bd); st.critical[3]++;
                }
            }
        }
        return C;
    }
};

// The Morse complex over Z of the Čech filtration of the points xyz (row-major, 3 coordinates each), with
// critical cells of dimension <= maxdim + 1 (maxdim clamped to 0..2: R^3 has no higher homology).
inline FilteredComplex morse_complex(const std::vector<double>& xyz, int maxdim, Scale scale = Scale::Radius, Stats* stats = nullptr) {
    Builder b;
    std::vector<double> x = xyz; normalise(x, 3, scale);
    FilteredComplex C = b.run(x, maxdim, scale);
    if (stats) *stats = b.st;
    return C;
}

inline Scale parse_scale(const std::string& s) {
    if (s == "radius" || s.empty()) return Scale::Radius;
    if (s == "squared" || s == "squared-radius" || s == "alpha") return Scale::Squared;
    if (s == "diameter") return Scale::Diameter;
    throw std::invalid_argument("--scale: radius | squared | diameter");
}

} // namespace cech3
} // namespace perseus
