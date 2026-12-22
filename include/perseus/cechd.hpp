// cechd.hpp -- the Čech filtration of a point cloud in R^d, any d, as its Morse complex over Z,
// without a Delaunay triangulation. (Prototype for the feasibility study; R^3 has the faster cech3.hpp.)
//
// The Čech radius function on the full simplex on the points is a generalised discrete Morse function
// (Bauer–Edelsbrunner): the simplices whose minimum enclosing ball is B form the interval
// [S, S ∪ I(B)], with S the support of B and I(B) the points strictly inside it. Critical simplices are
// the supports whose balls are empty ("uncrowded"). Nothing here depends on the ambient dimension except
// the cost of a dot product:
//   * every decision (is S its own support? is x strictly inside the ball of S?) is the sign of one
//     quantity built from the Gram matrix of S, of size |S| - 1 <= maxdim + 1, under the lexicographic
//     power-weight perturbation of cech3.hpp, filtered in floating point with exact expansion fallbacks;
//   * the interior of a ball of radius R is searched in the neighbour list of one support vertex out to
//     distance 2R;
//   * the gradient pairs σ (m ∉ σ) with σ ∪ m, m the interior point of least priority, and the Morse
//     boundary is computed by the signed recursion of cech3.hpp, memoised per simplex.
// Critical cells are found among the cliques of the graph of pairs at distance <= 2t, t the radius
// threshold (t = infinity: all subsets). That enumeration is what this study is about.
#pragma once
#include "cech3.hpp"
#include <unordered_map>
#include <array>
#include <functional>
#include <map>

namespace perseus {
namespace cechd {

using cech3::Scale;

struct Stats {
    size_t input_points = 0, duplicates = 0; int dim = 0; double threshold = 0;
    size_t graph_edges = 0;
    size_t candidates[5] = {0, 0, 0, 0, 0}, critical[5] = {0, 0, 0, 0, 0};
    long long predicates = 0, exact_fallbacks = 0, symbolic_decisions = 0, flow_cells = 0, balls = 0, ball_scans = 0, lens_tests = 0, prefiltered = 0, hint_hits = 0;
    double t_neighbors = 0, t_enumerate = 0, t_order = 0, t_morse = 0;
};

namespace detail {
using namespace cech3::detail;
constexpr int KV = 5;   // at most 5 vertices: maxdim <= 3

template <class N> N minor_det(const N G[4][4], const int* r, const int* c, int m) {
    if (m == 0) return one<N>();
    if (m == 1) return G[r[0]][c[0]];
    if (m == 2) return G[r[0]][c[0]] * G[r[1]][c[1]] - G[r[0]][c[1]] * G[r[1]][c[0]];
    N acc = zero<N>();
    for (int j = 0; j < m; ++j) {
        int cc[3], t = 0; for (int l = 0; l < m; ++l) if (l != j) cc[t++] = c[l];
        N term = G[r[0]][c[j]] * minor_det(G, r + 1, cc, m - 1);
        acc = (j & 1) ? acc - term : acc + term;
    }
    return acc;
}

// ortho-ball of σ = (v_0..v_k) in its affine hull, in R^d; see cech3.hpp Orth. F < 0 iff x strictly inside.
template <class N> struct OrthD {
    int k = 0, d = 0; int v[KV]; N G[4][4], adj[4][4], det; std::vector<N> u;
    void build(const double* X, int dd, const int* vs, int kk) {
        k = kk; d = dd; for (int i = 0; i <= k; ++i) v[i] = vs[i];
        u.resize((size_t)k * d);
        const double* A = X + (size_t)v[0] * d;
        for (int j = 0; j < k; ++j) { const double* B = X + (size_t)v[j + 1] * d; for (int c = 0; c < d; ++c) u[(size_t)j * d + c] = mkd<N>(B[c], A[c]); }
        for (int j = 0; j < k; ++j) for (int l = j; l < k; ++l) {
            N s = zero<N>(); for (int c = 0; c < d; ++c) s = s + u[(size_t)j * d + c] * u[(size_t)l * d + c];
            G[j][l] = s; if (l != j) G[l][j] = s;
        }
        if (k == 0) { det = one<N>(); return; }
        if (k == 1) { adj[0][0] = one<N>(); det = G[0][0]; return; }
        for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) {
            int r[3], c[3], a = 0, b = 0;
            for (int t = 0; t < k; ++t) { if (t != i) r[a++] = t; if (t != j) c[b++] = t; }
            N m = minor_det(G, r, c, k - 1);
            adj[j][i] = ((i + j) & 1) ? zero<N>() - m : m;
        }
        det = zero<N>(); for (int l = 0; l < k; ++l) det = det + G[0][l] * adj[l][0];
    }
    N F0(const double* X, int x, N* g) const {
        const double* A = X + (size_t)v[0] * d; const double* Y = X + (size_t)x * d;
        N yy = zero<N>(); for (int l = 0; l < k; ++l) g[l] = zero<N>();
        for (int c = 0; c < d; ++c) {
            N y = mkd<N>(Y[c], A[c]); yy = yy + y * y;
            for (int l = 0; l < k; ++l) g[l] = g[l] + u[(size_t)l * d + c] * y;
        }
        N t = zero<N>(); for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) t = t + g[j] * adj[j][l] * G[l][l];
        return det * yy - t;
    }
    // 4 R^2 = d^T adj d / det with d_j = G_jj (the circumcentre is v_0 + sum_j mu_j u_j, 2 G mu = d)
    N num4() const { N s = zero<N>(); for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) s = s + G[j][j] * adj[j][l] * G[l][l]; return s; }
};

struct Key {
    std::array<int32_t, KV> v;
    bool operator==(const Key& o) const { return v == o.v; }
};
struct KeyHash {
    size_t operator()(const Key& k) const {
        uint64_t h = 0x9E3779B97F4A7C15ull;
        for (int x : k.v) { h ^= (uint64_t)(uint32_t)x; h *= 0xff51afd7ed558ccdull; h ^= h >> 32; }
        return (size_t)h;
    }
};
inline Key mkkey(const int* s, int cnt) { Key k; k.v.fill(-1); for (int i = 0; i < cnt; ++i) k.v[i] = s[i]; return k; }

typedef std::vector<std::pair<int32_t, int64_t>> Chain;   // critical cell id (within its dimension), coefficient
}  // namespace detail

class Builder {
    using FD = detail::FD; using EX = detail::EX; using Key = detail::Key; using KeyHash = detail::KeyHash; using Chain = detail::Chain;
    template <class N> using Orth = detail::OrthD<N>;

public:
    Stats st;

    // pts: n*d coordinates (row-major); t: radius threshold (infinity: none)
    FilteredComplex run(const std::vector<double>& pts, int dd, int maxdim, double t, Scale scale) {
        if (dd < 1) throw std::invalid_argument("cech: dimension must be positive");
        if (pts.size() % (size_t)dd) throw std::invalid_argument("cech: coordinate count is not a multiple of the dimension");
        for (double v : pts) if (!std::isfinite(v)) throw std::invalid_argument("cech: non-finite coordinate");
        if (!(t >= 0)) throw std::invalid_argument("cech: threshold must be >= 0");
        d = dd; thr = t; st.dim = d; st.threshold = t;
        maxdim = std::max(0, std::min({maxdim, d - 1, 3}));
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_;
        struct Restore { detail::Arena* a; ~Restore() { detail::arena() = a; } } restore{saved};
        prepare(pts);
        if (n == 0) return FilteredComplex();
        auto T0 = now(); neighbours(); auto T1 = now(); st.t_neighbors = secs(T0, T1);
        enumerate(maxdim + 1); auto T2 = now(); st.t_enumerate = secs(T1, T2);
        order(); auto T3 = now(); st.t_order = secs(T2, T3);
        FilteredComplex C = assemble(maxdim + 1, scale); st.t_morse = secs(T3, now());
        return C;
    }

private:
    detail::Arena arena_;
    int n = 0, d = 0; double thr = 0;
    std::vector<double> X;              // deduplicated, in lexicographic order: the rank of point i is i
    std::vector<uint32_t> pri;          // fixed random priorities (canonical interior points)
    std::vector<int64_t> nbOff; std::vector<int32_t> nbIdx; std::vector<double> nbD2;   // neighbours by distance
    std::vector<int64_t> upOff; std::vector<int32_t> upIdx;                             // higher neighbours by index
    struct Crit { int cnt; int v[detail::KV]; double approx; double val; };
    std::vector<Crit> crit[5];
    std::unordered_map<Key, int, KeyHash> critId[5];
    struct Ball { int m; };             // least-priority interior point, -1 if empty
    std::unordered_map<Key, Ball, KeyHash> balls;
    std::unordered_map<Key, int, KeyHash> supports;   // simplex -> support mask
    std::unordered_map<Key, Chain, KeyHash> flows;
    Orth<FD> ofd; std::vector<FD> gfd; std::vector<double> cbuf;

    typedef std::chrono::steady_clock::time_point TP;
    static TP now() { return std::chrono::steady_clock::now(); }
    static double secs(TP a, TP b) { return std::chrono::duration<double>(b - a).count(); }
    const double* P(int i) const { return X.data() + (size_t)i * d; }

    // ---------------------------------------------------------------- input
    void prepare(const std::vector<double>& pts) {
        int m = (int)(pts.size() / d); st.input_points = (size_t)m;
        std::vector<int> o(m); std::iota(o.begin(), o.end(), 0);
        auto less = [&](int a, int b) { return std::lexicographical_compare(pts.begin() + (size_t)a * d, pts.begin() + (size_t)(a + 1) * d, pts.begin() + (size_t)b * d, pts.begin() + (size_t)(b + 1) * d); };
        std::sort(o.begin(), o.end(), less);
        X.clear();
        for (int i = 0; i < m; ++i) {
            if (i > 0 && !less(o[i - 1], o[i])) { st.duplicates++; continue; }
            X.insert(X.end(), pts.begin() + (size_t)o[i] * d, pts.begin() + (size_t)(o[i] + 1) * d);
        }
        n = (int)(X.size() / d);
        pri.resize(n); uint64_t s = 0x9E3779B97F4A7C15ull;
        for (int i = 0; i < n; ++i) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; pri[i] = (uint32_t)(s >> 11); }
    }
    void neighbours() {
        // pairs at distance <= 2t (with a relative slack; the exact decisions are made later)
        const double lim = std::isfinite(thr) ? 4 * thr * thr * (1 + 1e-6) : std::numeric_limits<double>::infinity();
        std::vector<std::vector<std::pair<double, int>>> L(n);
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
            double s = 0; const double* a = P(i); const double* b = P(j);
            for (int c = 0; c < d; ++c) { double z = a[c] - b[c]; s += z * z; }
            if (s <= lim) { L[i].push_back({s, j}); L[j].push_back({s, i}); }
        }
        nbOff.assign(n + 1, 0); upOff.assign(n + 1, 0);
        for (int i = 0; i < n; ++i) {
            std::sort(L[i].begin(), L[i].end());
            nbOff[i + 1] = nbOff[i] + (int64_t)L[i].size();
            size_t up = 0; for (auto& e : L[i]) if (e.second > i) up++;
            upOff[i + 1] = upOff[i] + (int64_t)up;
        }
        nbIdx.resize(nbOff[n]); nbD2.resize(nbOff[n]); upIdx.resize(upOff[n]);
        for (int i = 0; i < n; ++i) {
            int64_t p = nbOff[i], q = upOff[i];
            for (auto& e : L[i]) { nbIdx[p] = e.second; nbD2[p++] = e.first; if (e.second > i) upIdx[q++] = e.second; }
            std::sort(upIdx.begin() + upOff[i], upIdx.begin() + upOff[i + 1]);
        }
        st.graph_edges = (size_t)upOff[n];
    }

    // ---------------------------------------------------------------- exact predicates
    static constexpr double FILTER = 1e-10;
    template <class N> int decide(const Orth<N>& O, const N* g, int x) {    // F0 == 0: the perturbation decides
        std::pair<int, N> co[detail::KV + 1]; int nc = 0; co[nc++] = {x, O.det};
        N sumAll = detail::zero<N>();
        for (int l = 0; l < O.k; ++l) {
            N h = detail::zero<N>(); for (int j = 0; j < O.k; ++j) h = h + g[j] * O.adj[j][l];
            co[nc++] = {O.v[l + 1], detail::zero<N>() - h}; sumAll = sumAll + h;
        }
        co[nc++] = {O.v[0], sumAll - O.det};
        std::sort(co, co + nc, [](const std::pair<int, N>& a, const std::pair<int, N>& b) { return a.first > b.first; });
        for (int i = 0; i < nc; ++i) { int t = detail::sgn_n(co[i].second); if (t) return t; }
        return 0;
    }
    int inside_exact(const int* vs, int k, int x) {
        detail::Scope s; st.exact_fallbacks++;
        Orth<EX> O; O.build(X.data(), d, vs, k); EX g[4]; EX F = O.F0(X.data(), x, g);
        int sg = detail::esign(F.e); if (sg) return sg;
        st.symbolic_decisions++;
        return decide(O, g, x);
    }
    // sign of F for x and the ball of vs[0..k] (negative: strictly inside); the Orth must be built for vs
    int inside_sign(const Orth<FD>& O, const int* vs, int k, int x) {
        st.predicates++;
        FD g[4]; FD f = O.F0(X.data(), x, g);
        if (std::fabs(f.v) > FILTER * f.m) return f.v < 0 ? -1 : 1;
        return inside_exact(vs, k, x);
    }
    bool inside(const int* vs, int k, int x) { Orth<FD> O; O.build(X.data(), d, vs, k); return inside_sign(O, vs, k, x) < 0; }
    int det_sign(const int* vs, int k) {     // sign of the Gram determinant: 0 iff affinely dependent
        Orth<FD> O; O.build(X.data(), d, vs, k);
        if (std::fabs(O.det.v) > FILTER * O.det.m) return O.det.v > 0 ? 1 : -1;
        detail::Scope s; st.exact_fallbacks++;
        Orth<EX> E; E.build(X.data(), d, vs, k); return detail::esign(E.det.e);
    }
    // S is its own support: affinely independent and no vertex strictly inside the ball of the opposite facet
    bool self_supported(const int* S, int cnt) {
        if (cnt <= 2) return true;
        if (det_sign(S, cnt - 1) == 0) return false;
        int f[detail::KV];
        for (int i = 0; i < cnt; ++i) {
            int t = 0; for (int j = 0; j < cnt; ++j) if (j != i) f[t++] = S[j];
            if (inside(f, cnt - 2, S[i])) return false;
        }
        return true;
    }
    int support_mask(const int* s, int cnt) {
        if (cnt == 1) return 1;
        Key key = detail::mkkey(s, cnt);
        auto it = supports.find(key); if (it != supports.end()) return it->second;
        int found = 0;
        for (int sz = 2; sz <= cnt && !found; ++sz)
            for (int mask = 1; mask < (1 << cnt) && !found; ++mask) {
                if (__builtin_popcount(mask) != sz) continue;
                int S[detail::KV], t = 0; for (int i = 0; i < cnt; ++i) if (mask >> i & 1) S[t++] = s[i];
                bool ok = true;
                if (sz < cnt) {
                    if (det_sign(S, sz - 1) == 0) continue;
                    Orth<FD> O; O.build(X.data(), d, S, sz - 1);
                    for (int i = 0; i < cnt && ok; ++i) if (!(mask >> i & 1)) ok = inside_sign(O, S, sz - 1, s[i]) < 0;
                }
                if (ok && self_supported(S, sz)) found = mask;
            }
        if (!found) throw std::runtime_error("cech: internal error (no support)");
        supports.emplace(key, found);
        return found;
    }
    // squared radius (approximate) of the ball of S; returns false if S is too flat to trust it
    bool radius2(const int* S, int cnt, double& r2) {
        if (cnt == 1) { r2 = 0; return true; }
        ofd.build(X.data(), d, S, cnt - 1);
        if (!(ofd.det.v > 1e-8 * ofd.det.m)) return false;
        r2 = ofd.num4().v / (4 * ofd.det.v); return true;
    }
    // interior points of the ball of S: the least-priority one (or -1); first_only: stop at any one
    // recent blockers per depth of the clique search: tested first by the emptiness test of a candidate
    std::vector<int> hint[detail::KV + 1];
    int interior(const int* S, int cnt, bool first_only, std::vector<int>* hints = nullptr) {
        if (first_only && hints && !hints->empty()) {
            Orth<FD> O; O.build(X.data(), d, S, cnt - 1);
            for (size_t i = 0; i < hints->size(); ++i) {
                int x = (*hints)[i]; bool mine = false; for (int j = 0; j < cnt; ++j) if (S[j] == x) mine = true;
                if (!mine && inside_sign(O, S, cnt - 1, x) < 0) { st.hint_hits++; if (i) std::swap((*hints)[i], (*hints)[0]); return x; }
            }
        }
        st.ball_scans++;
        double r2; bool trust = radius2(S, cnt, r2);
        Orth<FD> O; O.build(X.data(), d, S, cnt - 1);
        int best = -1;
        auto test = [&](int x) {
            for (int i = 0; i < cnt; ++i) if (S[i] == x) return false;
            if (inside_sign(O, S, cnt - 1, x) < 0) { if (best < 0 || pri[x] < pri[best]) best = x; return true; }
            return false;
        };
        if (trust) {
            const double lim = 4 * r2 * (1 + 1e-6);
            int a = S[0];
            if (std::isfinite(thr) && lim > 4 * thr * thr * (1 + 1e-6) * (1 + 1e-6)) trust = false;   // list too short
            else {
                for (int64_t p = nbOff[a]; p < nbOff[a + 1] && nbD2[p] <= lim; ++p) if (test(nbIdx[p]) && first_only) return best;
                return best;
            }
        }
        for (int x = 0; x < n; ++x) if (test(x) && first_only) return best;
        return best;
    }
    int ball_m(const int* S, int cnt) {
        Key key = detail::mkkey(S, cnt);
        auto it = balls.find(key); if (it != balls.end()) return it->second.m;
        st.balls++;
        int m = interior(S, cnt, false);
        balls.emplace(key, Ball{m});
        return m;
    }

    // ---------------------------------------------------------------- pruning: the lens of a simplex
    // A face of a critical simplex of radius <= t lies on the boundary of an empty ball of radius <= t.
    // Every ball through σ of radius <= t contains the lens {y : pow(y) + 2 sqrt(t^2 - R'^2) |y_perp| < 0},
    // with R' the circumradius of σ in its affine hull, pow the power w.r.t. that ball and y_perp the part of
    // y - c' orthogonal to aff σ. A point in the lens (by a clear floating-point margin) rules σ out, with
    // all its cofaces. The decision is a filter: it only ever discards simplices that cannot extend.
    // frame of the current simplex of each size in the clique search: centre and radius of its circumball,
    // the span of its edge vectors, and s_low = max over interior points y of |pow(y)| / (2 |y_perp|)
    struct Frame { bool ok = false; int k = 0; double R2 = 0, smax = 0, slow = 0, det = 0; double adj[4][4]; std::vector<double> c, u; };
    Frame fr[detail::KV + 1];
    bool admissible(const int* s, int cnt) {
        Frame& F = fr[cnt]; F.ok = false;
        if (!std::isfinite(thr) || cnt < 2) return true;
        st.lens_tests++;
        Orth<FD>& O = ofd; O.build(X.data(), d, s, cnt - 1);
        const int k = cnt - 1;
        if (!(O.det.v > 1e-8 * O.det.m)) return true;            // too flat to judge: keep
        double mu[4] = {0, 0, 0, 0};
        for (int j = 0; j < k; ++j) { double z = 0; for (int l = 0; l < k; ++l) z += O.adj[j][l].v * O.G[l][l].v; mu[j] = z / (2 * O.det.v); }
        const double* A = P(s[0]);
        cbuf.assign(d, 0.0);
        for (int c = 0; c < d; ++c) { double z = A[c]; for (int j = 0; j < k; ++j) z += mu[j] * O.u[(size_t)j * d + c].v; cbuf[c] = z; }
        double R2 = 0; for (int c = 0; c < d; ++c) { double z = A[c] - cbuf[c]; R2 += z * z; }
        double T2 = thr * thr;
        if (R2 > T2 * (1 + 1e-9)) return false;
        const double smax = std::sqrt(std::max(0.0, T2 - R2));
        const double lim = 4 * R2 * (1 + 1e-6);
        const double tol = 1e-9 * (R2 + T2); double slow = 0;
        double yc[64]; std::vector<double> ybig; double* yv = d <= 64 ? yc : (ybig.resize(d), ybig.data());
        for (int64_t p = nbOff[s[0]]; p < nbOff[s[0] + 1] && nbD2[p] <= lim; ++p) {
            int y = nbIdx[p]; bool mine = false; for (int i = 0; i < cnt; ++i) if (s[i] == y) mine = true;
            if (mine) continue;
            const double* Y = P(y); double q2 = 0;
            for (int c = 0; c < d; ++c) { yv[c] = Y[c] - cbuf[c]; q2 += yv[c] * yv[c]; }
            double pw = q2 - R2;
            if (pw >= 0) continue;                               // outside the circumball: not in the lens
            // |y_perp|^2 = |y - c'|^2 - |projection onto span(u)|^2, via the Gram system
            double g[4] = {0, 0, 0, 0}, proj = 0;
            for (int j = 0; j < k; ++j) { double z = 0; for (int c = 0; c < d; ++c) z += O.u[(size_t)j * d + c].v * yv[c]; g[j] = z; }
            for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) proj += g[j] * O.adj[j][l].v * g[l];
            proj /= O.det.v;
            double perp = std::sqrt(std::max(0.0, q2 - proj));
            if (pw + 2 * smax * perp < -tol) return false;
            if (perp > 0) slow = std::max(slow, -pw / (2 * perp)); else slow = std::numeric_limits<double>::infinity();
        }
        F.ok = true; F.k = k; F.R2 = R2; F.smax = smax; F.slow = slow; F.det = O.det.v; F.c = cbuf;
        F.u.resize((size_t)k * d); for (size_t i = 0; i < F.u.size(); ++i) F.u[i] = O.u[i].v;
        for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) F.adj[j][l] = O.adj[j][l].v;
        return true;
    }
    // cheap necessary conditions for σ ∪ w (σ the current simplex of size cnt) to be critical: w outside the
    // circumball of σ, offset s_w >= s_low and R^2 = R'^2 + s_w^2 <= t^2 (floating point, with slack)
    bool may_be_critical(int cnt, int w) {
        const Frame& F = fr[cnt]; if (!F.ok) return true;
        const double* A = P(w); double q2 = 0, g[4] = {0, 0, 0, 0};
        double yc[64]; std::vector<double> ybig; double* yv = d <= 64 ? yc : (ybig.resize(d), ybig.data());
        for (int c = 0; c < d; ++c) { yv[c] = A[c] - F.c[c]; q2 += yv[c] * yv[c]; }
        const double pw = q2 - F.R2, tol = 1e-7 * (F.R2 + q2);
        if (pw < -tol) return false;                               // inside: its barycentric coordinate is <= 0
        double proj = 0;
        for (int j = 0; j < F.k; ++j) { double z = 0; for (int c = 0; c < d; ++c) z += F.u[(size_t)j * d + c] * yv[c]; g[j] = z; }
        for (int j = 0; j < F.k; ++j) for (int l = 0; l < F.k; ++l) proj += g[j] * F.adj[j][l] * g[l];
        proj /= F.det;
        const double perp = std::sqrt(std::max(0.0, q2 - proj));
        if (perp <= 0) return true;
        const double sw = pw / (2 * perp);
        if (sw < F.slow * (1 - 1e-7) - 1e-12 * std::sqrt(F.R2)) return false;
        if (sw > F.smax * (1 + 1e-7) + 1e-12 * std::sqrt(F.R2)) return false;
        return true;
    }

    // ---------------------------------------------------------------- critical cells
    double approx_r2(const int* s, int cnt) {
        double r2; if (radius2(s, cnt, r2)) return r2;
        detail::Scope sc; Orth<EX> O; O.build(X.data(), d, s, cnt - 1);
        return eapprox(O.num4().e) / (4 * eapprox(O.det.e));
    }
    void consider(const int* s, int cnt) {
        st.candidates[cnt - 1]++;
        if (cnt >= 3 && !self_supported(s, cnt)) return;
        if (std::isfinite(thr) && approx_r2(s, cnt) > thr * thr) return;
        std::vector<int>& H = hint[cnt];
        int y = interior(s, cnt, true, &H);
        if (y >= 0) {
            if (std::find(H.begin(), H.end(), y) == H.end()) { if (H.size() < 8) H.push_back(y); else H[7] = y; std::swap(H[7 < H.size() ? H.size() - 1 : 0], H[0]); }
            return;
        }
        Crit c; c.cnt = cnt; for (int i = 0; i < cnt; ++i) c.v[i] = s[i];
        crit[cnt - 1].push_back(c);
    }
    void enumerate(int topdim) {
        for (int i = 0; i < n; ++i) { Crit c; c.cnt = 1; c.v[0] = i; crit[0].push_back(c); }
        int s[detail::KV];
        std::vector<int32_t> cand[detail::KV];
        // cliques a < b < c < ... of the graph, by intersecting higher-neighbour lists
        std::function<void(int, const std::vector<int32_t>&)> grow = [&](int depth, const std::vector<int32_t>& common) {
            for (int32_t w : common) {
                s[depth] = w;
                if (may_be_critical(depth, w)) consider(s, depth + 1); else st.prefiltered++;
                if (depth + 1 <= topdim && admissible(s, depth + 1)) {
                    hint[depth + 2].clear();
                    std::vector<int32_t>& nx = cand[depth + 1]; nx.clear();
                    const int32_t* b = upIdx.data() + upOff[w]; const int32_t* e = upIdx.data() + upOff[w + 1];
                    std::set_intersection(common.begin(), common.end(), b, e, std::back_inserter(nx));
                    if (!nx.empty()) { std::vector<int32_t> keep = nx; grow(depth + 1, keep); }
                }
            }
        };
        if (topdim < 1) return;
        for (int a = 0; a < n; ++a) {
            s[0] = a; fr[1].ok = false; hint[2].clear();
            std::vector<int32_t> up(upIdx.begin() + upOff[a], upIdx.begin() + upOff[a + 1]);
            grow(1, up);
        }
        for (int k = 0; k <= topdim; ++k) st.critical[k] = crit[k].size();
    }

    // ---------------------------------------------------------------- exact order of the values
    static double eapprox(const detail::Exp& e) { double s = 0; for (int i = 0; i < e.n; ++i) s += e.p[i]; return s; }
    void exact_value(const Crit& c, EX& num, EX& den) {      // 4 R^2 = num / den, den > 0
        Orth<EX> O; O.build(X.data(), d, c.v, c.cnt - 1); num = O.num4(); den = O.det;
    }
    int cmp_exact(const Crit& a, const Crit& b) {
        detail::Scope s;
        EX na, da, nb, db; exact_value(a, na, da); exact_value(b, nb, db);
        return detail::esign((na * db - nb * da).e);
    }
    void order() {
        std::vector<std::pair<int, int>> all;
        for (int k = 1; k < 5; ++k) for (size_t i = 0; i < crit[k].size(); ++i) {
            Crit& c = crit[k][i]; double r2;
            if (!radius2(c.v, c.cnt, r2)) { detail::Scope sc; EX nm, dn; exact_value(c, nm, dn); r2 = eapprox(nm.e) / (4 * eapprox(dn.e)); }
            c.approx = r2; all.push_back({k, (int)i});
        }
        auto A = [&](const std::pair<int, int>& p) -> Crit& { return crit[p.first][p.second]; };
        std::sort(all.begin(), all.end(), [&](const std::pair<int, int>& x, const std::pair<int, int>& y) { return A(x).approx < A(y).approx; });
        for (size_t i = 0; i < all.size();) {
            size_t j = i + 1;
            while (j < all.size() && A(all[j]).approx <= A(all[j - 1]).approx * (1 + 1e-9) + 1e-300) ++j;
            if (j - i > 1) std::stable_sort(all.begin() + i, all.begin() + j, [&](const std::pair<int, int>& x, const std::pair<int, int>& y) { return cmp_exact(A(x), A(y)) < 0; });
            for (size_t a = i; a < j; ++a) {       // one double per exact value, nondecreasing
                double v = A(all[a]).approx;
                if (a > i && cmp_exact(A(all[a - 1]), A(all[a])) == 0) v = A(all[a - 1]).val;
                if (a > 0) v = std::max(v, A(all[a - 1]).val);
                A(all[a]).val = v;
            }
            i = j;
        }
        std::vector<Crit> sorted[5];
        for (auto& p : all) sorted[p.first].push_back(A(p));
        for (int k = 1; k < 5; ++k) crit[k].swap(sorted[k]);
        for (int k = 0; k < 5; ++k) {
            critId[k].reserve(crit[k].size() * 2);
            for (size_t i = 0; i < crit[k].size(); ++i) critId[k][detail::mkkey(crit[k][i].v, crit[k][i].cnt)] = (int)i;
        }
    }

    // ---------------------------------------------------------------- the gradient flow over Z
    const Chain& flow(const int* s, int cnt) {
        Key key = detail::mkkey(s, cnt);
        auto it = flows.find(key); if (it != flows.end()) return it->second;
        st.flow_cells++;
        int mask = support_mask(s, cnt);
        int S[detail::KV], sc = 0; for (int i = 0; i < cnt; ++i) if (mask >> i & 1) S[sc++] = s[i];
        int m = ball_m(S, sc);
        Chain res;
        if (m < 0) {
            auto c = critId[cnt - 1].find(key);
            if (c == critId[cnt - 1].end()) throw std::runtime_error("cech: internal error (a critical cell beyond the threshold)");
            res.push_back({c->second, 1});
        } else {
            bool upper = false; for (int i = 0; i < cnt; ++i) if (s[i] == m) upper = true;
            if (!upper) {
                int tau[detail::KV], tc = 0, pm = -1;
                for (int i = 0, ins = 0; i <= cnt; ++i) {
                    if (!ins && (i == cnt || s[i] > m)) { pm = tc; tau[tc++] = m; ins = 1; }
                    if (i < cnt) tau[tc++] = s[i];
                }
                std::unordered_map<int32_t, int64_t> acc;
                for (int iv = 0; iv < tc; ++iv) {
                    if (iv == pm) continue;
                    if (!(mask >> (iv < pm ? iv : iv - 1) & 1)) continue;   // faces keeping S and m are upper
                    int rho[detail::KV], rc = 0; for (int j = 0; j < tc; ++j) if (j != iv) rho[rc++] = tau[j];
                    const Chain& r = flow(rho, rc);
                    int64_t sg = (iv & 1) ? -1 : 1;
                    for (auto& e : r) acc[e.first] += sg * e.second;
                }
                int64_t inv = (pm & 1) ? -1 : 1;   // [τ:σ]
                for (auto& e : acc) if (e.second) res.push_back({e.first, -inv * e.second});
                std::sort(res.begin(), res.end());
            }
        }
        return flows.emplace(key, std::move(res)).first->second;
    }

    FilteredComplex assemble(int topdim, Scale scale) {
        auto val = [&](double r2) { return scale == Scale::Squared ? r2 : scale == Scale::Radius ? std::sqrt(r2) : 2 * std::sqrt(r2); };
        FilteredComplex C;
        std::vector<std::pair<int32_t, int64_t>> bd;
        std::vector<int32_t> cell[5];
        for (int v = 0; v < n; ++v) cell[0].push_back(C.add_cell(0, 0.0, bd));
        for (int k = 1; k <= topdim; ++k) {
            for (const Crit& c : crit[k]) {
                std::map<int32_t, int64_t> acc;
                for (int j = 0; j <= k; ++j) {
                    int f[detail::KV], t = 0; for (int i = 0; i <= k; ++i) if (i != j) f[t++] = c.v[i];
                    const Chain& ch = flow(f, k);
                    for (auto& e : ch) acc[e.first] += (j & 1) ? -e.second : e.second;
                }
                bd.clear(); double mx = 0;
                for (auto& e : acc) if (e.second) { int32_t id = cell[k - 1][e.first]; bd.push_back({id, e.second}); mx = std::max(mx, C.birth[id]); }
                cell[k].push_back(C.add_cell(k, std::max(val(c.val), mx), bd));
            }
        }
        return C;
    }
};

}  // namespace cechd
}  // namespace perseus
