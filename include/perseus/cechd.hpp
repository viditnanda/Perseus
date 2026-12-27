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
#include "deld.hpp"
#include "cech_cycles.hpp"
#include "cech_dense.hpp"
#include <queue>
#include <unordered_map>
#include <array>
#include <functional>
#include <type_traits>
#include <map>
#include <unordered_set>
#include <mutex>
#include <memory>
#include "ring.hpp"
#include "types.hpp"

namespace perseus {
namespace cechd {

using cech3::Scale;

constexpr int MAXV = 12;                 // the most vertices a cell can have: degrees up to MAXV - 2
constexpr int MAXDEG = MAXV - 2;

struct Stats {
    long long middle = 0;            // predicates settled by the double-double filter
    size_t input_points = 0, duplicates = 0; int dim = 0; double threshold = 0;
    size_t graph_edges = 0, delaunay_simplices = 0, faces[MAXV] = {}; long long face_tests = 0; double t_triangulate = 0;
    size_t candidates[MAXV] = {}, critical[MAXV] = {};
    long long predicates = 0, exact_fallbacks = 0, symbolic_decisions = 0, flow_cells = 0, balls = 0, ball_scans = 0, lens_tests = 0, prefiltered = 0, hint_hits = 0, columns = 0, column_adds = 0, exact_compares = 0, symbolic_compares = 0, generators = 0, deferred = 0, fast_supports = 0, pushes = 0, evaluations = 0, coflows = 0;
    double t_neighbors = 0, t_enumerate = 0, t_order = 0, t_morse = 0;
    bool delaunay_capped = false, dense = false;
};

namespace detail {
using namespace cech3::detail;
// numbers for the middle filter: a double-double with a magnitude bound. About 30 digits decide what plain
// doubles leave open for thin simplices, at a small fraction of the cost of exact expansions.
struct FQ { double h, l, m; };
inline FQ fq(double a, double b, double m) { double x, y; two_sum(a, b, x, y); return {x, y, m}; }
inline FQ operator+(const FQ& a, const FQ& b) { double s, e, t, f; two_sum(a.h, b.h, s, e); two_sum(a.l, b.l, t, f); FQ r = fq(s, e + t, 0); return fq(r.h, r.l + f, a.m + b.m); }
inline FQ operator-(const FQ& a, const FQ& b) { return a + FQ{-b.h, -b.l, b.m}; }
inline FQ operator*(const FQ& a, const FQ& b) { double p, e; two_prod(a.h, b.h, p, e); return fq(p, e + (a.h * b.l + a.l * b.h), a.m * b.m); }
inline FQ fdiv(const FQ& a, const FQ& b) { const double q1 = a.h / b.h; FQ r = a - b * FQ{q1, 0, 0}; const double q2 = r.h / b.h; r = r - b * FQ{q2, 0, 0}; FQ q = fq(q1, q2, 0); return fq(q.h, q.l + r.h / b.h, 0); }
}  // namespace detail
}  // namespace cechd
namespace cech3 { namespace detail {
template <> inline cechd::detail::FQ mkd<cechd::detail::FQ>(double a, double b) { double x, y; two_sum(a, -b, x, y); return {x, y, std::fabs(x)}; }
template <> inline cechd::detail::FQ one<cechd::detail::FQ>() { return {1, 0, 1}; }
template <> inline cechd::detail::FQ zero<cechd::detail::FQ>() { return {0, 0, 0}; }
}}
namespace cechd {
namespace detail {

// Everything that stores a simplex is a template on KV, the most vertices it can have. KV = 5 serves degrees up
// to 3 (the common case, with small keys); wider instances serve the rest.

template <class N, int M> N minor_det(const N (&G)[M][M], const int* r, const int* c, int m) {
    if (m == 0) return one<N>();
    if (m == 1) return G[r[0]][c[0]];
    if (m == 2) return G[r[0]][c[0]] * G[r[1]][c[1]] - G[r[0]][c[1]] * G[r[1]][c[0]];
    if (m > 3) {                             // subset recursion along the rows: m 2^(m-1) products
        std::vector<N> f((size_t)1 << m, zero<N>()); f[0] = one<N>();
        for (unsigned mask = 1; mask < (1u << m); ++mask) {
            const int row = __builtin_popcount(mask) - 1; int pos = 0; N acc = zero<N>();
            for (int j = 0; j < m; ++j) if (mask >> j & 1) { N t = G[r[row]][c[j]] * f[mask & ~(1u << j)]; acc = ((row + pos) & 1) ? acc - t : acc + t; ++pos; }
            f[mask] = acc;
        }
        return f[(1u << m) - 1];
    }
    N acc = zero<N>();
    for (int j = 0; j < m; ++j) {
        int cc[3], t = 0; for (int l = 0; l < m; ++l) if (l != j) cc[t++] = c[l];
        N term = G[r[0]][c[j]] * minor_det(G, r + 1, cc, m - 1);
        acc = (j & 1) ? acc - term : acc + term;
    }
    return acc;
}

// ortho-ball of σ = (v_0..v_k) in its affine hull, in R^d; see cech3.hpp Orth. F < 0 iff x strictly inside.
template <class N, int KV> struct OrthD {
    // edge vectors live in an inline buffer up to d = 24 (no allocation on the hot paths)
    struct UBuf { N inl[(KV - 1) * 24]; std::vector<N> big; N* p = inl; void resize(size_t m) { if (m > (KV - 1) * 24) { big.resize(m); p = big.data(); } else p = inl; } N& operator[](size_t i) { return p[i]; } const N& operator[](size_t i) const { return p[i]; } };
    int k = 0, d = 0; int v[KV]; N G[KV - 1][KV - 1], adj[KV - 1][KV - 1], det; UBuf u;
    bool fromDist = false;       // built from the squared-distance matrix (filtered predicates only; no u)
    OrthD() = default; OrthD(const OrthD&) = delete; OrthD& operator=(const OrthD&) = delete;
    void build(const double* X, int dd, const int* vs, int kk) {
        k = kk; d = dd; for (int i = 0; i <= k; ++i) v[i] = vs[i];
        if (std::is_same<N, FD>::value && dist_matrix()) { build_dist(); return; }
        fromDist = false;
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
            int r[KV], c[KV], a = 0, b = 0;
            for (int t = 0; t < k; ++t) { if (t != i) r[a++] = t; if (t != j) c[b++] = t; }
            N m = minor_det(G, r, c, k - 1);
            adj[j][i] = ((i + j) & 1) ? zero<N>() - m : m;
        }
        det = zero<N>(); for (int l = 0; l < k; ++l) det = det + G[0][l] * adj[l][0];
    }
    // In high dimension every filtered predicate is computed from pairwise squared distances, in O(k^2)
    // independently of d: G_jl = (D(v0,vj) + D(v0,vl) - D(vj,vl)) / 2, g_l = (D(v0,vl) + D(v0,x) - D(vl,x)) / 2.
    // An entry carries its own magnitude as error bound; rounding of D is far below the 1e-10 filter.
    static const double*& dist_matrix() { static thread_local const double* M = nullptr; return M; }
    static int& dist_n() { static thread_local int m = 0; return m; }
    static N dentry(int a, int b) { double z = dist_matrix()[(size_t)a * dist_n() + b]; N r; set_fd(r, z); return r; }
    static void set_fd(FD& r, double z) { r.v = z; r.m = std::fabs(z); }
    template <class M> static void set_fd(M&, double) {}
    static N half(const N& a) { N r = a; halve(r); return r; }
    static void halve(FD& r) { r.v *= 0.5; r.m *= 0.5; }
    template <class M> static void halve(M&) {}
    void build_dist() {
        fromDist = true;
        for (int j = 0; j < k; ++j) for (int l = j; l < k; ++l) {
            N z = (j == l) ? dentry(v[0], v[j + 1]) : half(dentry(v[0], v[j + 1]) + dentry(v[0], v[l + 1]) - dentry(v[j + 1], v[l + 1]));
            G[j][l] = z; G[l][j] = z;
        }
        finish();
    }
    void finish() {
        if (k == 0) { det = one<N>(); return; }
        if (k == 1) { adj[0][0] = one<N>(); det = G[0][0]; return; }
        for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j) {
            int r[KV], c[KV], a = 0, b = 0;
            for (int t = 0; t < k; ++t) { if (t != i) r[a++] = t; if (t != j) c[b++] = t; }
            N m = minor_det(G, r, c, k - 1);
            adj[j][i] = ((i + j) & 1) ? zero<N>() - m : m;
        }
        det = zero<N>(); for (int l = 0; l < k; ++l) det = det + G[0][l] * adj[l][0];
    }
    N F0(const double* X, int x, N* g) const {
        if (fromDist) {
            N yy = dentry(v[0], x);
            for (int l = 0; l < k; ++l) g[l] = half(dentry(v[0], v[l + 1]) + yy - dentry(v[l + 1], x));
            N t = zero<N>(); for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) t = t + g[j] * adj[j][l] * G[l][l];
            return det * yy - t;
        }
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

template <int KV> struct KeyT {
    std::array<int32_t, KV> v;
    bool operator==(const KeyT& o) const { return v == o.v; }
};
struct KeyHash {
    template <int KV> size_t operator()(const KeyT<KV>& k) const {
        uint64_t h = 0x9E3779B97F4A7C15ull;
        for (int x : k.v) { h ^= (uint64_t)(uint32_t)x; h *= 0xff51afd7ed558ccdull; h ^= h >> 32; }
        return (size_t)h;
    }
};
template <int KV> inline KeyT<KV> mkkey(const int* s, int cnt) { KeyT<KV> k; k.v.fill(-1); for (int i = 0; i < cnt; ++i) k.v[i] = s[i]; return k; }

typedef std::vector<std::pair<int32_t, int64_t>> Chain;   // critical cell id (within its dimension), coefficient
}  // namespace detail

struct BudgetExceeded : std::runtime_error { BudgetExceeded() : std::runtime_error("cech lazy: a column exceeded its budget") {} };

template <int KV_ = 5> class BuilderT {
    static constexpr int KV = KV_;                              // cells have at most KV vertices: degrees up to KV - 2
    using FD = detail::FD; using EX = detail::EX; using Key = detail::KeyT<KV>; using KeyHash = detail::KeyHash; using Chain = detail::Chain;
    template <class N> using Orth = detail::OrthD<N, KV>;

public:
    Stats st;
    typedef cechd::BudgetExceeded BudgetExceeded;
    long long columnBudget = -1;   // lazy engine, degree 1: evaluations one column may spend before giving up (-1: no limit)
    long long heapCap = -1;        // lazy engine, any degree: entries the heaps of one column may hold (-1: no limit)
    int threads = 1;               // for the dense enumeration
    int dense = std::getenv("CECH_DENSE") ? atoi(std::getenv("CECH_DENSE")) : 0;   // 1: always, -1: never, 0: by a guess of the cost
    bool dbg_ = std::getenv("CECH_DEBUG") != nullptr, dbg2_ = std::getenv("CECH_DEBUG2") != nullptr, colstats_ = std::getenv("CECH_COLSTATS") != nullptr;   // read once
    ~BuilderT() { if (!DM.empty() && Orth<FD>::dist_matrix() == DM.data()) Orth<FD>::dist_matrix() = nullptr; }

    // pts: n*d coordinates (row-major); t: radius threshold (infinity: none)
    // 'limit' (at least t): critical cells are looked for up to this radius at once where that is as cheap, so that complex_below(t')
    // can be asked for more, up to st.threshold
    FilteredComplex run(const std::vector<double>& pts, int dd, int maxdim, double t, Scale scale, double limit = -1) {
        if (dd < 1) throw std::invalid_argument("cech: dimension must be positive");
        if (pts.size() % (size_t)dd) throw std::invalid_argument("cech: coordinate count is not a multiple of the dimension");
        for (double v : pts) if (!std::isfinite(v)) throw std::invalid_argument("cech: non-finite coordinate");
        if (!(t >= 0)) throw std::invalid_argument("cech: threshold must be >= 0");
        d = dd; thr = t; st.dim = d; st.threshold = t;
        maxdim = std::max(0, std::min({maxdim, d - 1, KV - 2}));
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_;
        struct Restore { detail::Arena* a; ~Restore() { detail::arena() = a; } } restore{saved};
        prepare(pts);
        if (n == 0) return FilteredComplex();
        auto T0 = now(); neighbours(); topDim = maxdim + 1; sc_ = scale;
        if (limit > t && use_dense(maxdim + 1)) { thr = st.threshold = limit; neighbours(); } auto T1 = now(); st.t_neighbors = secs(T0, T1);
        enumerate(maxdim + 1); auto T2 = now(); st.t_enumerate = secs(T1, T2);
        order(); auto T3 = now(); st.t_order = secs(T2, T3);
        FilteredComplex C = assemble(maxdim + 1, scale, t < thr ? t : -1); st.t_morse = secs(T3, now());
        return C;
    }
    // after run(): the complex below another radius t <= st.threshold
    FilteredComplex complex_below(double t) {
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_; const double* savedM = Orth<FD>::dist_matrix(); const int savedN = Orth<FD>::dist_n();
        struct Restore { detail::Arena* a; const double* M; int N; ~Restore() { detail::arena() = a; Orth<FD>::dist_matrix() = M; Orth<FD>::dist_n() = N; } } restore{saved, savedM, savedN};
        if (!DM.empty()) { Orth<FD>::dist_matrix() = DM.data(); Orth<FD>::dist_n() = n; } else Orth<FD>::dist_matrix() = nullptr;
        const auto t0 = now(); FilteredComplex C = assemble(topDim, sc_, t < thr ? t : -1); st.t_morse += secs(t0, now()); return C;
    }

    // The Morse complex from an exact Delaunay triangulation: critical cells are the Delaunay faces (dim <=
    // maxdim + 1) that are self-supported with no link vertex strictly inside their ball; ball interiors are
    // searched in the Delaunay graph (restricted to a closed ball it is connected). No threshold. Returns false
    // in 'ok' if the points do not affinely span R^d (the caller then uses run()).
    // ok = false: the points do not affinely span R^d, or the triangulation would exceed maxCells cell slots
    // (then st.delaunay_capped is set); nothing is built
    FilteredComplex run_delaunay(const std::vector<double>& pts, int dd, int maxdim, Scale scale, bool& ok, size_t maxCells = 0) {
        if (dd > 31) throw std::invalid_argument("cech: the Delaunay route is for dimensions up to 31");
        d = dd; thr = std::numeric_limits<double>::infinity(); st.dim = d; st.threshold = thr;
        maxdim = std::max(0, std::min({maxdim, d - 1, KV - 2}));
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_;
        struct Restore { detail::Arena* a; ~Restore() { detail::arena() = a; } } restore{saved};
        Orth<FD>::dist_matrix() = nullptr;
        prepare(pts); ok = true;
        if (n == 0) return FilteredComplex();
        auto T0 = now();
        deld::Triangulation T; T.maxCells = maxCells;
        if (n < d + 1 || !T.build(X.data(), n, d)) { ok = false; st.delaunay_capped = T.capped; return FilteredComplex(); }
        st.delaunay_simplices = T.st.finite; st.t_triangulate = T.st.seconds;
        delMode = true;
        // Delaunay graph, from the stars (vertex -> incident finite simplices)
        std::vector<int64_t> sOff(n + 1, 0); std::vector<int32_t> sIdx;
        for (size_t t = 0; t < T.size(); ++t) if (T.alive[t] && T.finite((int)t)) for (int i = 0; i <= d; ++i) sOff[T.V[t * (d + 1) + i] + 1]++;
        for (int i = 0; i < n; ++i) sOff[i + 1] += sOff[i];
        sIdx.resize(sOff[n]); { std::vector<int64_t> pos(sOff.begin(), sOff.end() - 1); for (size_t t = 0; t < T.size(); ++t) if (T.alive[t] && T.finite((int)t)) for (int i = 0; i <= d; ++i) sIdx[pos[T.V[t * (d + 1) + i]]++] = (int32_t)t; }
        {
            std::vector<int> seen(n, -1); dOff.assign(n + 1, 0); dAdj.clear();
            for (int a = 0; a < n; ++a) {
                for (int64_t e = sOff[a]; e < sOff[a + 1]; ++e) { const int* v = &T.V[(size_t)sIdx[e] * (d + 1)]; for (int i = 0; i <= d; ++i) { int w = v[i]; if (w != a && seen[w] != a) { seen[w] = a; dAdj.push_back(w); } } }
                dOff[a + 1] = (int64_t)dAdj.size();
            }
            st.graph_edges = dAdj.size() / 2;
        }
        auto T1 = now(); st.t_neighbors = secs(T0, T1);
        // critical faces by local tests over the stars: a face is critical iff self-supported and no vertex
        // of its link lies strictly inside its ball. Each face is hashed once (packed key, open addressing);
        // its circumcentre and radius are cached on first sight, so later link vertices cost O(d) each, with
        // the exact predicate behind a relative filter.
        const int topdim = maxdim + 1;
        for (int i = 0; i < n; ++i) { Crit c; c.cnt = 1; c.v[0] = i; crit[0].push_back(c); }
        if (n >= (1 << 21)) throw std::runtime_error("cech: too many points for the Delaunay route");
        typedef std::array<uint64_t, (KV + 2) / 3> Pack;          // 21 bits per vertex, three to a word
        struct FaceTable {
            std::vector<Pack> k; std::vector<int32_t> rec; size_t mask = 0, used = 0;
            void init(size_t cap) { size_t m = 16; while (m < cap * 2) m <<= 1; Pack e; e.fill(~0ull); k.assign(m, e); rec.assign(m, -1); mask = m - 1; used = 0; }
            static uint64_t mix(uint64_t a, uint64_t b) { uint64_t h = a * 0x9E3779B97F4A7C15ull ^ (b + 0x632BE59BD9B4E019ull); h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 32; return h; }
            int32_t* find_or_add(const Pack& a, bool& added) {
                uint64_t h = a[0]; for (size_t w = 1; w < a.size(); ++w) h = mix(h, a[w]);
                size_t i = h & mask;
                while (k[i][0] != ~0ull) { if (k[i] == a) { added = false; return &rec[i]; } i = (i + 1) & mask; }
                k[i] = a; ++used; added = true; return &rec[i];
            }
        };
        auto pack = [](const int* v, int cnt, Pack& a) { a.fill(0); for (int i = 0; i < cnt; ++i) a[i / 3] |= ((uint64_t)v[i] + 1) << (21 * (i % 3)); };
        // stars: vertex -> finite top simplices (CSR); each face is handled in the star of its smallest vertex,
        // with a small table that is reset per vertex (cache-resident)
        std::vector<char> fstate; std::vector<double> fcen; std::vector<double> fr2; std::vector<int32_t> fkeyv; std::vector<signed char> fcnt;
        std::vector<FaceTable> tab(topdim + 1);
        int sub[KV];
        for (int a = 0; a < n; ++a) {
            size_t ns = (size_t)(sOff[a + 1] - sOff[a]); if (!ns) continue;
            for (int j = 1; j <= topdim; ++j) { double c = 1; for (int i = 0; i < j; ++i) c = c * (d - i) / (i + 1); tab[j].init((size_t)(ns * c / 2) + 16); }
            size_t base = fstate.size();
            for (int64_t e = sOff[a]; e < sOff[a + 1]; ++e) {
                const int* v = &T.V[(size_t)sIdx[e] * (d + 1)];
                // the vertices of the simplex greater than a (faces with smallest vertex a), and the others
                int up[32], nu = 0, sv[32]; for (int i = 0; i <= d; ++i) sv[i] = v[i]; std::sort(sv, sv + d + 1);
                for (int i = 0; i <= d; ++i) if (sv[i] > a) up[nu++] = sv[i];
                for (int j = 1; j <= topdim && j <= nu; ++j) {
                    // faces {a} ∪ (j-subset of up)
                    int idx[KV]; for (int i = 0; i < j; ++i) idx[i] = i;
                    while (true) {
                        sub[0] = a; for (int i = 0; i < j; ++i) sub[i + 1] = up[idx[i]];
                        Pack kp; pack(sub, j + 1, kp); bool added;
                        int32_t* r = tab[j].find_or_add(kp, added);
                        if (added) {
                            *r = (int32_t)fstate.size(); fstate.push_back(0); fcnt.push_back((signed char)(j + 1));
                            for (int i = 0; i <= j; ++i) fkeyv.push_back(sub[i]);
                            for (int i = j + 1; i < KV; ++i) fkeyv.push_back(-1);
                            Quick Q; const size_t o = fcen.size(); fcen.resize(o + d);
                            if (quick(sub, j + 1, Q) || quick_dd(sub, j + 1, Q)) { std::copy(Q.cen, Q.cen + d, &fcen[o]); fr2.push_back(Q.R2); }
                            else { fstate.back() = 2; fr2.push_back(0); }
                        }
                        const int fi = *r;
                        if (fstate[fi] != 1) {
                            for (int q = 0; q <= d; ++q) {
                                const int y = sv[q]; bool inF = false; for (int i = 0; i <= j; ++i) if (sub[i] == y) inF = true;
                                if (inF) continue;
                                int sg = 0;
                                if (fstate[fi] == 0) {
                                    const double* c = &fcen[(size_t)fi * d]; double qq = 0; for (int t2 = 0; t2 < d; ++t2) { double z = P(y)[t2] - c[t2]; qq += z * z; }
                                    double pw = qq - fr2[fi];
                                    if (std::fabs(pw) > 1e-8 * (qq + fr2[fi])) sg = pw < 0 ? -1 : 1;
                                }
                                if (!sg) { st.face_tests++; sg = inside(sub, j, y) ? -1 : 1; }
                                if (sg < 0) { fstate[fi] = 1; break; }
                            }
                        }
                        int i = j - 1; while (i >= 0 && idx[i] == nu - j + i) --i;
                        if (i < 0) break;
                        ++idx[i]; for (int l = i + 1; l < j; ++l) idx[l] = idx[l - 1] + 1;
                    }
                }
            }
            // compact: keep only the faces of this star that are still open (crowded ones are done)
            size_t w = base;
            for (size_t fi = base; fi < fstate.size(); ++fi) {
                if (fstate[fi] == 1) continue;
                if (w != fi) { fstate[w] = fstate[fi]; fcnt[w] = fcnt[fi]; std::copy(&fkeyv[fi * KV], &fkeyv[fi * KV] + KV, &fkeyv[w * KV]); }
                ++w;
            }
            for (int j = 1; j <= topdim; ++j) st.faces[j] += tab[j].used;
            fstate.resize(w); fcnt.resize(w); fkeyv.resize(w * KV); fcen.resize(w * d); fr2.resize(w);
        }
        for (size_t fi = 0; fi < fstate.size(); ++fi) {
            if (fstate[fi] == 1) continue;
            int cnt = fcnt[fi]; const int* fv = &fkeyv[fi * KV];
            st.candidates[cnt - 1]++;
            if (cnt >= 3 && !self_supported(fv, cnt)) continue;
            Crit c; c.cnt = cnt; for (int i = 0; i < cnt; ++i) c.v[i] = fv[i];
            crit[cnt - 1].push_back(c);
        }
        for (int k = 0; k <= topdim; ++k) st.critical[k] = crit[k].size();
        auto T2 = now(); st.t_enumerate = secs(T1, T2);
        order(); auto T3 = now(); st.t_order = secs(T2, T3);
        FilteredComplex C = assemble(topdim, scale); st.t_morse = secs(T3, now());
        return C;
    }

    // ---------------------------------------------------------------- lazy persistent cohomology (prototype, F_2)
    // Columns are the critical k-cells (k <= maxdim, after clearing); their coboundaries in the full Čech
    // complex are generated lazily in filtration order. A (k+1)-simplex entry whose ball has interior points
    // is reduced by the gradient pair it belongs to (an apparent pair): the upper half τ = σ ∪ m is replaced
    // by δσ; lower halves cancel. Critical entries are pivots or are reduced by an earlier column.
    typedef std::vector<std::vector<std::pair<double, double>>> Bars;
    typedef std::vector<std::array<int32_t, KV>> LazyClear;    // sorted simplices (vertex lists, -1 padded)
    // the input, its neighbourhoods and the critical cells of dimension <= maxdim below t
    int lazy_prepare(const std::vector<double>& pts, int dd, int maxdim, double t) {
        d = dd; thr = t; st.dim = d; st.threshold = t;
        maxdim = std::max(0, std::min({maxdim, d - 1, KV - 2}));
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_;
        struct Restore { detail::Arena* a; ~Restore() { detail::arena() = a; } } restore{saved};
        prepare(pts); lzMax = maxdim;
        if (n == 0) return maxdim;
        auto T0 = now(); neighbours(); auto T1 = now(); st.t_neighbors = secs(T0, T1);
        enumerate(std::max(1, maxdim)); auto T2 = now(); st.t_enumerate = secs(T1, T2);      // H_0 needs the edges
        order(); st.t_order = secs(T2, now());
        return maxdim;
    }
    int lazy_maxdim() const { return lzMax; }
    // the critical cells of dimension k found, by their vertices (indices of the distinct points in lexicographic order)
    std::vector<std::vector<int>> critical_cells(int k) const { std::vector<std::vector<int>> r; for (const Crit& c : crit[k]) r.emplace_back(c.v, c.v + c.cnt); std::sort(r.begin(), r.end()); return r; }
    // the largest squared radius of a critical cell of dimension <= maxdim below the threshold (after lazy_prepare)
    double max_critical_r2() const { double m = 0; for (int k = 0; k <= lzMax && k < KV; ++k) for (const Crit& c : crit[k]) m = std::max(m, c.val); return m; }
    // degrees kmin..kmax over any Ring (ring.hpp), in the form the certification expects (types.hpp: BRun)
    template <class R>
    BRun<LazyClear> lazy_run(const R& ring, int kmin, int kmax, const LazyClear* cleared_in, Scale scale) {
        typedef typename R::T T;
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_;
        const double* savedM = Orth<FD>::dist_matrix(); int savedN = Orth<FD>::dist_n();
        if (!DM.empty()) { Orth<FD>::dist_matrix() = DM.data(); Orth<FD>::dist_n() = n; }
        struct Restore { detail::Arena* a; const double* M; int N; ~Restore() { detail::arena() = a; Orth<FD>::dist_matrix() = M; Orth<FD>::dist_n() = N; } } restore{saved, savedM, savedN};
        auto val = [&](double r2) { return scale.value(r2); };
        const double INF = std::numeric_limits<double>::infinity();
        BRun<LazyClear> out; out.kmin = kmin;
        kmax = std::min(kmax, lzMax);
        out.bars.assign(kmax + 1, {}); out.clear_out.assign(kmax + 1, {});
        for (int l = 0; l < R::lanes; ++l) out.moduli.push_back(ring.modulus(l));
        if (n == 0) return out;
        auto T3 = now();
        LazyClear cleared;
        if (kmin == 0) {     // degree 0: union-find over the critical edges
            std::vector<int> uf(n); std::iota(uf.begin(), uf.end(), 0);
            auto find = [&](int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; };
            int comps = n;
            for (const Crit& e : crit[1]) {
                int a = find(e.v[0]), b = find(e.v[1]);
                if (a != b) { uf[a] = b; --comps; if (val(e.val) > 0) out.bars[0].push_back({0.0, val(e.val)}); cleared.push_back(detail::mkkey<KV>(e.v, 2).v); }
            }
            for (int i = 0; i < comps; ++i) out.bars[0].push_back({0.0, INF});
            std::sort(out.bars[0].begin(), out.bars[0].end()); std::sort(cleared.begin(), cleared.end());
            out.clear_out[0] = cleared;
        } else if (cleared_in) cleared = *cleared_in;
        std::vector<T> pool; std::vector<std::pair<Key, int>> gk; std::vector<T> gc;
        for (int k = std::max(1, kmin); k <= kmax; ++k) {
            std::unordered_map<Key, std::pair<int, T>, KeyHash> pivotOf;      // (k+1)-cell -> (column, inverse pivot)
            std::unordered_map<int, std::vector<std::pair<int, T>>> V;         // column -> its reduction (critical k-cells)
            LazyClear nextCleared; long long cols = 0; coflowsDeg = 0;
            for (int ci = (int)crit[k].size() - 1; ci >= 0; --ci) {
                const Crit& c = crit[k][ci];
                if (std::binary_search(cleared.begin(), cleared.end(), detail::mkkey<KV>(c.v, c.cnt).v)) continue;
                st.columns++; cols++; out.columns++;
                const long long ev0 = st.evaluations;
                std::vector<std::pair<int, T>> Vc{{ci, ring.one()}};
                heap.clear(); pool.clear(); pool.push_back(ring.one());
                push_coboundary(c.v, c.cnt, c.approx, 0);
                bool paired = false;
                while (!heap.empty()) {
                    if (columnBudget > 0 && st.evaluations - ev0 > columnBudget) throw BudgetExceeded();
                    if (heapCap > 0 && (long long)(heapE.h.size() + heapU.h.size()) > heapCap) throw BudgetExceeded();
                    if (!next_group()) continue;
                    combine(ring, pool, gk, gc);
                    if (gk.empty()) continue;
                    int sc = gsupCnt; int m = ball_m(gsup.v.data(), sc);
                    if (m < 0) {
                        if (gk.size() != 1 || sc != k + 2) throw std::runtime_error("cech lazy: critical group malformed");
                        Key tk = detail::mkkey<KV>(gsup.v.data(), sc);
                        const T cv = gc[0];
                        auto it = pivotOf.find(tk);
                        if (it == pivotOf.end()) {
                            if (ring.partly_zero(cv)) out.unlucky = true;
                            const double bd = val(c.val), dd = std::max(bd, val(precise_r2(gsup.v.data(), sc)));   // as order() values cells
                            if (!ring.is_pm1(cv)) { Pivot pv; pv.k = k; pv.key = (uint64_t)ci; pv.birth = bd; pv.death = dd; ring.store(cv, pv); out.nonunit.push_back(std::move(pv)); }
                            pivotOf.emplace(tk, std::make_pair(ci, ring.inv(cv)));
                            std::sort(Vc.begin(), Vc.end(), [](const std::pair<int, T>& x, const std::pair<int, T>& y) { return x.first < y.first; });
                            std::vector<std::pair<int, T>> mv;
                            for (size_t a = 0; a < Vc.size();) { size_t b = a; T s2 = ring.zero(); while (b < Vc.size() && Vc[b].first == Vc[a].first) s2 = ring.add(s2, Vc[b++].second); if (!ring.is_zero(s2)) mv.push_back({Vc[a].first, s2}); a = b; }
                            V.emplace(ci, std::move(mv));
                            nextCleared.push_back(tk.v);
                            if (dd > bd) out.bars[k].push_back({bd, dd});
                            paired = true; break;
                        }
                        // add a multiple of the earlier column; the group entry cancels against its pivot
                        const T factor = ring.neg(ring.mul(cv, it->second.second));
                        for (const auto& ov : V[it->second.first]) {
                            T f2 = ring.mul(factor, ov.second); Vc.push_back({ov.first, f2});
                            pool.push_back(f2); const Crit& oc = crit[k][ov.first]; push_coboundary(oc.v, oc.cnt, oc.approx, (int32_t)pool.size() - 1);
                        }
                        pool.push_back(cv);
                        heap_push_entry(gk[0].first, gk[0].second, gr2, gsup, gsupCnt, true, (int32_t)pool.size() - 1, 1);
                        st.column_adds++; out.additions++;
                        continue;
                    }
                    reduce_interval(ring, pool, m, k, gk, gc);
                }
                if (!paired) out.bars[k].push_back({val(c.val), INF});
            }
            // the matrix reduced in degree k has at most cols + coflows columns (critical cells and the gradient
            // partners whose coboundaries were added), and every row (a (k+1)-simplex) has k+2 entries ±1
            const double s2 = (double)(cols + coflowsDeg);
            out.note_bound(k, s2 * 0.5 * std::log2((double)k + 2), s2);
            std::sort(out.bars[k].begin(), out.bars[k].end());
            std::sort(nextCleared.begin(), nextCleared.end());
            out.clear_out[k] = nextCleared; cleared.swap(nextCleared);
        }
        st.t_morse += secs(T3, now());
        return out;
    }
    // F_2, all degrees (squared radii): the prototype interface
    Bars lazy_f2(const std::vector<double>& pts, int dd, int maxdim, double t) {
        int md = lazy_prepare(pts, dd, maxdim, t);
        Bars bars(md + 1);
        if (n == 0) return bars;
        BRun<LazyClear> r = lazy_run(GF2(), 0, md, nullptr, Scale::Squared);
        for (int k = 0; k <= md; ++k) for (auto& b : r.bars[k]) bars[k].push_back({b.birth, b.death});
        return bars;
    }

private:
    detail::Arena arena_;
    int n = 0, d = 0; double thr = 0; int lzMax = 0;
    std::vector<double> X;              // deduplicated, in lexicographic order: the rank of point i is i
    std::vector<uint32_t> pri;          // fixed random priorities (canonical interior points)
    std::vector<int64_t> nbOff; std::vector<int32_t> nbIdx; std::vector<double> nbD2;   // neighbours by distance
    std::vector<int64_t> upOff; std::vector<int32_t> upIdx;                             // higher neighbours by index
    struct Crit { int cnt; int v[KV]; double approx; double val; };
    std::vector<Crit> crit[KV];
    std::unordered_map<Key, int, KeyHash> critId[KV];
    struct Ball { int m; };             // least-priority interior point, -1 if empty
    std::unordered_map<Key, Ball, KeyHash> balls;
    std::unordered_map<Key, int, KeyHash> supports;   // simplex -> support mask
    std::unordered_map<Key, Chain, KeyHash> flows;
    Orth<FD> ofd; std::vector<FD> gfd; std::vector<double> cbuf;
    bool delMode = false; std::vector<int64_t> dOff; std::vector<int32_t> dAdj; std::vector<unsigned> vis; unsigned visStamp = 0; std::vector<int> bfsq;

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
    std::vector<double> DM;      // squared distances, in high dimension (predicates in O(k^2), independent of d)
    void distance_matrix() {
        Orth<FD>::dist_matrix() = nullptr;
        if (d < 16 || (size_t)n > 8000) return;
        DM.assign((size_t)n * n, 0.0);
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) { double s2 = 0; const double* a = P(i); const double* b = P(j); for (int c = 0; c < d; ++c) { double z = a[c] - b[c]; s2 += z * z; } DM[(size_t)i * n + j] = DM[(size_t)j * n + i] = s2; }
        Orth<FD>::dist_matrix() = DM.data(); Orth<FD>::dist_n() = n;
    }
    void neighbours() {
        distance_matrix();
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
    static constexpr double FILTER = 1e-10, FILTER2 = 1e-26;     // relative to the sum of absolute values
    // Approximate squared radii (radius2, quick, quick_dd) are good to 5e-10, relatively. Two of them that differ by less than
    // VTOL are compared exactly; EDGE is the slack at the threshold.
    static constexpr double VTOL = 1.5e-9, EDGE = 4e-9;
    template <class N> int decide(const Orth<N>& O, const N* g, int x) {    // F0 == 0: the perturbation decides
        std::pair<int, N> co[KV + 1]; int nc = 0; co[nc++] = {x, O.det};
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
        {
            Orth<detail::FQ> O; O.build(X.data(), d, vs, k); detail::FQ g[KV]; const detail::FQ F = O.F0(X.data(), x, g);
            if (std::fabs(F.h) > FILTER2 * F.m) { st.middle++; return F.h < 0 ? -1 : 1; }
        }
        detail::Scope s; st.exact_fallbacks++;
        Orth<EX> O; O.build(X.data(), d, vs, k); EX g[KV]; EX F = O.F0(X.data(), x, g);
        int sg = detail::esign(F.e); if (sg) return sg;
        st.symbolic_decisions++;
        return decide(O, g, x);
    }
    // sign of F for x and the ball of vs[0..k] (negative: strictly inside); the Orth must be built for vs
    int inside_sign(const Orth<FD>& O, const int* vs, int k, int x) {
        st.predicates++;
        FD g[KV]; FD f = O.F0(X.data(), x, g);
        if (std::fabs(f.v) > FILTER * f.m) return f.v < 0 ? -1 : 1;
        return inside_exact(vs, k, x);
    }
    bool inside(const int* vs, int k, int x) { Orth<FD> O; O.build(X.data(), d, vs, k); return inside_sign(O, vs, k, x) < 0; }
    int det_sign(const int* vs, int k) {     // sign of the Gram determinant: 0 iff affinely dependent
        Orth<FD> O; O.build(X.data(), d, vs, k);
        if (std::fabs(O.det.v) > FILTER * O.det.m) return O.det.v > 0 ? 1 : -1;
        { Orth<detail::FQ> Q; Q.build(X.data(), d, vs, k); if (std::fabs(Q.det.h) > FILTER2 * Q.det.m) { st.middle++; return Q.det.h > 0 ? 1 : -1; } }
        detail::Scope s; st.exact_fallbacks++;
        Orth<EX> E; E.build(X.data(), d, vs, k); return detail::esign(E.det.e);
    }
    // The circumball of an affinely independent set in plain floating point (Cholesky of the Gram matrix): centre,
    // squared radius and barycentric coordinates of the centre, with an error bound from the residual. Let ρ bound
    // | |v_i - c|^2 - R^2 | for the computed centre c. The true centre is c + δ with 2 u_j·δ = O(ρ), so
    // |δ| <= sqrt(k) ρ / σ, where σ^2 is the least eigenvalue of the Gram matrix; and for a correlation matrix C the
    // least eigenvalue is at least det C ((k-1)/k)^(k-1) > det C / e. ok only when the resulting errors are well
    // below the margin of 1e-8 with which the tests below decide; they leave the rest to the predicates. Costs O(k^2 d), against k^3 2^k products with error bounds.
    struct Quick {
        bool ok = false; int k = 0; double cen[64], R2 = 0, lam[KV];
        // -1 clearly inside, 1 clearly outside, 0 unclear
        int side(const double* y, int d) const { double q = 0; for (int c = 0; c < d; ++c) { const double z = y[c] - cen[c]; q += z * z; } const double pw = q - R2; return std::fabs(pw) > 1e-8 * (q + R2) ? (pw < 0 ? -1 : 1) : 0; }
        // 1: the centre is clearly inside the simplex (it is its own support); -1: clearly not; 0 unclear
        int centred() const { double m = 0; for (int i = 0; i <= k; ++i) m = std::max(m, std::fabs(lam[i])); int r = 1; for (int i = 0; i <= k; ++i) { if (lam[i] < -1e-8 * m) return -1; if (lam[i] < 1e-8 * m) r = 0; } return r; }
    };
    bool quick(const int* s, int cnt, Quick& Q) const {
        Q.ok = false; Q.k = cnt - 1; const int k = cnt - 1; if (d > 64 || k < 1) return false;
        double u[KV][64], G[KV][KV], z[KV], cond = 1, least = std::numeric_limits<double>::infinity(); const double* A = P(s[0]);
        for (int j = 0; j < k; ++j) { const double* B = P(s[j + 1]); for (int c = 0; c < d; ++c) u[j][c] = B[c] - A[c]; }
        for (int j = 0; j < k; ++j) for (int l = 0; l <= j; ++l) { double t = 0; for (int c = 0; c < d; ++c) t += u[j][c] * u[l][c]; G[j][l] = t; }
        for (int j = 0; j < k; ++j) z[j] = G[j][j] / 2;
        for (int j = 0; j < k; ++j) {
            const double g = G[j][j];
            for (int l = 0; l <= j; ++l) { double t = G[j][l]; for (int i = 0; i < l; ++i) t -= G[j][i] * G[l][i]; if (l < j) G[j][l] = t / G[l][l]; else { cond *= t / g; least = std::min(least, g); if (!(cond > 1e-13)) return false; G[j][j] = std::sqrt(t); } }
        }
        for (int j = 0; j < k; ++j) { double t = z[j]; for (int i = 0; i < j; ++i) t -= G[j][i] * z[i]; z[j] = t / G[j][j]; }
        for (int j = k; j-- > 0;) { double t = z[j]; for (int i = j + 1; i < k; ++i) t -= G[i][j] * z[i]; z[j] = t / G[j][j]; }
        double sum = 0; for (int j = 0; j < k; ++j) { Q.lam[j + 1] = z[j]; sum += z[j]; } Q.lam[0] = 1 - sum;
        for (int c = 0; c < d; ++c) { double t = A[c]; for (int j = 0; j < k; ++j) t += z[j] * u[j][c]; Q.cen[c] = t; }
        double r[KV], mean = 0; for (int i = 0; i <= k; ++i) { const double* V = P(s[i]); double q = 0; for (int c = 0; c < d; ++c) { const double y = V[c] - Q.cen[c]; q += y * y; } r[i] = q; mean += q; }
        mean /= cnt; double rho = 0, big = 0; for (int i = 0; i <= k; ++i) rho = std::max(rho, std::fabs(r[i] - mean));
        for (int c = 0; c < d; ++c) big = std::max({big, std::fabs(A[c]), std::fabs(Q.cen[c])});
        const double R = std::sqrt(mean); rho += 1e-15 * d * R * (R + big);                    // the rounding of r itself
        const double sg = std::sqrt(least * cond / 2.72), dl = std::sqrt((double)k) * rho / sg;    // |δ| <= dl
        double lm = 0; for (int i = 0; i <= k; ++i) lm = std::max(lm, std::fabs(Q.lam[i]));
        if (!(4 * dl <= 1e-9 * R && k * dl / sg <= 1e-9 * lm)) return false;
        Q.R2 = mean; return Q.ok = true;
    }
    // the same solved in double-double (LDL^T), for thin sets that 'quick' refuses: the solution and its residual are
    // good to about 1e-28, so only the final rounding of the centre to double counts
    bool quick_dd(const int* s, int cnt, Quick& Q) const {
        typedef detail::FQ F; Q.ok = false; Q.k = cnt - 1; const int k = cnt - 1; if (d > 64 || k < 1) return false;
        F u[KV][64], G[KV][KV], z[KV]; const double* A = P(s[0]); double cond = 1, least = std::numeric_limits<double>::infinity();
        for (int j = 0; j < k; ++j) { const double* B = P(s[j + 1]); for (int c = 0; c < d; ++c) u[j][c] = detail::mkd<F>(B[c], A[c]); }
        for (int j = 0; j < k; ++j) for (int l = 0; l <= j; ++l) { F t{0, 0, 0}; for (int c = 0; c < d; ++c) t = t + u[j][c] * u[l][c]; G[j][l] = t; }
        for (int j = 0; j < k; ++j) z[j] = {G[j][j].h / 2, G[j][j].l / 2, 0};
        for (int j = 0; j < k; ++j) {                             // G[j][l], l < j, becomes L D; the diagonal D
            const double g = G[j][j].h; F t = G[j][j];
            for (int l = 0; l < j; ++l) { F w = G[j][l]; for (int i = 0; i < l; ++i) w = w - detail::fdiv(G[j][i] * G[l][i], G[i][i]); G[j][l] = w; t = t - detail::fdiv(w * w, G[l][l]); }
            cond *= t.h / g; least = std::min(least, g); if (!(cond > 1e-24)) return false;
            G[j][j] = t;
        }
        for (int j = 0; j < k; ++j) for (int i = 0; i < j; ++i) z[j] = z[j] - detail::fdiv(G[j][i] * z[i], G[i][i]);
        for (int j = k; j-- > 0;) { F t = z[j]; for (int i = j + 1; i < k; ++i) t = t - G[i][j] * z[i]; z[j] = detail::fdiv(t, G[j][j]); }
        F sum{1, 0, 0}; for (int j = 0; j < k; ++j) { sum = sum - z[j]; Q.lam[j + 1] = z[j].h; } Q.lam[0] = sum.h;
        F cv[64]; double big = 0;                                // centre - v_0
        for (int c = 0; c < d; ++c) { F t{0, 0, 0}; for (int j = 0; j < k; ++j) t = t + z[j] * u[j][c]; cv[c] = t; const F w = t + F{A[c], 0, 0}; Q.cen[c] = w.h; big = std::max({big, std::fabs(A[c]), std::fabs(w.h)}); }
        double rho = 0; F r0{0, 0, 0};
        for (int i = 0; i <= k; ++i) { F q{0, 0, 0}; for (int c = 0; c < d; ++c) { const F y = i ? u[i - 1][c] - cv[c] : cv[c]; q = q + y * y; } if (!i) r0 = q; else rho = std::max(rho, std::fabs((q - r0).h)); }
        const double R = std::sqrt(r0.h); rho += 1e-29 * d * r0.h;
        const double sg = std::sqrt(least * cond / 2.72), dl = std::sqrt((double)k) * rho / sg;
        double lm = 0; for (int i = 0; i <= k; ++i) lm = std::max(lm, std::fabs(Q.lam[i]));
        if (!(4 * (dl + 3e-16 * std::sqrt((double)d) * big) <= 1e-9 * R && k * dl / sg <= 1e-9 * lm)) return false;
        Q.R2 = r0.h; return Q.ok = true;
    }
    // the support of s by those tests (0: not clear). Vertices the centre is on the wrong side of are dropped, and
    // the result is confirmed: it is its own support and every other vertex is strictly inside its ball.
    int quick_support(const int* s, int cnt) const {
        int S[KV], id[KV], m = cnt; for (int i = 0; i < cnt; ++i) { S[i] = s[i]; id[i] = i; }
        Quick Q;
        while (m >= 2) {
            if (!quick(S, m, Q) && !quick_dd(S, m, Q)) return 0;
            const int c = Q.centred();
            if (c > 0) {
                int mask = 0; for (int i = 0; i < m; ++i) mask |= 1 << id[i];
                for (int i = 0; i < cnt; ++i) if (!(mask >> i & 1) && Q.side(P(s[i]), d) >= 0) return 0;
                return mask;
            }
            if (c == 0) return 0;
            int w = 0; for (int i = 1; i < m; ++i) if (Q.lam[i] < Q.lam[w]) w = i;
            for (int i = w; i + 1 < m; ++i) { S[i] = S[i + 1]; id[i] = id[i + 1]; } --m;
        }
        return 0;
    }
    // S is its own support: affinely independent and no vertex strictly inside the ball of the opposite facet
    bool self_supported(const int* S, int cnt) {
        if (cnt <= 2) return true;
        { Quick Q; if (quick(S, cnt, Q) || quick_dd(S, cnt, Q)) { const int c = Q.centred(); if (c) return c > 0; } }
        if (det_sign(S, cnt - 1) == 0) return false;
        int f[KV];
        for (int i = 0; i < cnt; ++i) {
            int t = 0; for (int j = 0; j < cnt; ++j) if (j != i) f[t++] = S[j];
            if (inside(f, cnt - 2, S[i])) return false;
        }
        return true;
    }
    int support_mask(const int* s, int cnt) {
        if (cnt == 1) return 1;
        Key key = detail::mkkey<KV>(s, cnt);
        auto it = supports.find(key); if (it != supports.end()) return it->second;
        int found = cnt >= 3 ? quick_support(s, cnt) : 0;
        for (int sz = 2; sz <= cnt && !found; ++sz)
            for (int mask = 1; mask < (1 << cnt) && !found; ++mask) {
                if (__builtin_popcount(mask) != sz) continue;
                int S[KV], t = 0; for (int i = 0; i < cnt; ++i) if (mask >> i & 1) S[t++] = s[i];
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
        if (!(ofd.det.v > 1e-5 * ofd.det.m)) { Quick Q; if (!quick(S, cnt, Q) && !quick_dd(S, cnt, Q)) return false; r2 = Q.R2; return true; }     // good to 5e-10
        r2 = ofd.num4().v / (4 * ofd.det.v); return true;
    }
    // interior points of the ball of S: the least-priority one (or -1); first_only: stop at any one
    // recent blockers per depth of the clique search: tested first by the emptiness test of a candidate
    std::vector<int> hint[KV + 1];
    int interior(const int* S, int cnt, bool first_only, std::vector<int>* hints = nullptr) {
        if (first_only && hints && !hints->empty()) {
            Orth<FD> O; O.build(X.data(), d, S, cnt - 1);
            for (size_t i = 0; i < hints->size(); ++i) {
                int x = (*hints)[i]; bool mine = false; for (int j = 0; j < cnt; ++j) if (S[j] == x) mine = true;
                if (!mine && inside_sign(O, S, cnt - 1, x) < 0) { st.hint_hits++; if (i) std::swap((*hints)[i], (*hints)[0]); return x; }
            }
        }
        st.ball_scans++;
        if (delMode) {      // breadth-first search in the Delaunay graph through the closed ball
            Quick Q; if (cnt >= 2 && !quick(S, cnt, Q)) quick_dd(S, cnt, Q);
            Orth<FD> O; bool built = false;                       // the predicate, only when it is needed
            auto in_ball = [&](int w) {
                if (Q.ok) { const int t = Q.side(P(w), d); if (t) return t < 0; }
                if (!built) { O.build(X.data(), d, S, cnt - 1); built = true; }
                return inside_sign(O, S, cnt - 1, w) < 0;
            };
            if (vis.size() < (size_t)n) vis.assign(n, 0);
            if (++visStamp == 0) { std::fill(vis.begin(), vis.end(), 0); visStamp = 1; }
            bfsq.clear(); for (int i = 0; i < cnt; ++i) { vis[S[i]] = visStamp; bfsq.push_back(S[i]); }
            int best = -1;
            for (size_t h = 0; h < bfsq.size(); ++h) {
                int u = bfsq[h];
                for (int64_t e = dOff[u]; e < dOff[u + 1]; ++e) {
                    int w = dAdj[e]; if (vis[w] == visStamp) continue; vis[w] = visStamp;
                    if (in_ball(w)) {
                        if (best < 0 || pri[w] < pri[best]) best = w;
                        if (first_only) return best;
                        bfsq.push_back(w);
                    }
                }
            }
            return best;
        }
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
        Key key = detail::mkkey<KV>(S, cnt);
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
    struct Frame { bool ok = false; int k = 0, v0 = 0; double R2 = 0, smax = 0, slow = 0, det = 0, rel = 0; double adj[KV - 1][KV - 1]; std::vector<double> c, u; };     // c: relative to the point v0
    Frame fr[KV + 1];
    bool admissible(const int* s, int cnt) {
        Frame& F = fr[cnt]; F.ok = false;
        if (!std::isfinite(thr) || cnt < 2 || !DM.empty()) return true;
        st.lens_tests++;
        Orth<FD>& O = ofd; O.build(X.data(), d, s, cnt - 1);
        const int k = cnt - 1;
        if (!(O.det.v > 1e-8 * O.det.m)) return true;            // too flat to judge: keep
        // R2, pw and |y_perp|^2 below come out of a linear system of condition about det.m / det.v; their errors are at most
        // rel (R2 + |y - c'|^2). y_perp is small for a point near the flat of σ, and then mostly error: every test takes the
        // end of the interval that favours the simplex.
        const double rel = 1e-14 * O.det.m / O.det.v;
        double mu[KV] = {};
        for (int j = 0; j < k; ++j) { double z = 0; for (int l = 0; l < k; ++l) z += O.adj[j][l].v * O.G[l][l].v; mu[j] = z / (2 * O.det.v); }
        const double* A = P(s[0]);
        cbuf.assign(d, 0.0);
        for (int c = 0; c < d; ++c) { double z = 0; for (int j = 0; j < k; ++j) z += mu[j] * O.u[(size_t)j * d + c].v; cbuf[c] = z; }      // relative to A: σ may be tiny
        double R2 = 0; for (int c = 0; c < d; ++c) R2 += cbuf[c] * cbuf[c];
        double T2 = thr * thr;
        if (R2 * (1 - rel) > T2 * (1 + EDGE)) return false;
        const double smax = std::sqrt(std::max(0.0, T2 * (1 + EDGE) - R2) + rel * R2);
        const double lim = 4 * R2 * (1 + 1e-6);
        const double tol = 1e-9 * (R2 + T2); double slow = 0;
        double yc[64]; std::vector<double> ybig; double* yv = d <= 64 ? yc : (ybig.resize(d), ybig.data());
        for (int64_t p = nbOff[s[0]]; p < nbOff[s[0] + 1] && nbD2[p] <= lim; ++p) {
            int y = nbIdx[p]; bool mine = false; for (int i = 0; i < cnt; ++i) if (s[i] == y) mine = true;
            if (mine) continue;
            const double* Y = P(y); double q2 = 0;
            for (int c = 0; c < d; ++c) { yv[c] = (Y[c] - A[c]) - cbuf[c]; q2 += yv[c] * yv[c]; }
            const double err = rel * (R2 + q2), pw = q2 - R2 + err;
            if (pw >= 0) continue;                               // not clearly inside the circumball: not in the lens
            // |y_perp|^2 = |y - c'|^2 - |projection onto span(u)|^2, via the Gram system
            double g[KV] = {}, proj = 0;
            for (int j = 0; j < k; ++j) { double z = 0; for (int c = 0; c < d; ++c) z += O.u[(size_t)j * d + c].v * yv[c]; g[j] = z; }
            for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) proj += g[j] * O.adj[j][l].v * g[l];
            proj /= O.det.v;
            const double perp = std::sqrt(std::max(0.0, q2 - proj) + err);
            if (pw + 2 * smax * perp < -tol) return false;
            if (perp > 0) slow = std::max(slow, -pw / (2 * perp)); else slow = std::numeric_limits<double>::infinity();
        }
        F.ok = true; F.k = k; F.R2 = R2; F.smax = smax; F.slow = slow; F.rel = rel; F.v0 = s[0]; F.det = O.det.v; F.c = cbuf;
        F.u.resize((size_t)k * d); for (size_t i = 0; i < F.u.size(); ++i) F.u[i] = O.u[i].v;
        for (int j = 0; j < k; ++j) for (int l = 0; l < k; ++l) F.adj[j][l] = O.adj[j][l].v;
        return true;
    }
    // cheap necessary conditions for σ ∪ w (σ the current simplex of size cnt) to be critical: w outside the
    // circumball of σ, offset s_w >= s_low and R^2 = R'^2 + s_w^2 <= t^2 (floating point, with slack)
    bool may_be_critical(int cnt, int w) {
        const Frame& F = fr[cnt]; if (!F.ok) return true;
        const double* A = P(w); const double* V = P(F.v0); double q2 = 0, g[KV] = {};
        double yc[64]; std::vector<double> ybig; double* yv = d <= 64 ? yc : (ybig.resize(d), ybig.data());
        for (int c = 0; c < d; ++c) { yv[c] = (A[c] - V[c]) - F.c[c]; q2 += yv[c] * yv[c]; }
        const double pw = q2 - F.R2, tol = std::max(1e-7, F.rel) * (F.R2 + q2), err = F.rel * (F.R2 + q2);
        if (pw < -tol) return false;                               // inside: its barycentric coordinate is <= 0
        double proj = 0;
        for (int j = 0; j < F.k; ++j) { double z = 0; for (int c = 0; c < d; ++c) z += F.u[(size_t)j * d + c] * yv[c]; g[j] = z; }
        for (int j = 0; j < F.k; ++j) for (int l = 0; l < F.k; ++l) proj += g[j] * F.adj[j][l] * g[l];
        proj /= F.det;
        const double perp2 = std::max(0.0, q2 - proj), slack = 1e-12 * std::sqrt(F.R2);
        if (perp2 > err && std::max(0.0, pw + err) / (2 * std::sqrt(perp2 - err)) < F.slow * (1 - 1e-7) - slack) return false;    // s_w at most
        if (pw > err && (pw - err) / (2 * std::sqrt(perp2 + err)) > F.smax * (1 + 1e-7) + slack) return false;                     // s_w at least
        return true;
    }

    // ---------------------------------------------------------------- critical cells
    double sqd(int a, int b) const {
        if (!DM.empty()) return DM[(size_t)a * n + b];
        double q = 0; const double* A = P(a); const double* B = P(b); for (int c = 0; c < d; ++c) { double z = A[c] - B[c]; q += z * z; } return q;
    }
    // the canonical floating-point key of a support (every entry with this ball gets the same double)
    // the squared radius of a support as order() computes it for the critical cells (the explicit routes)
    double precise_r2(const int* S, int sc) {
        double r2; if (radius2(S, sc, r2)) return r2;
        Crit c; c.cnt = sc; for (int i = 0; i < sc; ++i) c.v[i] = S[i];
        detail::Scope scope; EX nm, dn; exact_value(c, nm, dn); return eapprox(nm.e) / (4 * eapprox(dn.e));
    }
    double approx_r2(const int* s, int cnt) {
        if (cnt == 1) return 0;
        if (cnt == 2) return sqd(s[0], s[1]) / 4;
        if (cnt == 3) {
            const double A = sqd(s[1], s[2]), B = sqd(s[0], s[2]), C = sqd(s[0], s[1]);
            const double den = 2 * (A * B + B * C + C * A) - A * A - B * B - C * C;
            if (den > 1e-5 * (A + B + C) * (A + B + C)) return A * B * C / den;
        }
        double r2; if (radius2(s, cnt, r2)) return r2;
        detail::Scope sc; Orth<EX> O; O.build(X.data(), d, s, cnt - 1);
        return eapprox(O.num4().e) / (4 * eapprox(O.det.e));
    }
    void consider(const int* s, int cnt) {
        st.candidates[cnt - 1]++;
        if (cnt >= 3 && !self_supported(s, cnt)) return;
        if (std::isfinite(thr) && approx_r2(s, cnt) > thr * thr * (1 + EDGE)) return;
        std::vector<int>& H = hint[cnt];
        int y = interior(s, cnt, true, &H);
        if (y >= 0) {
            if (std::find(H.begin(), H.end(), y) == H.end()) { if (H.size() < 8) H.push_back(y); else H[7] = y; std::swap(H[7 < H.size() ? H.size() - 1 : 0], H[0]); }
            return;
        }
        Crit c; c.cnt = cnt; for (int i = 0; i < cnt; ++i) c.v[i] = s[i];
        crit[cnt - 1].push_back(c);
    }
public:
    // a guess of the time in seconds, on one thread, that the dense enumeration takes on n points without a threshold
    static double dense_seconds(double n, int topdim) { double c = 1; for (int i = 0; i < topdim; ++i) c *= (n - i) / (i + 1); return c * (250 + 0.6 * n) * 1e-9; }
private:
    // The number of cliques with m vertices of the graph is estimated from the degrees and the clustering coefficient
    // (from a sample of wedges). The dense enumeration spends its time per clique of topdim vertices, the other one
    // per clique of topdim + 1 vertices.
    bool use_dense(int topdim) const {
        if (dense || topdim > cech_dense::Enumerator::MAXDIM || cech_dense::Enumerator::bytes_needed(n) > 2e9) return dense > 0;
        uint64_t s = 88172645463325252ull; long long hit = 0, all = 0;
        for (int i = 0; i < 4000; ++i) {
            auto rnd = [&](int64_t m) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (int64_t)(s % (uint64_t)m); };
            const int a = (int)rnd(n); const int64_t g = nbOff[a + 1] - nbOff[a]; if (g < 2) continue;
            const int x = nbIdx[nbOff[a] + rnd(g)], y = nbIdx[nbOff[a] + rnd(g)]; if (x == y) continue;
            ++all; hit += std::binary_search(upIdx.begin() + upOff[std::min(x, y)], upIdx.begin() + upOff[std::min(x, y) + 1], std::max(x, y));
        }
        const double cl = all ? (double)hit / (double)all : 0;
        auto cliques = [&](int m) { double t = 0; for (int a = 0; a < n; ++a) { double c = 1; const double g = (double)(nbOff[a + 1] - nbOff[a]); for (int i = 0; i < m - 1; ++i) c *= std::max(0.0, g - i) / (i + 1); t += c; } return t / m * std::pow(cl, (m - 1) * (m - 2) / 2); };
        const double edges = (double)upOff[n];
        const double t1 = topdim == 1 ? edges * 5 : edges * n * 3 + cliques(topdim) * (250 + 0.6 * n) / threads, t2 = cliques(topdim + 1) * (topdim <= 3 ? 60 : topdim == 4 ? 300 : 3000);
        return t1 < t2;
    }
    void enumerate(int topdim) {
        for (int i = 0; i < n; ++i) { Crit c; c.cnt = 1; c.v[0] = i; crit[0].push_back(c); }
        if (topdim >= 1 && use_dense(topdim)) {                     // all sets of points, vectorised (cech_dense.hpp)
            cech_dense::Enumerator E(X.data(), n, d, threads);
            for (int k = 1; k <= topdim; ++k) for (const cech_dense::Cell& e : E.run(k, thr * thr * (1 + EDGE))) {
                if (!e.sure) { consider(e.v.data(), k + 1); continue; }
                Crit c; c.cnt = k + 1; std::copy(e.v.begin(), e.v.begin() + k + 1, c.v); crit[k].push_back(c);
            }
            for (int k = 0; k <= topdim; ++k) st.critical[k] = crit[k].size();
            st.dense = true; return;
        }
        int s[KV];
        std::vector<int32_t> cand[KV];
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
    // The order of two balls with exactly equal radii, under the symbolic perturbation: infinitesimal power
    // weights w_i = ε^(2^(N-1-i)) (i = lexicographic rank; the affine decisions of 'decide' are the same for
    // every exponent sequence decreasing in rank, so this is one perturbation). With G, adj, det the Gram data
    // of a support (v_0..v_k), g_j = G_jj, h = adj g and Δw_j = w_{j+1} - w_0, the perturbed squared radius is
    //   4 det ρ^2 = g^T adj g - 2 h·Δw + Δw^T adj Δw - 4 det w_0   (weights w = -δ, see 'poly'),
    // a quadratic polynomial in w. Monomials are compared by their exponents (sums of at most two powers of 2).
    typedef std::pair<long long, long long> Mono;    // exponent bits (hi, lo), lo = -1 if one bit
    Mono mono1(int a) const { return {(long long)(n - 1 - a), -1}; }
    Mono mono2(int a, int b) const {
        if (a == b) return {(long long)(n - 1 - a) + 1, -1};
        long long x = n - 1 - a, y = n - 1 - b; return {std::max(x, y), std::min(x, y)};
    }
    void poly(const Orth<EX>& O, const EX& scale, std::map<Mono, EX>& P, bool neg) {
        const int k = O.k; auto add = [&](const Mono& m, EX c) { c = c * scale; if (neg) c = detail::zero<EX>() - c; auto it = P.find(m); if (it == P.end()) P.emplace(m, c); else it->second = it->second + c; };
        EX two = {detail::const_exp(2.0)}, four = {detail::const_exp(4.0)};
        EX h[KV], hs = detail::zero<EX>();
        for (int j = 0; j < k; ++j) { h[j] = detail::zero<EX>(); for (int l = 0; l < k; ++l) h[j] = h[j] + O.adj[j][l] * O.G[l][l]; hs = hs + h[j]; }
        // the predicates use π_x(c) = |c - x|^2 + δ_x (cech3.hpp 'decide'), i.e. weights w = -δ: the linear
        // terms change sign, the quadratic ones do not
        for (int j = 0; j < k; ++j) add(mono1(O.v[j + 1]), two * h[j]);
        add(mono1(O.v[0]), four * O.det - two * hs);
        EX tot = detail::zero<EX>();
        for (int j = 0; j < k; ++j) {
            EX row = detail::zero<EX>();
            for (int l = 0; l < k; ++l) { add(mono2(O.v[j + 1], O.v[l + 1]), O.adj[j][l]); row = row + O.adj[j][l]; }
            add(mono2(O.v[j + 1], O.v[0]), detail::zero<EX>() - two * row); tot = tot + row;
        }
        add(mono2(O.v[0], O.v[0]), tot);
    }
    // -1, 0, +1: the (perturbed) ball of S1 before, equal to, after that of S2
    int cmp_balls(const int* S1, int n1, const int* S2, int n2) {
        if (n1 == n2 && std::equal(S1, S1 + n1, S2)) return 0;
        detail::Scope sc; st.exact_compares++;
        Orth<EX> A, B; A.build(X.data(), d, S1, n1 - 1); B.build(X.data(), d, S2, n2 - 1);
        int c = detail::esign((A.num4() * B.det - B.num4() * A.det).e);
        if (c) return c;
        st.symbolic_compares++;
        std::map<Mono, EX> Pm; poly(A, B.det, Pm, false); poly(B, A.det, Pm, true);
        for (auto& t : Pm) { int sg = detail::esign(t.second.e); if (sg) return sg; }
        throw std::runtime_error("cech: internal error (two distinct supports with the same perturbed ball)");
    }

    void order() {
        std::vector<std::pair<int, int>> all;
        for (int k = 1; k < KV; ++k) for (size_t i = 0; i < crit[k].size(); ++i) {
            Crit& c = crit[k][i]; double r2;
            if (!radius2(c.v, c.cnt, r2)) { detail::Scope sc; EX nm, dn; exact_value(c, nm, dn); r2 = eapprox(nm.e) / (4 * eapprox(dn.e)); }
            c.approx = r2; all.push_back({k, (int)i});
        }
        auto A = [&](const std::pair<int, int>& p) -> Crit& { return crit[p.first][p.second]; };
        std::sort(all.begin(), all.end(), [&](const std::pair<int, int>& x, const std::pair<int, int>& y) { return A(x).approx < A(y).approx; });
        for (size_t i = 0; i < all.size();) {
            size_t j = i + 1;
            while (j < all.size() && A(all[j]).approx <= A(all[j - 1]).approx * (1 + VTOL) + 1e-300) ++j;
            if (j - i == 1) { double v = A(all[i]).approx; if (i > 0) v = std::max(v, A(all[i - 1]).val); A(all[i]).val = v; i = j; continue; }
            // a run of nearly equal values: exact values (once each), sorted exactly. Cells of equal value keep
            // any order: the barcode, and the validity of the filtered complex (faces have lower dimension),
            // do not depend on it.
            detail::Scope scope;
            const size_t m = j - i;
            std::vector<EX> num(m), den(m);
            for (size_t a = 0; a < m; ++a) exact_value(A(all[i + a]), num[a], den[a]);
            auto cmpv = [&](size_t x, size_t y) { detail::Scope s2; return detail::esign((num[x] * den[y] - num[y] * den[x]).e); };
            std::vector<size_t> ix(m); std::iota(ix.begin(), ix.end(), 0);
            std::stable_sort(ix.begin(), ix.end(), [&](size_t x, size_t y) { return cmpv(x, y) < 0; });
            std::vector<std::pair<int, int>> seg(m); for (size_t a = 0; a < m; ++a) seg[a] = all[i + ix[a]];
            for (size_t a = 0; a < m; ++a) {       // one double per exact value, nondecreasing
                all[i + a] = seg[a];
                double v = A(all[i + a]).approx;
                if (a > 0 && cmpv(ix[a - 1], ix[a]) == 0) v = A(all[i + a - 1]).val;
                if (i + a > 0) v = std::max(v, A(all[i + a - 1]).val);
                A(all[i + a]).val = v;
            }
            i = j;
        }
        // The values are now nondecreasing in the exact order, so a cut keeps the faces of what it keeps. (The enumeration, which
        // knows the radii only approximately, took a little more than the threshold.)
        const double cut = std::isfinite(thr) ? thr * thr * (1 + EDGE / 2) : std::numeric_limits<double>::infinity();
        std::vector<Crit> sorted[KV];
        for (auto& p : all) if (A(p).val <= cut) sorted[p.first].push_back(A(p));
        for (int k = 1; k < KV; ++k) { crit[k].swap(sorted[k]); st.critical[k] = crit[k].size(); }
        for (int k = 0; k < KV; ++k) {
            critId[k].reserve(crit[k].size() * 2);
            for (size_t i = 0; i < crit[k].size(); ++i) critId[k][detail::mkkey<KV>(crit[k][i].v, crit[k][i].cnt)] = (int)i;
        }
    }

    // ---------------------------------------------------------------- lazy coboundary machinery
    struct HE { double key; bool eval; int cnt; Key simp; Key sup; int supCnt; int32_t cid = 0; int8_t sg = 1; };   // coefficient: sg * pool[cid]   // key: r^2 (or a lower bound)
    // a pending source of entries: either one cofacet (gen < 0) or the cofacets σ ∪ x of σ = simp, x running
    // through the distance-sorted neighbour list of σ[0] from position gen; key: a lower bound on the next
    // entry's r^2. 'skip' (the canonical point) and, if supCnt > 0, the points inside the ball 'sup' are
    // left out (co-flows put those into the interval being reduced).
    struct UE { double key; int cnt; Key simp; int64_t gen; double floor; int skip; Key sup; int supCnt; int32_t cid = 0; int8_t sg = 1; };
    struct UCmp { bool operator()(const UE& a, const UE& b) const { return a.key > b.key; } };
    struct ECmp {          // exact order of evaluated entries (by ball, then by simplex); heap "less" = after
        BuilderT* B;
        bool before(const HE& a, const HE& b) const {
            if (a.sup == b.sup) return a.simp.v < b.simp.v;
            const double sc = std::max(std::fabs(a.key), std::fabs(b.key));
            if (std::fabs(a.key - b.key) > VTOL * sc) return a.key < b.key;
            int c = B->cmp_balls(a.sup.v.data(), a.supCnt, b.sup.v.data(), b.supCnt);
            return c < 0;
        }
        bool operator()(const HE& a, const HE& b) const { return before(b, a); }
    };
    template <class T, class C> struct Heap {
        std::vector<T> h; C cmp;
        void clear() { h.clear(); }
        bool empty() const { return h.empty(); }
        void push(const T& e) { h.push_back(e); std::push_heap(h.begin(), h.end(), cmp); }
        T pop() { std::pop_heap(h.begin(), h.end(), cmp); T e = h.back(); h.pop_back(); return e; }
        const T& top() const { return h.front(); }
    };
    Heap<UE, UCmp> heapU; Heap<HE, ECmp> heapE{{}, ECmp{this}};
    struct BothHeaps {
        BuilderT* B;
        void clear() { B->heapU.clear(); B->heapE.clear(); }
        bool empty() const { return B->heapU.empty() && B->heapE.empty(); }
    } heap{this};
    std::vector<std::pair<Key, int>> group;   // simplex key, vertex count (odd multiplicity)
    Key gsup; int gsupCnt = 0; double gr2 = 0;
    int support_nomemo(const int* s, int cnt) {
        if (cnt == 1) return 1;
        if (cnt == 2) return 3;
        if (cnt == 3) {      // closed form: obtuse at a vertex (by a clear margin) -> the opposite edge; acute -> all three
            const double A = sqd(s[1], s[2]), B = sqd(s[0], s[2]), C = sqd(s[0], s[1]);
            const double tol = 1e-9 * (A + B + C);
            const double ea = A - B - C, eb = B - A - C, ec = C - A - B;    // > 0: obtuse at that vertex
            if (std::fabs(ea) > tol && std::fabs(eb) > tol && std::fabs(ec) > tol) {
                st.fast_supports++;
                return ea > 0 ? 6 : eb > 0 ? 5 : ec > 0 ? 3 : 7;
            }
        }
        if (const int q = quick_support(s, cnt)) return q;
        for (int sz = 2; sz <= cnt; ++sz)
            for (int mask = 1; mask < (1 << cnt); ++mask) {
                if (__builtin_popcount(mask) != sz) continue;
                int S[KV], t = 0; for (int i = 0; i < cnt; ++i) if (mask >> i & 1) S[t++] = s[i];
                bool ok = true;
                if (sz < cnt) {
                    if (det_sign(S, sz - 1) == 0) continue;
                    Orth<FD> O; O.build(X.data(), d, S, sz - 1);
                    for (int i = 0; i < cnt && ok; ++i) if (!(mask >> i & 1)) ok = inside_sign(O, S, sz - 1, s[i]) < 0;
                }
                if (ok && self_supported(S, sz)) return mask;
            }
        throw std::runtime_error("cech: internal error (no support)");
    }
    void heap_push_entry(const Key& simp, int cnt, double key, const Key& sup, int supCnt, bool eval, int32_t cid, int8_t sg) {
        HE e; e.key = key; e.eval = eval; e.cnt = cnt; e.simp = simp; e.sup = sup; e.supCnt = supCnt; e.cid = cid; e.sg = sg;
        heapE.push(e); st.pushes++;
    }
    static constexpr double LBF = 1 - 1e-8;      // lower bounds shrunk so that they stay lower bounds despite rounding
    void push_generator(const int* sv, int cnt, double floor, int skip, const int* S, int sc, int32_t cid) {
        const int a = sv[0];
        if (nbOff[a] == nbOff[a + 1]) return;
        UE g; g.cid = cid; g.sg = 1; g.cnt = cnt; g.simp = detail::mkkey<KV>(sv, cnt); g.gen = nbOff[a]; g.floor = floor; g.skip = skip;
        g.supCnt = sc; g.sup = sc ? detail::mkkey<KV>(S, sc) : Key{};
        g.key = std::max(nbD2[g.gen] / 4, floor) * LBF;
        heapU.push(g); st.generators++;
    }
    // the cofacets σ ∪ x of σ (x outside the ball of σ), lazily; 'r2s' is σ's squared radius
    void push_coboundary(const int* s, int cnt, double r2s, int32_t cid) { push_generator(s, cnt, r2s, -1, nullptr, 0, cid); }
    // take the next item from the generator heap: emit one entry (evaluated, or deferred with a better bound)
    void step_generator() {
        UE g = heapU.pop();
        if (g.gen < 0) {                               // a deferred single entry: evaluate it now
            HE e; e.cnt = g.cnt; e.simp = g.simp; e.eval = false; e.cid = g.cid; e.sg = g.sg; evaluate(e);
            if (!(std::isfinite(thr) && e.key > thr * thr)) heapE.push(e);
            return;
        }
        const int* sv = g.simp.v.data(); const int cnt = g.cnt; const int a = sv[0];
        int x = nbIdx[g.gen]; int64_t pos = g.gen + 1;
        if (pos < nbOff[a + 1]) { UE h = g; h.gen = pos; h.key = std::max(nbD2[pos] / 4, g.floor) * LBF; heapU.push(h); }
        if (x == g.skip) return;
        for (int i = 0; i < cnt; ++i) if (sv[i] == x) return;
        const double lim = std::isfinite(thr) ? 4 * thr * thr * (1 + 1e-9) : std::numeric_limits<double>::infinity();
        double lb = nbD2[g.gen];
        for (int i = 1; i < cnt; ++i) { double q = 0; const double* A = P(sv[i]); const double* B = P(x); for (int c = 0; c < d; ++c) { double z = A[c] - B[c]; q += z * z; } if (q > lim) return; lb = std::max(lb, q); }
        if (g.supCnt) {                                 // co-flow source: points inside the ball are handled there
            Orth<FD> O; O.build(X.data(), d, g.sup.v.data(), g.supCnt - 1);
            if (inside_sign(O, g.sup.v.data(), g.supCnt - 1, x) < 0) return;
        }
        int tv[KV], tc = 0, px = 0; for (int i = 0, ins = 0; i <= cnt; ++i) { if (!ins && (i == cnt || sv[i] > x)) { px = tc; tv[tc++] = x; ins = 1; } if (i < cnt) tv[tc++] = sv[i]; }
        const int8_t sg = (px & 1) ? (int8_t)-g.sg : g.sg;      // [σ ∪ x : σ] = (-1)^(position of x)
        const double key = std::max(lb / 4, g.floor) * LBF;
        if (!heapU.empty() && key > heapU.top().key && (heapE.empty() || key > heapE.top().key)) {   // not needed yet: defer
            UE u; u.key = key; u.cnt = tc; u.simp = detail::mkkey<KV>(tv, tc); u.gen = -1; u.floor = 0; u.skip = -1; u.supCnt = 0; u.cid = g.cid; u.sg = sg; heapU.push(u); st.deferred++;
            return;
        }
        HE e; e.cnt = tc; e.simp = detail::mkkey<KV>(tv, tc); e.eval = false; e.cid = g.cid; e.sg = sg; evaluate(e);
        if (!(std::isfinite(thr) && e.key > thr * thr)) heapE.push(e);
        st.pushes++;
    }
    // run the generators until none could produce an entry preceding (or joining) the ball of radius^2 'r2'
    void drain_below(double r2) { while (!heapU.empty() && heapU.top().key <= r2) step_generator(); }
    void evaluate(HE& e) {   // exact support and squared radius
        int mask = support_nomemo(e.simp.v.data(), e.cnt);
        int S[KV], sc = 0; for (int i = 0; i < e.cnt; ++i) if (mask >> i & 1) S[sc++] = e.simp.v[i];
        e.sup = detail::mkkey<KV>(S, sc); e.supCnt = sc; e.key = approx_r2(S, sc); e.eval = true; st.evaluations++;
        if (dbg2_) { fprintf(stderr, "  eval ("); for (int i = 0; i < e.cnt; ++i) fprintf(stderr, "%d ", e.simp.v[i]); fprintf(stderr, ") -> sup("); for (int i = 0; i < sc; ++i) fprintf(stderr, "%d ", S[i]); fprintf(stderr, ") %.6f\n", e.key); }
    }
    // pop the entries of the next ball (raw: one per heap entry, sorted by simplex); false if there are none
    bool next_group() {
        while (true) {
            if (heapE.empty()) { if (heapU.empty()) return false; step_generator(); continue; }
            double k0 = heapE.top().key; size_t before = heapE.h.size();
            drain_below(k0);
            if (heapE.h.size() == before) break;          // nothing new: the top is the true minimum
        }
        HE e = heapE.pop();
        gsup = e.sup; gsupCnt = e.supCnt; gr2 = e.key;
        rawg.clear(); rawg.push_back(e);
        while (true) {
            drain_below(gr2);
            if (heapE.empty() || !(heapE.top().sup == gsup)) break;
            rawg.push_back(heapE.pop());
        }
        std::sort(rawg.begin(), rawg.end(), [](const HE& a, const HE& b) { return a.simp.v < b.simp.v; });
        return true;
    }
    std::vector<HE> rawg;
    // the group of the current ball: the simplices of nonzero total coefficient
    template <class R>
    void combine(const R& ring, const std::vector<typename R::T>& pool, std::vector<std::pair<Key, int>>& gk, std::vector<typename R::T>& gc) const {
        gk.clear(); gc.clear();
        for (size_t i = 0; i < rawg.size();) {
            size_t j = i; typename R::T c = ring.zero();
            while (j < rawg.size() && rawg[j].simp == rawg[i].simp) { const auto& v = pool[rawg[j].cid]; c = ring.add(c, rawg[j].sg > 0 ? v : ring.neg(v)); ++j; }
            if (!ring.is_zero(c)) { gk.push_back({rawg[i].simp, rawg[i].cnt}); gc.push_back(c); }
            i = j;
        }
    }
    // the group lies in the interval [S, S ∪ I] of a ball with canonical point m: every upper half τ ∋ m is
    // cancelled by adding a multiple of δ(τ \ m) ([τ : τ \ m] = ±1); entries in the same ball accumulate in the
    // group, the rest come from a generator; the lower halves must cancel
    template <class R>
    void reduce_interval(const R& ring, std::vector<typename R::T>& pool, int m, int k, const std::vector<std::pair<Key, int>>& gk, const std::vector<typename R::T>& gc) {
        typedef typename R::T T;
        std::map<std::array<int32_t, KV>, T> G;
        auto acc = [&](const std::array<int32_t, KV>& key, const T& v) { auto it = G.find(key); if (it == G.end()) G.emplace(key, v); else it->second = ring.add(it->second, v); };
        for (size_t i = 0; i < gk.size(); ++i) acc(gk[i].first.v, gc[i]);
        const int* S = gsup.v.data(); const int sc = gsupCnt;
        Orth<FD> O; O.build(X.data(), d, S, sc - 1);
        bool progress = true;
        while (progress) {
            progress = false;
            for (auto it = G.begin(); it != G.end(); ++it) {
                if (ring.is_zero(it->second)) continue;
                const int32_t* tv = it->first.data(); int pm = -1; for (int i = 0; i < k + 2; ++i) if (tv[i] == m) pm = i;
                if (pm < 0) continue;
                int sv[KV], c = 0; for (int i = 0; i < k + 2; ++i) if (tv[i] != m) sv[c++] = tv[i];
                st.coflows++; coflowsDeg++;
                const T f = (pm & 1) ? it->second : ring.neg(it->second);     // f [τ : σ] = -a
                it->second = ring.zero();
                const int a = sv[0]; const double lim2 = 4 * gr2 * (1 + 1e-6);
                for (int64_t p = nbOff[a]; p < nbOff[a + 1] && nbD2[p] <= lim2; ++p) {
                    int x = nbIdx[p]; if (x == m) continue;
                    bool mine = false; for (int i = 0; i < c; ++i) if (sv[i] == x) mine = true;
                    if (mine) continue;
                    if (inside_sign(O, S, sc - 1, x) < 0) {
                        int tw[KV], tc = 0, px = 0; for (int i = 0, ins = 0; i <= c; ++i) { if (!ins && (i == c || sv[i] > x)) { px = tc; tw[tc++] = x; ins = 1; } if (i < c) tw[tc++] = sv[i]; }
                        std::array<int32_t, KV> kk; kk.fill(-1); for (int i = 0; i < tc; ++i) kk[i] = tw[i];
                        acc(kk, (px & 1) ? ring.neg(f) : f); progress = true;
                    }
                }
                pool.push_back(f);
                push_generator(sv, c, gr2, m, S, sc, (int32_t)pool.size() - 1);
                progress = true; break;
            }
        }
        for (auto& g : G) if (!ring.is_zero(g.second)) {
            bool upper = false; for (int i = 0; i < k + 2; ++i) if (g.first[i] == m) upper = true;
            if (!upper) throw std::runtime_error("cech lazy: a lower half survived its interval");
        }
    }
    long long coflowsDeg = 0;

    // ---------------------------------------------------------------- the gradient flow over Z
    const Chain& flow(const int* s, int cnt) {
        Key key = detail::mkkey<KV>(s, cnt);
        auto it = flows.find(key); if (it != flows.end()) return it->second;
        st.flow_cells++;
        int mask = support_mask(s, cnt);
        int S[KV], sc = 0; for (int i = 0; i < cnt; ++i) if (mask >> i & 1) S[sc++] = s[i];
        int m = ball_m(S, sc);
        Chain res;
        if (m < 0) {
            auto c = critId[cnt - 1].find(key);
            if (c == critId[cnt - 1].end()) throw std::runtime_error("cech: internal error (a critical cell beyond the threshold)");
            res.push_back({c->second, 1});
        } else {
            bool upper = false; for (int i = 0; i < cnt; ++i) if (s[i] == m) upper = true;
            if (!upper) {
                int tau[KV], tc = 0, pm = -1;
                for (int i = 0, ins = 0; i <= cnt; ++i) {
                    if (!ins && (i == cnt || s[i] > m)) { pm = tc; tau[tc++] = m; ins = 1; }
                    if (i < cnt) tau[tc++] = s[i];
                }
                std::unordered_map<int32_t, int64_t> acc;
                for (int iv = 0; iv < tc; ++iv) {
                    if (iv == pm) continue;
                    if (!(mask >> (iv < pm ? iv : iv - 1) & 1)) continue;   // faces keeping S and m are upper
                    int rho[KV], rc = 0; for (int j = 0; j < tc; ++j) if (j != iv) rho[rc++] = tau[j];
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

    // Representative cycles. The chain map from the Morse complex to the Čech complex sends a critical simplex to itself
    // plus the flow of its boundary. For a Morse cycle z: while the boundary of z has a face σ that is the lower half
    // of a gradient pair (σ, σ ∪ m), subtract the multiple of σ ∪ m that cancels it. The other faces of σ ∪ m are
    // upper halves of the same ball or have a smaller ball, so the faces are taken in decreasing radius; at the end the
    // boundary is zero, and everything added has a radius at most that of a critical cell of z.
public:
    struct Flow : cycles::ExpanderOf<Flow> {
        std::shared_ptr<BuilderT> B; std::vector<int32_t> index;
        template <class A> void apply(int k, const cycles::Expander::Terms<A>& z, A& ar, cycles::Simplices<A>& out) { B->expand_cycle(k, z, ar, out, index); }
    };
    static std::shared_ptr<cycles::Expander> expander(std::shared_ptr<BuilderT> b, const std::vector<double>& pts) {
        auto F = std::make_shared<Flow>(); F->index = cycles::input_index(b->X.data(), (size_t)b->n, pts, b->d); F->B = std::move(b); return F;
    }
    template <class A, class Terms> void expand_cycle(int k, const Terms& z, A& ar, cycles::Simplices<A>& out, const std::vector<int32_t>& index) {
        typedef typename A::T T;
        detail::Arena* saved = detail::arena(); detail::arena() = &arena_; const double* savedM = Orth<FD>::dist_matrix(); const int savedN = Orth<FD>::dist_n();
        struct Restore { detail::Arena* a; const double* M; int N; ~Restore() { detail::arena() = a; Orth<FD>::dist_matrix() = M; Orth<FD>::dist_n() = N; } } restore{saved, savedM, savedN};
        if (!DM.empty()) { Orth<FD>::dist_matrix() = DM.data(); Orth<FD>::dist_n() = n; } else Orth<FD>::dist_matrix() = nullptr;
        auto emit = [&](const int* v, const T& c) { for (int i = 0; i <= k; ++i) out.v.push_back(index[v[i]]); out.c.push_back(c); };
        if (k == 0) { for (const auto& e : z) { const int v = e.first; emit(&v, e.second); } return; }
        size_t base = (size_t)n; for (int j = 1; j < k; ++j) base += crit[j].size();
        struct Open { double r2; Key f; bool operator<(const Open& o) const { return r2 < o.r2; } };
        std::priority_queue<Open> heap; std::unordered_map<Key, T, KeyHash> bd, rest, add; std::vector<Key> order;
        auto boundary = [&](const int* s, const T& c, int skip) {
            for (int j = 0; j <= k; ++j) {
                if (j == skip) continue;
                int f[KV], t = 0; for (int i = 0; i <= k; ++i) if (i != j) f[t++] = s[i];
                const Key key = detail::mkkey<KV>(f, k); const auto r = bd.try_emplace(key); ar.axpy(r.first->second, c, (j & 1) ? -1 : 1);
                if (!r.second) continue;
                double r2 = 0; if (k >= 2) { const int mask = support_mask(f, k); int S[KV], sc = 0; for (int i = 0; i < k; ++i) if (mask >> i & 1) S[sc++] = f[i]; Quick Q; if (quick(S, sc, Q) || quick_dd(S, sc, Q)) r2 = Q.R2; else if (!radius2(S, sc, r2)) r2 = 0; }
                heap.push({r2, key});
            }
        };
        for (const auto& e : z) { const Crit& c = crit[k][(size_t)e.first - base]; emit(c.v, e.second); boundary(c.v, e.second, -1); }
        while (!heap.empty() && !ar.over) {
            const Key f = heap.top().f; heap.pop(); const auto it = bd.find(f); const T c = it->second; bd.erase(it); if (A::zero(c)) continue;
            const int* s = f.v.data(); const int mask = support_mask(s, k); int S[KV], sc = 0; for (int i = 0; i < k; ++i) if (mask >> i & 1) S[sc++] = s[i];
            const int m = ball_m(S, sc); bool lower = m >= 0; for (int i = 0; i < k; ++i) if (s[i] == m) lower = false;
            if (!lower) { ar.axpy(rest[f], c, 1); continue; }
            int tau[KV], tc = 0, pm = -1; for (int i = 0; i <= k; ++i) { if (pm < 0 && (i == k || s[i] > m)) { pm = tc; tau[tc++] = m; } if (i < k) tau[tc++] = s[i]; }
            const Key up = detail::mkkey<KV>(tau, tc); T x{}; ar.axpy(x, c, (pm & 1) ? 1 : -1);
            const auto r = add.try_emplace(up); if (r.second) order.push_back(up); ar.axpy(r.first->second, x, 1);
            boundary(tau, x, pm);
        }
        if (ar.over) return;
        for (const auto& e : rest) if (!A::zero(e.second)) throw std::logic_error("cech: a representative cycle does not close");
        for (const Key& u : order) { const T& c = add[u]; if (!A::zero(c)) emit(u.v.data(), c); }
    }
private:
    int topDim = 0; Scale sc_ = Scale::Radius;
    FilteredComplex assemble(int topdim, Scale scale, double below = -1) {   // below >= 0: the cells up to this radius
        auto val = [&](double r2) { return scale.value(r2); };
        FilteredComplex C;
        std::vector<std::pair<int32_t, int64_t>> bd;
        std::vector<int32_t> cell[KV];
        for (int v = 0; v < n; ++v) cell[0].push_back(C.add_cell(0, 0.0, bd));
        for (int k = 1; k <= topdim; ++k) {
            for (const Crit& c : crit[k]) {                      // in increasing order
                if (below >= 0 && c.val > below * below) break;
                std::map<int32_t, int64_t> acc;
                for (int j = 0; j <= k; ++j) {
                    int f[KV], t = 0; for (int i = 0; i <= k; ++i) if (i != j) f[t++] = c.v[i];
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

typedef BuilderT<5> Builder;

// The lazy engine as a certification backend (certify.hpp): every run(ring, ...) reuses one prepared Builder.
// Runs are serialised (the Builder's caches and heaps are shared), so the reruns of a certification may be
// requested from several threads.
class LazyBackend {
public:
    typedef Builder::LazyClear Clear;
    bool keep_zero_length = false;      // zero-length bars are never produced
    // budget > 0: the first run gives up (Builder::BudgetExceeded) when a column spends more evaluations
    // heap_cap > 0: likewise when the heaps of one column hold more entries (in any degree; memory)
    LazyBackend(const std::vector<double>& pts, int d, int maxdim, double t, Scale scale, long long budget = -1, long long heap_cap = -1, int threads = 1)
        : B(new Builder()), sc(scale) { B->threads = threads; B->columnBudget = budget; B->heapCap = heap_cap; md = B->lazy_prepare(pts, d, maxdim, t); }
    int maxdim() const { return md; }
    template <class R>
    BRun<Clear> run(const R& ring, int kmin, int kmax, const Clear* in) const {
        std::lock_guard<std::mutex> g(mu);
        BRun<Clear> r = B->lazy_run(ring, kmin, kmax, in, sc);
        B->columnBudget = -1; B->heapCap = -1;    // later runs repeat the same combinatorics
        return r;
    }
    const Stats& stats() const { return B->st; }
    double max_critical_r2() const { return B->max_critical_r2(); }
    void set_budget(long long evaluations) { B->columnBudget = evaluations; }
private:
    std::unique_ptr<Builder> B; Scale sc; int md = 0;
    mutable std::mutex mu;
};

}  // namespace cechd
}  // namespace perseus
