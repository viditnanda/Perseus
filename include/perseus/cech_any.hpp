// cech_any.hpp -- Čech / alpha persistence of points in R^d: which engine, and at what threshold.
//
// In the plane one union-find on the dual graph of a Delaunay triangulation gives the barcode (cech_plane.hpp).
//
// For H_0 and H_1 the edge engine (cech_h1.hpp) is the fastest route from R^5 on, and in R^4 for moderate n:
//  * edges: the critical edges and, for each class that dies, one relation found by a sweep over the edges.
//    Nothing depends on d but the distance matrix; memory is about 10 n^2 bytes.
// Otherwise three engines compute the same Morse complex filtration (cechd.hpp), in degrees up to
// cechd::MAXDEG (the lazy one up to 3):
//  * delaunay: the critical cells are faces of the Delaunay triangulation (deld.hpp), found by local tests;
//    exact, no threshold, and the fastest route whenever the triangulation is small (d <= 5, and d = 6 for
//    degrees >= 2 -- its size grows like n^ceil(d/2) in the worst case and fast in d for random points).
//  * lazy: persistent cohomology of the full Čech complex with its coboundaries generated in filtration
//    order (Ripser-style, with clearing), the gradient pairs of the radius function reducing the
//    non-critical entries as they appear. Nothing of size depending on d is ever built; it is the route in
//    high dimension. Its weakness is a column whose class lives long (a long bar), whose coboundary then
//    explores a large part of the complex.
//  * explicit: every critical cell below a threshold t and the Morse complex over Z. The threshold is
//    certified: at t >= max |x - centroid| (at least the radius of the smallest enclosing ball) the union of
//    the balls is star-shaped and K_t is a full simplex, so nothing happens beyond it. Below that, t past the
//    last critical cell of dimension <= maxdim with H_k(K_t; Z) = 0 for 1 <= k <= maxdim suffices: later cells
//    have dimension > maxdim and can only lower H_maxdim, over any field. (For maxdim 1 the last critical
//    edge is half the longest Gabriel edge.)
//
// choose() takes the Delaunay route when it applies, and otherwise the lazy engine, with a budget per
// column; a caller that sees Builder::BudgetExceeded (it is thrown from the first run) moves to
// explicit_certified(), passing LazyBackend::max_critical_r2().
#pragma once
#include "cechd.hpp"
#include "parse_num.hpp"
#include "cech_h1.hpp"
#include "cech_plane.hpp"
#include "explicit_engine.hpp"
#include "certify.hpp"
#include <memory>

namespace perseus {
namespace cechd {

struct ChooseOptions {
    std::string engine = "auto";          // auto | plane | edges | delaunay | lazy | explicit
    std::string coeff = "Q";              // what the caller will compute: "Q", or a prime
    std::vector<uint64_t> fp;             // further prime fields the caller reports
    int threads = 0;                      // 0 = all cores (edges; the enumeration of critical cells)
    int cores() const { return threads > 0 ? threads : (int)std::max(1u, std::thread::hardware_concurrency()); }
    CertifyOptions cert;                  // how the caller certifies over Q (explicit route: the threshold check)
    double max_matrix = 6e9;              // edges: bytes the distance matrix and its companions may take
    size_t max_cells = 8000000;           // Delaunay route: give up beyond this many simplices (memory)
    bool cycles = false;                  // keep what representative cycles need (Choice::expander); no lazy engine
    long long budget = 0;                 // lazy: evaluations per column (0: a guess from the cost of the explicit route; < 0: none)
    long long heap_cap = 20000000;        // lazy, any degree: heap entries per column (about 1.5 GB; < 0: none)
};

struct Choice {
    std::string engine, reason;
    double threshold = std::numeric_limits<double>::infinity();   // explicit: the certified radius threshold
    int rounds = 0;
    FilteredComplex complex;              // delaunay, explicit
    std::unique_ptr<LazyBackend> lazy;    // lazy
    std::unique_ptr<cech_plane::Backend> plane;   // plane (a backend; plane->complex() where a complex is needed)
    std::shared_ptr<cycles::Expander> expander;   // with ChooseOptions::cycles: from the cycles of the complex to chains of simplices
    Stats stats;
};

// f(builder) with the narrowest builder that holds the cells of dimension maxdim + 1
template <class F> inline void with_builder(int maxdim, F f) {
    if (maxdim > MAXDEG) throw std::invalid_argument("cech: degrees up to " + std::to_string(MAXDEG) + " are supported (asked for " + std::to_string(maxdim) + ")");
    if (maxdim <= 3) { BuilderT<5> b; f(b); } else if (maxdim <= 6) { BuilderT<8> b; f(b); } else { BuilderT<MAXV> b; f(b); }
}
// the same, and the builder stays alive in the expander returned
template <class F> inline std::shared_ptr<cycles::Expander> with_kept_builder(int maxdim, const std::vector<double>& x, F f) {
    auto go = [&](auto b) { f(*b); typedef typename std::decay<decltype(*b)>::type B; return B::expander(b, x); };
    if (maxdim <= 3) return go(std::make_shared<BuilderT<5>>());
    if (maxdim <= 6) return go(std::make_shared<BuilderT<8>>());
    return go(std::make_shared<BuilderT<MAXV>>());
}
// The degree to compute when 'asked' for. There is no homology in degree d and above, nor in degree n - 1 and
// above; a request beyond MAXDEG that these do not settle is refused by choose().
inline int relevant_degree(int asked, int d, size_t n) {
    const int k = std::max(0, std::min(asked, d - 1));
    return k > MAXDEG && n < (size_t)MAXDEG + 2 ? MAXDEG : k;
}

inline double centroid_bound(const std::vector<double>& x, int d) {
    size_t n = x.size() / d; if (n == 0) return 0;
    std::vector<double> c(d, 0.0); for (size_t i = 0; i < n; ++i) for (int j = 0; j < d; ++j) c[j] += x[i * d + j];
    for (double& v : c) v /= (double)n;
    double R = 0; for (size_t i = 0; i < n; ++i) { double q = 0; for (int j = 0; j < d; ++j) { double z = x[i * d + j] - c[j]; q += z * z; } R = std::max(R, q); }
    return std::sqrt(R) * (1 + 1e-9) + 1e-300;
}
// half the length of the longest Gabriel edge (an edge whose diametral ball has no point strictly inside):
// the largest value of a critical edge. Pairs in decreasing length; a pair is dismissed only when a point is
// clearly inside its ball (near-ties count as empty, which can only raise the bound).
inline double gabriel_bound(const std::vector<double>& x, int d) {
    const int n = (int)(x.size() / d); if (n < 2) return 0;
    auto D = [&](int a, int b) { double q = 0; const double* A = &x[(size_t)a * d]; const double* B = &x[(size_t)b * d]; for (int c = 0; c < d; ++c) { double z = A[c] - B[c]; q += z * z; } return q; };
    std::vector<float> M((size_t)n * n);
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) M[(size_t)i * n + j] = M[(size_t)j * n + i] = (float)D(i, j);
    std::vector<std::pair<float, std::pair<int, int>>> pr; pr.reserve((size_t)n * (n - 1) / 2);
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) pr.push_back({M[(size_t)i * n + j], {i, j}});
    std::sort(pr.begin(), pr.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    int lastB = 0;
    for (auto& e : pr) {
        int a = e.second.first, b = e.second.second;
        auto blocks = [&](int y) {
            if (y == a || y == b) return false;
            float da = M[(size_t)y * n + a], db = M[(size_t)y * n + b];
            if (da + db > e.first * 0.999f) return false;                   // not clearly inside (float screen)
            double L = D(a, b), ea = D(y, a), eb = D(y, b);
            return ea + eb - L < -1e-9 * (L + ea + eb);                       // clearly inside, in double
        };
        bool bl = blocks(lastB);
        for (int y = 0; y < n && !bl; ++y) if (blocks(y)) { bl = true; lastB = y; }
        if (!bl) return std::sqrt(D(a, b)) / 2 * (1 + 1e-9);
    }
    return 0;
}

// λ_min / λ_max of the covariance of the points (cyclic Jacobi; d is small where this is asked)
inline double flatness(const std::vector<double>& x, int d) {
    size_t n = x.size() / d; if (n < 2) return 0;
    std::vector<double> c(d, 0.0), A((size_t)d * d, 0.0);
    for (size_t i = 0; i < n; ++i) for (int j = 0; j < d; ++j) c[j] += x[i * d + j] / (double)n;
    for (size_t i = 0; i < n; ++i) for (int a = 0; a < d; ++a) for (int b = 0; b < d; ++b) A[a * d + b] += (x[i * d + a] - c[a]) * (x[i * d + b] - c[b]);
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0; for (int a = 0; a < d; ++a) for (int b = a + 1; b < d; ++b) off += A[a * d + b] * A[a * d + b];
        if (off < 1e-300) break;
        for (int p = 0; p < d; ++p) for (int q = p + 1; q < d; ++q) {
            double apq = A[p * d + q]; if (std::fabs(apq) < 1e-300) continue;
            double th = (A[q * d + q] - A[p * d + p]) / (2 * apq), t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1));
            double cs = 1 / std::sqrt(t * t + 1), sn = t * cs;
            for (int k = 0; k < d; ++k) { double akp = A[k * d + p], akq = A[k * d + q]; A[k * d + p] = cs * akp - sn * akq; A[k * d + q] = sn * akp + cs * akq; }
            for (int k = 0; k < d; ++k) { double apk = A[p * d + k], aqk = A[q * d + k]; A[p * d + k] = cs * apk - sn * aqk; A[q * d + k] = sn * apk + cs * aqk; }
        }
    }
    double mn = INFINITY, mx = 0; for (int a = 0; a < d; ++a) { mn = std::min(mn, std::fabs(A[a * d + a])); mx = std::max(mx, std::fabs(A[a * d + a])); }
    return mx > 0 ? mn / mx : 0;
}

namespace detail_any {
// H_k(K_t) = 0 for 1 <= k <= maxdim, for the coefficients the caller will use (Q: over Z, read off the certificate)
inline bool homology_vanishes(const FilteredComplex& C, int maxdim, const ChooseOptions& opt) {
    Prepared P(C); int md = std::min(maxdim, std::max(0, P.D)); ExplicitBackend be(P, md);
    auto noinf = [&](const Barcode& b) { for (int k = 1; k <= md && k < (int)b.size(); ++k) for (auto& x : b[k]) if (std::isinf(x.death)) return false; return true; };
    std::string co = opt.coeff;
    bool qmode = co.empty() || co == "Q" || co == "q" || co == "0";
    std::vector<uint64_t> fields = opt.fp;
    if (!qmode) fields.push_back(to_uint64(co));
    if (!noinf(run_field(be, 2, 0, md, nullptr).bars)) return false;      // cheap screen: rank H_k <= dim over F_2
    for (uint64_t p : fields) if (p != 2 && !noinf(run_field(be, p, 0, md, nullptr).bars)) return false;
    if (qmode || !opt.fp.empty()) {
        CertifyOptions c = opt.cert; c.maxdim = md; c.classify = true;
        auto q = certify(be, c);
        if (!q.second.complete() || !noinf(q.first.bars)) return false;
        for (auto& bp : q.second.bad) if (!noinf(bp.only_p)) return false;
    }
    return true;
}
}  // namespace detail_any

// the explicit Morse complex at a certified threshold. 'birth' (a radius, if known): no critical cell of
// dimension <= maxdim has a larger value (LazyBackend::max_critical_r2); otherwise it is computed.
inline Choice explicit_certified(const std::vector<double>& x, int d, int maxdim, Scale scale, const ChooseOptions& opt, double birth = -1) {
    Choice ch; ch.engine = "explicit";
    const double R = centroid_bound(x, d);
    if (birth < 0) {
        if (maxdim <= 1) birth = gabriel_bound(x, d);
        else with_builder(maxdim, [&](auto& b) { b.threads = opt.cores(); b.lazy_prepare(x, d, maxdim, R); birth = std::sqrt(b.max_critical_r2()); });
    }
    double t = std::min(birth * (1 + 1e-9), R);
    bool done = false;
    while (!done) {
        // one builder serves several rounds when it has found the critical cells beyond t
        auto build = [&](auto& b) {
            b.threads = opt.cores();
            FilteredComplex C = b.run(x, d, maxdim, t, scale, std::min(1.25 * t, R));
            for (;;) {
                ch.rounds++;
                if (t >= R || detail_any::homology_vanishes(C, maxdim, opt)) { ch.complex = std::move(C); ch.stats = b.st; done = true; return; }
                t = std::min(t * 1.25, R);
                if (t > b.st.threshold) return;
                C = b.complex_below(t);
            }
        };
        if (opt.cycles) ch.expander = with_kept_builder(maxdim, x, build); else with_builder(maxdim, build);
    }
    ch.reason = t >= R ? "threshold: enclosing bound" : "threshold: past the last critical cell of degree <= maxdim, where the homology vanishes";
    ch.threshold = t;
    return ch;
}

inline Choice delaunay(const std::vector<double>& x, int d, int maxdim, Scale scale, const ChooseOptions& opt, size_t max_cells, bool& ok) {
    Choice ch; ch.engine = "delaunay"; ok = false;
    auto build = [&](auto& b) { ch.complex = b.run_delaunay(x, d, maxdim, scale, ok, max_cells); ch.stats = b.st; };
    if (opt.cycles) ch.expander = with_kept_builder(maxdim, x, build); else with_builder(maxdim, build);
    return ch;
}
// A guess, in seconds, for the triangulation in R^6 (600 to 2000 points: 5 to 34 s, 5 of 10 for uniform points in the cube)
inline double delaunay6_seconds(double n) { return 5 * std::pow(n / 600, 1.5); }

// The route after the lazy engine met a long column; birth: its max_critical_r2(), as a radius
inline Choice after_long_column(const std::vector<double>& x, int d, int maxdim, Scale scale, const ChooseOptions& opt, double birth) {
    const double n = (double)(x.size() / d); const int nt = opt.cores();
    if (d == 6 && maxdim >= 2 && Builder::dense_seconds(n, maxdim + 1) / nt > delaunay6_seconds(n) && flatness(x, d) > 1e-12) {
        bool ok; Choice ch = delaunay(x, d, maxdim, scale, opt, opt.max_cells, ok); if (ok) { ch.reason = "low dimension"; return ch; }
    }
    return explicit_certified(x, d, maxdim, scale, opt, birth);
}

// x: normalised (cech3::normalise) for extents far from 1; the thresholds in a Choice are in units of scale.unit
inline Choice choose(const std::vector<double>& x, int d, int maxdim, Scale scale, const ChooseOptions& opt) {
    const std::string& e = opt.engine;
    if (e != "auto" && e != "plane" && e != "edges" && e != "delaunay" && e != "lazy" && e != "explicit") throw std::runtime_error("cech engine: auto, plane, edges, delaunay, lazy or explicit");
    if (maxdim > MAXDEG) throw std::invalid_argument("cech: degrees up to " + std::to_string(MAXDEG) + " are supported (asked for " + std::to_string(maxdim) + ")");
    if (e == "edges" && maxdim > 1) throw std::invalid_argument("--engine edges: H0 and H1 only");
    if (e == "lazy" && maxdim > 3) throw std::invalid_argument("--engine lazy: degrees up to 3");
    if (e == "explicit") return explicit_certified(x, d, maxdim, scale, opt);
    const int n = (int)(x.size() / std::max(1, d));
    const auto value = [scale](double r2) { return scale.value(r2); };
    if (e == "plane" && d != 2) throw std::invalid_argument("--engine plane: points in the plane only");
    if (d == 2 && (e == "auto" || e == "plane")) {
        Choice ch; ch.engine = "plane"; ch.reason = "duality"; ch.plane.reset(new cech_plane::Backend(x, maxdim, value, opt.cycles)); ch.expander = ch.plane->expander();
        const cech_plane::Stats& p = ch.plane->st; ch.stats.dim = 2; ch.stats.input_points = p.points; ch.stats.duplicates = p.duplicates; ch.stats.delaunay_simplices = p.triangles; ch.stats.t_triangulate = p.t_triangulate;
        for (int k = 0; k < 3; ++k) ch.stats.critical[k] = p.critical[k];
        return ch;
    }
    // (nearly) flat inputs make the triangulation degenerate everywhere, where exact predicates are slow
    const bool flat = d >= 2 && flatness(x, d) <= 1e-12;
    if (e == "edges" || (e == "auto" && maxdim <= 1 && (d >= 5 || (d == 4 && n <= 6000) || flat) && cech_h1::Engine::bytes_needed(n) <= opt.max_matrix)) {
        try {
            Choice ch; ch.engine = "edges"; ch.reason = "H0 and H1"; cech_h1::Engine h(4, opt.cores());
            ch.complex = h.run(x, d, value); if (opt.cycles) ch.expander = h.expander(x);
            ch.stats.dim = d; ch.stats.input_points = h.st.points; ch.stats.duplicates = h.st.duplicates; ch.stats.columns = h.st.reduced;
            ch.stats.critical[0] = h.st.points - h.st.duplicates; ch.stats.critical[1] = h.st.critical_edges; ch.stats.critical[2] = h.st.relations + h.st.extra;
            return ch;
        } catch (const cech_h1::Unsupported&) { if (e == "edges") throw; }            // extreme coordinates: the other engines
    }
    // In degrees above 3 the choice is between all sets of maxdim + 2 points and the triangulation with all its
    // faces, whose number explodes with d: the sets when they are few, or from R^10 on.
    double sets = 1; for (int i = 0; i < maxdim + 2; ++i) sets *= std::max(0.0, (double)(n - i)) / (i + 1);
    // In R^6 the lazy engine wins in degrees 2 and 3 as long as the critical cells are found quickly (cech_dense.hpp).
    const bool sweep6 = d == 6 && maxdim >= 2 && !opt.cycles && Builder::dense_seconds(n, maxdim) < delaunay6_seconds(n) / 1.5;
    const bool triangulate = maxdim > 3 ? d <= 9 && (d <= 5 || sets > 3e6) : d <= 5 || (d == 6 && maxdim >= 2 && !sweep6);
    if (e == "delaunay" || (e == "auto" && !flat && triangulate)) {
        bool ok; Choice ch = delaunay(x, d, maxdim, scale, opt, e == "delaunay" ? 0 : opt.max_cells, ok);
        if (ok) { ch.reason = maxdim > 3 ? "high degree" : "low dimension"; return ch; }
        if (e == "delaunay") throw std::runtime_error("--engine delaunay: the points do not affinely span R^d");
        // not full-dimensional, or too large: the other engines (which do not care)
    }
    if (maxdim > 3 || opt.cycles) return explicit_certified(x, d, maxdim, scale, opt);
    Choice ch; ch.engine = "lazy";
    long long budget = -1;
    if (e == "auto" && opt.budget >= 0) {
        budget = opt.budget > 0 ? opt.budget : std::max<long long>(200000, 50LL * n);
    }
    ch.lazy.reset(new LazyBackend(x, d, maxdim, centroid_bound(x, d), scale, budget, e == "auto" ? opt.heap_cap : -1, opt.cores()));
    if (e == "auto" && maxdim >= 2 && opt.budget == 0) {
        // One column with much more work than usual is a long bar. It may take 5% of what the route after it would need: the
        // dense enumeration, and the Morse complex and its reduction (0.1 ms per critical cell of degree maxdim), or the
        // triangulation in R^6. An evaluation is about 1 us. Few critical cells per point mean that the points are near
        // something of low dimension; then long bars are likely, and the limit is ten times lower.
        const double cells = (double)ch.lazy->stats().critical[maxdim];
        double other = Builder::dense_seconds(n, maxdim + 1) + 1e-4 * cells; if (d == 6) other = std::min(other, delaunay6_seconds(n));
        ch.lazy->set_budget((long long)std::min(1e8, std::max(20000.0, (cells < 5.0 * n ? 0.005e6 : 0.05e6) * other)));
    }
    ch.reason = d >= 6 && !flat ? "high dimension" : "the triangulation would be degenerate or too large";
    return ch;
}

}  // namespace cechd
}  // namespace perseus
