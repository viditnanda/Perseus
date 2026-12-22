// cech_any.hpp -- Čech / alpha persistence of points in R^d: which engine, and at what threshold.
//
// Three engines compute the same Morse complex filtration (cechd.hpp):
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
#include "explicit_engine.hpp"
#include "certify.hpp"
#include <memory>

namespace perseus {
namespace cechd {

struct ChooseOptions {
    std::string engine = "auto";          // auto | delaunay | lazy | explicit
    std::string coeff = "Q";              // what the caller will compute: "Q", or a prime
    std::vector<uint64_t> fp;             // further prime fields the caller reports
    CertifyOptions cert;                  // how the caller certifies over Q (explicit route: the threshold check)
    size_t max_cells = 8000000;           // Delaunay route: give up beyond this many simplices (memory)
    long long budget = 0;                 // lazy, degree 1: evaluations per column (0: max(2e5, 50 n); < 0: none)
    long long heap_cap = 20000000;        // lazy, any degree: heap entries per column (about 1.5 GB; < 0: none)
};

struct Choice {
    std::string engine, reason;
    double threshold = std::numeric_limits<double>::infinity();   // explicit: the certified radius threshold
    int rounds = 0;
    FilteredComplex complex;              // delaunay, explicit
    std::unique_ptr<LazyBackend> lazy;    // lazy
    Stats stats;
};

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
    if (!qmode) fields.push_back(std::stoull(co));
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
        else { Builder b; b.lazy_prepare(x, d, maxdim, R); birth = std::sqrt(b.max_critical_r2()); }
    }
    double t = std::min(birth * (1 + 1e-9), R);
    while (true) {
        Builder b; FilteredComplex C = b.run(x, d, maxdim, t, scale); ch.rounds++;
        if (t >= R || detail_any::homology_vanishes(C, maxdim, opt)) { ch.complex = std::move(C); ch.stats = b.st; break; }
        t = std::min(t * 1.25, R);
    }
    ch.reason = t >= R ? "threshold: enclosing bound" : "threshold: past the last critical cell of degree <= maxdim, where the homology vanishes";
    ch.threshold = t;
    return ch;
}

inline Choice choose(const std::vector<double>& x, int d, int maxdim, Scale scale, const ChooseOptions& opt) {
    const std::string& e = opt.engine;
    if (e != "auto" && e != "delaunay" && e != "lazy" && e != "explicit") throw std::runtime_error("cech engine: auto, delaunay, lazy or explicit");
    if (e == "explicit") return explicit_certified(x, d, maxdim, scale, opt);
    const int n = (int)(x.size() / std::max(1, d));
    // (nearly) flat inputs make the triangulation degenerate everywhere, where exact predicates are slow
    if (e == "delaunay" || (e == "auto" && (d <= 5 || (d == 6 && maxdim >= 2)) && flatness(x, d) > 1e-12)) {
        Choice ch; ch.engine = "delaunay";
        Builder b; bool ok = false;
        ch.complex = b.run_delaunay(x, d, maxdim, scale, ok, e == "delaunay" ? 0 : opt.max_cells); ch.stats = b.st;
        if (ok) { ch.reason = "low dimension"; return ch; }
        if (e == "delaunay") throw std::runtime_error("--engine delaunay: the points do not affinely span R^d");
        // not full-dimensional, or too large: the lazy engine (which does not care)
    }
    Choice ch; ch.engine = "lazy";
    long long budget = -1;
    if (e == "auto") budget = opt.budget > 0 ? opt.budget : opt.budget == 0 ? std::max<long long>(200000, 50LL * n) : -1;
    ch.lazy.reset(new LazyBackend(x, d, maxdim, centroid_bound(x, d), scale, budget, e == "auto" ? opt.heap_cap : -1));
    ch.reason = d > 6 || (d == 6 && maxdim <= 1) ? "high dimension" : "the triangulation would be degenerate or too large";
    return ch;
}

}  // namespace cechd
}  // namespace perseus
