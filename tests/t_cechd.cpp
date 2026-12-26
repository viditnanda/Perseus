// Čech filtrations of points in R^d (cechd.hpp) against a brute-force Čech complex.
//   ./t_cechd [trials]
#include "perseus/cechd.hpp"
#include "perseus/cech_any.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
#include <random>
#include <map>
#include <set>

using namespace perseus;
static int failures = 0, checks = 0;
static void check(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; printf("FAIL %s\n", what.c_str()); fflush(stdout); } }
typedef std::vector<double> Pt;

static double meb2(const std::vector<Pt>& S) {
    int m = (int)S.size(), D = (int)S[0].size(); double best = std::numeric_limits<double>::infinity();
    for (int mask = 1; mask < (1 << m); ++mask) {
        std::vector<Pt> T; for (int i = 0; i < m; ++i) if (mask >> i & 1) T.push_back(S[i]);
        int k = (int)T.size() - 1; std::vector<double> c = T[0];
        if (k > 0) {
            std::vector<std::vector<double>> u(k, std::vector<double>(D)), G(k, std::vector<double>(k + 1));
            for (int j = 0; j < k; ++j) for (int a = 0; a < D; ++a) u[j][a] = T[j + 1][a] - T[0][a];
            for (int j = 0; j < k; ++j) { for (int l = 0; l < k; ++l) { double s = 0; for (int a = 0; a < D; ++a) s += u[j][a] * u[l][a]; G[j][l] = 2 * s; } double s = 0; for (int a = 0; a < D; ++a) s += u[j][a] * u[j][a]; G[j][k] = s; }
            bool sing = false; double scale = 0; for (int r = 0; r < k; ++r) scale = std::max(scale, std::fabs(G[r][r]));
            for (int col = 0; col < k && !sing; ++col) {
                int piv = col; for (int r = col + 1; r < k; ++r) if (std::fabs(G[r][col]) > std::fabs(G[piv][col])) piv = r;
                if (std::fabs(G[piv][col]) <= 1e-12 * scale) { sing = true; break; }
                std::swap(G[col], G[piv]);
                for (int r = 0; r < k; ++r) if (r != col) { double f = G[r][col] / G[col][col]; for (int a = col; a <= k; ++a) G[r][a] -= f * G[col][a]; }
            }
            if (sing) continue;
            for (int j = 0; j < k; ++j) { double mu = G[j][k] / G[j][j]; for (int a = 0; a < D; ++a) c[a] += mu * u[j][a]; }
        }
        double r2 = 0; for (int a = 0; a < D; ++a) r2 += (T[0][a] - c[a]) * (T[0][a] - c[a]);
        bool ok = true;
        for (auto& s : S) { double q = 0; for (int a = 0; a < D; ++a) q += (s[a] - c[a]) * (s[a] - c[a]); if (q > r2 * (1 + 1e-10) + 1e-300) { ok = false; break; } }
        if (ok) best = std::min(best, r2);
    }
    return best;
}
static FilteredComplex brute_cech(const std::vector<Pt>& X, int top, double thr2) {
    SimplicialBuilder B; int n = (int)X.size();
    std::vector<int> s;
    std::function<void(int)> rec = [&](int start) {
        if (!s.empty()) {
            std::vector<Pt> S; for (int i : s) S.push_back(X[i]);
            double v = s.size() == 1 ? 0 : meb2(S);
            if (v > thr2) return;
            B.add(s, v);
        }
        if ((int)s.size() == top + 1) return;
        for (int i = start; i < n; ++i) { s.push_back(i); rec(i + 1); s.pop_back(); }
    };
    rec(0);
    return B.build();
}
typedef std::vector<std::multiset<std::pair<double, double>>> Bars;
static Bars canon(const Barcode& b, int maxdim, std::vector<double>& pool) {
    Bars out(maxdim + 1);
    for (int k = 0; k <= maxdim && k < (int)b.size(); ++k)
        for (auto& x : b[k]) {
            if (std::isfinite(x.death) && x.death - x.birth <= 1e-9 * std::max(1.0, std::fabs(x.death))) continue;
            out[k].insert({x.birth, x.death}); pool.push_back(x.birth); if (std::isfinite(x.death)) pool.push_back(x.death);
        }
    return out;
}
static bool same_bars(const Barcode& a, const Barcode& b, int maxdim, std::string& why) {
    std::vector<double> pool; Bars A = canon(a, maxdim, pool), B = canon(b, maxdim, pool);
    std::sort(pool.begin(), pool.end());
    std::map<double, double> rep; double cur = std::numeric_limits<double>::quiet_NaN();
    for (double v : pool) { if (std::isnan(cur) || v - cur > 1e-9 * std::max(1.0, std::fabs(v))) cur = v; rep[v] = cur; }
    auto R = [&](double v) { return std::isfinite(v) ? rep[v] : v; };
    for (int k = 0; k <= maxdim; ++k) {
        std::multiset<std::pair<double, double>> x, y;
        for (auto& p : A[k]) x.insert({R(p.first), R(p.second)});
        for (auto& p : B[k]) y.insert({R(p.first), R(p.second)});
        if (x != y) { why = "degree " + std::to_string(k) + ": " + std::to_string(x.size()) + " vs " + std::to_string(y.size()) + " bars"; return false; }
    }
    return true;
}
struct Result { Barcode f2, f3, q; std::string bad; };
static Result solve_all(const FilteredComplex& C, int maxdim) {
    Result r; Prepared P(C); int md = std::min(maxdim, std::max(0, P.D));
    ExplicitBackend be(P, md);
    r.f2 = run_field(be, 2, 0, md, nullptr).bars; r.f3 = run_field(be, 3, 0, md, nullptr).bars;
    auto q = certify(be); r.q = q.first.bars; for (auto& b : q.second.bad) r.bad += b.str() + " ";
    return r;
}
static std::vector<double> flat(const std::vector<Pt>& X) { std::vector<double> v; for (auto& p : X) v.insert(v.end(), p.begin(), p.end()); return v; }

static void compare(const std::string& name, const std::vector<Pt>& X, int maxdim, double thr = std::numeric_limits<double>::infinity()) {
    int D = (int)X[0].size(); maxdim = std::min({maxdim, D - 1, 3}); if (getenv("T_VERBOSE")) fprintf(stderr, "%s\n", name.c_str());
    cechd::Builder bld; FilteredComplex M = bld.run(flat(X), D, maxdim, thr, cechd::Scale::Squared);
    std::string v = M.validate(true); check(v.empty(), name + ": Morse complex valid, d o d = 0 (" + v + ")");
    std::vector<Pt> U = X; std::sort(U.begin(), U.end()); U.erase(std::unique(U.begin(), U.end()), U.end());
    FilteredComplex B = brute_cech(U, maxdim + 1, std::isfinite(thr) ? thr * thr : std::numeric_limits<double>::infinity());
    Result a = solve_all(M, maxdim), b = solve_all(B, maxdim);
    std::string why;
    check(same_bars(a.f2, b.f2, maxdim, why), name + ": F_2 (" + why + ")");
    check(same_bars(a.f3, b.f3, maxdim, why), name + ": F_3 (" + why + ")");
    check(same_bars(a.q, b.q, maxdim, why), name + ": Q (" + why + ")");
    check(a.bad == b.bad, name + ": bad primes '" + a.bad + "' vs '" + b.bad + "'");
    // the Delaunay route (no threshold; affinely spanning inputs only)
    if (!std::isfinite(thr)) {
        cechd::Builder bd; bool ok = false; FilteredComplex M2 = bd.run_delaunay(flat(X), D, maxdim, cechd::Scale::Squared, ok);
        if (ok) {
            std::string v2 = M2.validate(true); check(v2.empty(), name + ": Delaunay Morse complex valid (" + v2 + ")");
            Result c = solve_all(M2, maxdim);
            check(same_bars(c.f2, b.f2, maxdim, why), name + ": Delaunay F_2 (" + why + ")");
            check(same_bars(c.q, b.q, maxdim, why), name + ": Delaunay Q (" + why + ")");
            check(c.bad == b.bad, name + ": Delaunay bad primes '" + c.bad + "' vs '" + b.bad + "'");
        }
    }
    // the lazy cohomology engine as a backend: F_2, F_3, and Q with its certificate
    try {
        cechd::LazyBackend lb(flat(X), D, maxdim, thr, cechd::Scale::Squared);
        int md = lb.maxdim();
        Result c; c.f2 = run_field(lb, 2, 0, md, nullptr).bars; c.f3 = run_field(lb, 3, 0, md, nullptr).bars;
        auto q = certify(lb); c.q = q.first.bars; for (auto& bp : q.second.bad) c.bad += bp.str() + " ";
        check(same_bars(c.f2, b.f2, maxdim, why), name + ": lazy backend F_2 (" + why + ")");
        check(same_bars(c.f3, b.f3, maxdim, why), name + ": lazy backend F_3 (" + why + ")");
        check(same_bars(c.q, b.q, maxdim, why), name + ": lazy backend Q (" + why + ")");
        check(c.bad == b.bad, name + ": lazy backend bad primes '" + c.bad + "' vs '" + b.bad + "'");
        CertifyOptions fo; fo.mode = "fast"; auto qf = certify(lb, fo);
        check(same_bars(qf.first.bars, b.q, maxdim, why), name + ": lazy backend Q, fast mode (" + why + ")");
    } catch (std::exception& e) { check(false, name + ": lazy backend threw " + e.what()); }
    // the lazy cohomology engine (F_2)
    try {
        cechd::Builder lz; auto L = lz.lazy_f2(flat(X), D, maxdim, thr);
        Barcode lb(L.size());
        for (size_t k = 0; k < L.size(); ++k) for (auto& q : L[k]) { Bar x; x.birth = q.first; x.death = q.second; lb[k].push_back(x); }
        check(same_bars(lb, b.f2, maxdim, why), name + ": lazy F_2 (" + why + ")");
    } catch (std::exception& e) { check(false, name + ": lazy threw " + e.what()); }
}

// every degree up to D - 1, with the wide builders: the explicit and the Delaunay route against brute force
template <int KV> static void compare_all_degrees(const std::string& name, const std::vector<Pt>& X) {
    const int D = (int)X[0].size(), md = D - 1; std::string why;
    std::vector<Pt> U = X; std::sort(U.begin(), U.end()); U.erase(std::unique(U.begin(), U.end()), U.end());
    Result b = solve_all(brute_cech(U, md + 1, std::numeric_limits<double>::infinity()), md);
    auto one = [&](const FilteredComplex& C, const std::string& route) {
        const std::string v = C.validate(true); check(v.empty(), name + ", " + route + ": valid (" + v + ")");
        Result a = solve_all(C, md);
        check(same_bars(a.f2, b.f2, md, why), name + ", " + route + ": F_2 (" + why + ")"); check(same_bars(a.f3, b.f3, md, why), name + ", " + route + ": F_3 (" + why + ")");
        check(same_bars(a.q, b.q, md, why), name + ", " + route + ": Q (" + why + ")"); check(a.bad == b.bad, name + ", " + route + ": bad primes '" + a.bad + "' vs '" + b.bad + "'");
    };
    { cechd::BuilderT<KV> bl; one(bl.run(flat(X), D, md, std::numeric_limits<double>::infinity(), cechd::Scale::Squared), "explicit"); }
    { cechd::BuilderT<KV> bl; bool ok = false; FilteredComplex C = bl.run_delaunay(flat(X), D, md, cechd::Scale::Squared, ok); if (ok) one(C, "delaunay"); }
}

int main(int argc, char** argv) {
    int trials = argc > 1 ? atoi(argv[1]) : 10;
    std::mt19937_64 R(7);
    std::uniform_real_distribution<double> U(0, 1); std::normal_distribution<double> G(0, 1);
    for (int t = 0; t < trials; ++t) {
        for (int D : {2, 3, 4, 5, 7}) {
            int n = D <= 3 ? 16 : 13, md = std::min(D - 1, 3);
            std::vector<Pt> X(n, Pt(D)); for (auto& p : X) for (auto& c : p) c = U(R);
            compare("generic d=" + std::to_string(D) + " #" + std::to_string(t), X, md);
            compare("generic thr d=" + std::to_string(D) + " #" + std::to_string(t), X, md, 0.25 + 0.1 * D);
            for (auto& p : X) for (auto& c : p) c = (double)(R() % 3);       // small integers: duplicates, cospherical, coplanar
            compare("int3 d=" + std::to_string(D) + " #" + std::to_string(t), X, md);
            compare("int3 thr d=" + std::to_string(D) + " #" + std::to_string(t), X, md, 1.2);
            std::vector<Pt> Y(n, Pt(D)); for (auto& p : Y) { double a = U(R), b = U(R); for (int c = 0; c < D; ++c) p[c] = (c % 2 ? a : b) * (c + 1); }   // a 2-plane
            compare("plane d=" + std::to_string(D) + " #" + std::to_string(t), Y, md);
            std::vector<Pt> Z(n, Pt(D)); for (auto& p : Z) { double s = 0; for (auto& c : p) { c = G(R); s += c * c; } for (auto& c : p) c /= std::sqrt(s); }   // sphere
            compare("sphere d=" + std::to_string(D) + " #" + std::to_string(t), Z, md, 0.8);
        }
    }
    // all degrees
    for (int t = 0; t < std::max(1, trials / 2); ++t) for (int D : {5, 6, 7, 8}) {
        const int n = D + 3 + (int)(R() % 2); const std::string s = " d=" + std::to_string(D) + " #" + std::to_string(t);
        auto run = [&](const std::string& nm, const std::vector<Pt>& Z) { if (D <= 7) compare_all_degrees<8>(nm + s, Z); if (D == 8 || t == 0) compare_all_degrees<12>(nm + s + " wide", Z); };
        std::vector<Pt> X(n, Pt(D)); for (auto& p : X) for (auto& c : p) c = U(R);
        run("all degrees, generic", X);
        for (auto& p : X) { double s2 = 0; for (auto& c : p) { c = G(R); s2 += c * c; } for (auto& c : p) c /= std::sqrt(s2); } run("all degrees, sphere", X);
        for (auto& p : X) for (auto& c : p) c = (double)(R() % 3); run("all degrees, integers", X);
        X.assign(D + 1, Pt(D, 0.0)); for (int i = 0; i < D; ++i) X[i][i] = 1; X[D].assign(D, 1.0 / D); X.push_back(Pt(D, 0.0)); run("all degrees, simplex", X);
        X.clear(); for (int i = 0; i < D; ++i) for (int sg : {-1, 1}) { Pt p(D, 0.0); p[i] = sg; X.push_back(p); } if (D == 5) run("all degrees, cross-polytope", X);   // H_{d-1} = one bar
    }
    // high dimension: the filtered predicates run on the squared-distance matrix
    for (int t = 0; t < std::max(1, trials / 3); ++t) {
        int D = 17 + t % 4, n = 12;
        std::vector<Pt> X(n, Pt(D)); for (auto& p : X) for (auto& c : p) c = U(R);
        compare("generic d=" + std::to_string(D) + " #" + std::to_string(t), X, 3);
        compare("generic thr d=" + std::to_string(D) + " #" + std::to_string(t), X, 2, 1.1);
        for (auto& p : X) for (auto& c : p) c = (double)(R() % 2);
        compare("int2 d=" + std::to_string(D) + " #" + std::to_string(t), X, 2);
    }
    // the hypercube {0,1}^d (maximally cospherical) and a line
    for (int D : {3, 4}) { std::vector<Pt> H; for (int m = 0; m < (1 << D); ++m) { Pt p(D); for (int c = 0; c < D; ++c) p[c] = m >> c & 1; H.push_back(p); } compare("cube d=" + std::to_string(D), H, D == 3 ? 2 : 2); }
    { std::vector<Pt> L; for (int i = 0; i < 9; ++i) L.push_back({(double)(i * i % 7), 2.0 * (i * i % 7), 0, 1}); compare("collinear d=4", L, 2); }
    // larger inputs, each route against the explicit engine: torsion (RP^2 in R^4 has H1 = Z/2, so 2 is a bad
    // prime) and a long H1 bar (a 2-torus in R^7, where the lazy engine gives up on its budget)
    {
        auto same_q = [&](const std::string& name, cechd::Choice& a, cechd::Choice& b, int md) {
            auto solveQ = [&](cechd::Choice& c, std::string& bad) {
                std::pair<BRun<cechd::LazyBackend::Clear>, Certificate> q1; std::pair<BRun<ExplicitBackend::Clear>, Certificate> q2;
                if (c.lazy) { q1 = certify(*c.lazy); for (auto& x : q1.second.bad) bad += x.str() + " "; return q1.first.bars; }
                Prepared P(c.complex); ExplicitBackend be(P, md); q2 = certify(be); for (auto& x : q2.second.bad) bad += x.str() + " "; return q2.first.bars;
            };
            std::string ba, bb, why; Barcode A = solveQ(a, ba), B = solveQ(b, bb);
            check(same_bars(A, B, md, why), name + ": " + a.engine + " vs " + b.engine + " over Q (" + why + ")");
            check(ba == bb, name + ": bad primes '" + ba + "' vs '" + bb + "'");
            return ba;
        };
        std::vector<double> X; std::mt19937_64 Q(11); std::normal_distribution<double> N(0, 1);
        for (int i = 0; i < 700; ++i) { double x = N(Q), y = N(Q), z = N(Q), r = std::sqrt(x * x + y * y + z * z); x /= r; y /= r; z /= r; X.insert(X.end(), {x * x - y * y, x * y, x * z, y * z}); }
        cechd::ChooseOptions o;
        { cechd::Builder b; cechd::Choice e; e.engine = "explicit"; e.complex = b.run(X, 4, 2, 0.3, cechd::Scale::Squared);
          cechd::Choice l; l.engine = "lazy"; l.lazy.reset(new cechd::LazyBackend(X, 4, 2, 0.3, cechd::Scale::Squared));
          std::string bad = same_q("RP^2 thr", e, l, 2); check(bad == "2 ", "RP^2: 2 is a bad prime (got '" + bad + "')"); }
        {   // the Delaunay route has no threshold: truncate its Q barcode at 0.3^2 and compare
            o.engine = "delaunay"; cechd::Choice dl = cechd::choose(X, 4, 2, cechd::Scale::Squared, o);
            Prepared P(dl.complex); ExplicitBackend be(P, 2); auto q = certify(be);
            std::string bad; for (auto& x : q.second.bad) bad += x.str() + " ";
            check(bad == "2 ", "RP^2 (delaunay): 2 is a bad prime (got '" + bad + "')");
            Barcode T(3); for (int k = 0; k <= 2 && k < (int)q.first.bars.size(); ++k) for (auto x : q.first.bars[k]) { if (x.birth > 0.09) continue; if (x.death > 0.09) x.death = INFINITY; T[k].push_back(x); }
            for (auto& v : T) std::sort(v.begin(), v.end());
            cechd::Builder b; FilteredComplex C = b.run(X, 4, 2, 0.3, cechd::Scale::Squared); Prepared P2(C); ExplicitBackend be2(P2, 2);
            std::string why; check(same_bars(T, certify(be2).first.bars, 2, why), "RP^2: delaunay truncated vs explicit thr over Q (" + why + ")");
        }
        std::vector<double> T; std::uniform_real_distribution<double> U2(0, 2 * M_PI);
        std::vector<double> Rm(49); for (auto& v : Rm) v = N(Q);
        for (int i = 0; i < 300; ++i) { double a = U2(Q), c = U2(Q), p[7] = {std::cos(a), std::sin(a), std::cos(c), std::sin(c), 0, 0, 0};
            for (int j = 0; j < 7; ++j) { double s2 = 0.01 * N(Q); for (int k = 0; k < 7; ++k) s2 += Rm[j * 7 + k] * p[k]; T.push_back(s2); } }
        o.engine = "auto"; o.max_matrix = 0; o.budget = 2000; cechd::Choice au = cechd::choose(T, 7, 1, cechd::Scale::Radius, o);
        bool gave = false; try { run_field(*au.lazy, 2, 0, 1, nullptr); } catch (const cechd::Builder::BudgetExceeded&) { gave = true; }
        check(gave, "torus: the lazy engine gives up on a small budget");
        o.engine = "explicit"; cechd::Choice ex = cechd::choose(T, 7, 1, cechd::Scale::Radius, o);
        check(ex.threshold < cechd::centroid_bound(T, 7), "torus: the Gabriel threshold is below the enclosing bound");
        o.engine = "lazy"; cechd::Choice lz = cechd::choose(T, 7, 1, cechd::Scale::Radius, o);
        same_q("torus R^7", ex, lz, 1);
    }
    printf("%d checks, %d failures\n", checks, failures);
    return failures != 0;
}
