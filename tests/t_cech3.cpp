// Čech / alpha filtrations of points in R^3 (cech3.hpp) against a brute-force Čech complex.
//
// For small point sets the full Čech filtration (every simplex up to dimension 3, born at the squared
// radius of its minimum enclosing ball) is built directly and reduced by the explicit engine; the Morse
// complex from cech3.hpp must give the same barcode over F_2, F_3 and Q, with the same bad primes. Inputs
// cover generic clouds and the degenerate ones the symbolic perturbation exists for: integer grids,
// lattices, cospherical and coplanar integer points, collinear points, duplicates. Also checked: d o d = 0
// over Z, invariance under permuting the input and under exact dyadic rescaling, and the value scales.
//   ./t_cech3 [trials]
#include "perseus/cech3.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
#include <random>
#include <map>
#include <set>

using namespace perseus;

static int failures = 0, checks = 0;
static void check(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; printf("FAIL %s\n", what.c_str()); } }

typedef std::array<double, 3> Pt;

// squared radius of the minimum enclosing ball: the smallest enclosing circumball of a subset
static double meb2(const std::vector<Pt>& S) {
    double best = std::numeric_limits<double>::infinity();
    int m = (int)S.size();
    for (int mask = 1; mask < (1 << m); ++mask) {
        std::vector<Pt> T; for (int i = 0; i < m; ++i) if (mask >> i & 1) T.push_back(S[i]);
        int k = (int)T.size() - 1;
        double c[3] = {T[0][0], T[0][1], T[0][2]};
        if (k > 0) {   // centre = T0 + sum mu_j u_j with 2 G mu = |u_j|^2 (Gram system, Gaussian elimination)
            double u[3][3], G[3][4];
            for (int j = 0; j < k; ++j) for (int a = 0; a < 3; ++a) u[j][a] = T[j + 1][a] - T[0][a];
            for (int j = 0; j < k; ++j) { for (int l = 0; l < k; ++l) G[j][l] = 2 * (u[j][0] * u[l][0] + u[j][1] * u[l][1] + u[j][2] * u[l][2]); G[j][k] = u[j][0] * u[j][0] + u[j][1] * u[j][1] + u[j][2] * u[j][2]; }
            bool sing = false;
            for (int col = 0; col < k && !sing; ++col) {
                int piv = col; for (int r = col + 1; r < k; ++r) if (std::fabs(G[r][col]) > std::fabs(G[piv][col])) piv = r;
                double scale = 0; for (int r = 0; r < k; ++r) scale = std::max(scale, std::fabs(G[r][r]));
                if (std::fabs(G[piv][col]) <= 1e-12 * scale) { sing = true; break; }
                for (int a = 0; a <= k; ++a) std::swap(G[col][a], G[piv][a]);
                for (int r = 0; r < k; ++r) if (r != col) { double f = G[r][col] / G[col][col]; for (int a = col; a <= k; ++a) G[r][a] -= f * G[col][a]; }
            }
            if (sing) continue;
            for (int j = 0; j < k; ++j) { double mu = G[j][k] / G[j][j]; for (int a = 0; a < 3; ++a) c[a] += mu * u[j][a]; }
        }
        double r2 = 0; for (int a = 0; a < 3; ++a) r2 += (T[0][a] - c[a]) * (T[0][a] - c[a]);
        bool ok = true;
        for (auto& s : S) { double d = 0; for (int a = 0; a < 3; ++a) d += (s[a] - c[a]) * (s[a] - c[a]); if (d > r2 * (1 + 1e-10) + 1e-300) { ok = false; break; } }
        if (ok) best = std::min(best, r2);
    }
    return best;
}
static FilteredComplex brute_cech(const std::vector<Pt>& X) {
    // every simplex up to dimension 3 with its own minimum enclosing ball (a face's ball is never larger
    // than a coface's, so the builder's "minimum over cofaces" rule leaves these births in place)
    SimplicialBuilder B; int n = (int)X.size();
    for (int a = 0; a < n; ++a) {
        B.add({a}, 0);
        for (int b = a + 1; b < n; ++b) {
            B.add({a, b}, meb2({X[a], X[b]}));
            for (int c = b + 1; c < n; ++c) {
                B.add({a, b, c}, meb2({X[a], X[b], X[c]}));
                for (int d = c + 1; d < n; ++d) B.add({a, b, c, d}, meb2({X[a], X[b], X[c], X[d]}));
            }
        }
    }
    return B.build();
}

// barcodes with values matched up to 1e-9 (the brute force computes radii in floating point); bars shorter
// than that are dropped on both sides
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
static std::vector<double> flat(const std::vector<Pt>& X) { std::vector<double> v; for (auto& p : X) v.insert(v.end(), p.begin(), p.end()); return v; }

struct Result { Barcode f2, f3, q; std::string bad; };
static Result solve_all(const FilteredComplex& C, int maxdim) {
    Result r; Prepared P(C);
    int md = std::min(maxdim, std::max(0, P.D));
    ExplicitBackend be(P, md);
    r.f2 = run_field(be, 2, 0, md, nullptr).bars;
    r.f3 = run_field(be, 3, 0, md, nullptr).bars;
    auto q = certify(be); r.q = q.first.bars;
    for (auto& b : q.second.bad) r.bad += b.str() + " ";
    return r;
}

static void compare(const std::string& name, const std::vector<Pt>& X) {
    const int maxdim = 2;
    FilteredComplex M = cech3::morse_complex(flat(X), maxdim, cech3::Scale::Squared);
    check(M.validate(true).empty(), name + ": Morse complex valid, d o d = 0 over Z (" + M.validate(true) + ")");
    std::vector<Pt> U = X; std::sort(U.begin(), U.end()); U.erase(std::unique(U.begin(), U.end()), U.end());
    FilteredComplex B = brute_cech(U);
    Result a = solve_all(M, maxdim), b = solve_all(B, maxdim);
    std::string why; bool ok;
    ok = same_bars(a.f2, b.f2, maxdim, why); check(ok, name + ": F_2 barcode = brute-force Cech (" + why + ")");
    ok = same_bars(a.f3, b.f3, maxdim, why); check(ok, name + ": F_3 barcode = brute-force Cech (" + why + ")");
    ok = same_bars(a.q, b.q, maxdim, why); check(ok, name + ": Q barcode = brute-force Cech (" + why + ")");
    check(a.bad == b.bad, name + ": same bad primes [" + a.bad + "] [" + b.bad + "]");
}

int main(int argc, char** argv) {
    int trials = argc > 1 ? atoi(argv[1]) : 20;
    std::mt19937_64 g(2026);
    auto unif = [&](double lo, double hi) { return lo + (hi - lo) * (double)(g() >> 11) * (1.0 / 9007199254740992.0); };
    for (int t = 0; t < trials; ++t) {
        int n = 8 + (int)(g() % 16);
        std::vector<Pt> X;
        switch (t % 9) {
        case 0: for (int i = 0; i < n; ++i) X.push_back({unif(0, 1), unif(0, 1), unif(0, 1)}); break;                       // generic
        case 1: for (int i = 0; i < n; ++i) X.push_back({(double)(g() % 4), (double)(g() % 4), (double)(g() % 4)}); break;  // small integers: ties everywhere
        case 2: for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) for (int z = 0; z < 2 + (int)(t % 2); ++z) X.push_back({(double)x, (double)y, (double)z}); break;   // grid
        case 3: { std::vector<Pt> R; for (int x = -5; x <= 5; ++x) for (int y = -5; y <= 5; ++y) for (int z = -5; z <= 5; ++z) if (x * x + y * y + z * z == 25) R.push_back({(double)x, (double)y, (double)z});
                  std::shuffle(R.begin(), R.end(), g); X.assign(R.begin(), R.begin() + std::min<size_t>(R.size(), n)); break; }   // cospherical
        case 4: for (int i = 0; i < n; ++i) X.push_back({unif(0, 1), unif(0, 1), 0.0}); break;                                 // coplanar
        case 5: for (int i = 0; i < n; ++i) X.push_back({(double)(g() % 5), (double)(g() % 5), 0.0}); break;                    // coplanar integer (cocircular)
        case 6: for (int i = 0; i < std::min(n, 9); ++i) { double s = unif(0, 1); X.push_back({s, 2 * s, 3 * s}); } break;     // collinear up to rounding
        case 7: { for (int i = 0; i < n / 2; ++i) X.push_back({unif(0, 1), unif(0, 1), unif(0, 1)}); size_t m = X.size(); for (size_t i = 0; i < m; i += 2) X.push_back(X[i]); break; }   // duplicates
        default: { double h = 0.5; for (int x = 0; x < 2; ++x) for (int y = 0; y < 2; ++y) for (int z = 0; z < 2; ++z) { X.push_back({x * 1.0, y * 1.0, z * 1.0}); X.push_back({x + h, y + h, z * 1.0}); X.push_back({x + h, y * 1.0, z + h}); } break; }   // FCC piece
        }
        compare("trial " + std::to_string(t) + " (kind " + std::to_string(t % 9) + ", n=" + std::to_string(X.size()) + ")", X);
    }
    // tiny inputs
    compare("one point", {{1, 2, 3}});
    compare("two points", {{0, 0, 0}, {1, 1, 1}});
    compare("three points", {{0, 0, 0}, {1, 0, 0}, {0, 2, 0}});
    compare("regular tetrahedron", {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}});
    // invariances on a larger cloud: input order, exact dyadic rescaling, value scales
    {
        std::vector<Pt> X; for (int i = 0; i < 400; ++i) X.push_back({(double)(g() % 9), (double)(g() % 9), (double)(g() % 9)});
        std::vector<Pt> Y = X; std::shuffle(Y.begin(), Y.end(), g);
        std::vector<Pt> Z = X; for (auto& p : Z) for (double& c : p) c = 0.25 * c + 0.5;   // values scale by 1/16
        Result a = solve_all(cech3::morse_complex(flat(X), 2, cech3::Scale::Squared), 2);
        Result b = solve_all(cech3::morse_complex(flat(Y), 2, cech3::Scale::Squared), 2);
        Result c = solve_all(cech3::morse_complex(flat(Z), 2, cech3::Scale::Squared), 2);
        for (auto& v : c.q) for (auto& x : v) { x.birth *= 16; if (std::isfinite(x.death)) x.death *= 16; }
        std::string why; bool ok;
        ok = same_bars(a.q, b.q, 2, why); check(ok, "permuting the input does not change the barcode (" + why + ")");
        ok = same_bars(a.q, c.q, 2, why); check(ok, "exact dyadic rescaling rescales the barcode (" + why + ")");
        Result r = solve_all(cech3::morse_complex(flat(X), 2, cech3::Scale::Radius), 2);
        Result d = solve_all(cech3::morse_complex(flat(X), 2, cech3::Scale::Diameter), 2);
        for (auto& v : r.q) for (auto& x : v) { x.birth *= x.birth; if (std::isfinite(x.death)) x.death *= x.death; }
        for (auto& v : d.q) for (auto& x : v) { x.birth = x.birth * x.birth / 4; if (std::isfinite(x.death)) x.death = x.death * x.death / 4; }
        ok = same_bars(a.q, r.q, 2, why); check(ok, "radius scale = sqrt of the squared scale (" + why + ")");
        ok = same_bars(a.q, d.q, 2, why); check(ok, "diameter scale = 2 sqrt of the squared scale (" + why + ")");
        cech3::Stats st; FilteredComplex M = cech3::morse_complex(flat(X), 2, cech3::Scale::Squared, &st);
        check(st.integral && st.duplicates > 0, "integer input takes the exact integral path and removes duplicates");
        check(M.validate(true).empty(), "400-point integer cloud: d o d = 0 over Z");
    }
    printf("t_cech3: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
