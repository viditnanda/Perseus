// The edge engine for Čech H_0 and H_1 (cech_h1.hpp) against a brute-force Čech complex, and its exact values.
//   ./t_cech_h1 [trials]
#include "perseus/cech_h1.hpp"
#include "perseus/cechd.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
#include <functional>
#include <random>
#include <map>
#include <set>
using namespace perseus;
static int failures = 0, checks = 0;
static void check(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; if (failures < 40) printf("FAIL %s\n", what.c_str()); fflush(stdout); } }
typedef std::vector<double> Cloud;       // n * d
typedef long double R;

// squared radius of the smallest enclosing ball of at most three points
static R sq(const Cloud& X, int d, int a, int b) { R s = 0; for (int c = 0; c < d; ++c) { R z = (R)X[(size_t)a * d + c] - (R)X[(size_t)b * d + c]; s += z * z; } return s; }
static R tri(R x, R y, R z) { R m = std::max({x, y, z}); if (x + y + z <= 2 * m) return m / 4; R den = 2 * (x * y + y * z + z * x) - x * x - y * y - z * z; return std::max(m / 4, x * y * z / den); }
static FilteredComplex brute(const Cloud& X, int d) {
    const int n = (int)(X.size() / d); FilteredComplex C; std::vector<std::vector<int>> id(n, std::vector<int>(n, -1));
    for (int i = 0; i < n; ++i) C.add_cell(0, 0, {});
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) id[i][j] = C.add_cell(1, (double)(sq(X, d, i, j) / 4), {{i, -1}, {j, 1}});
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) for (int k = j + 1; k < n; ++k)
        C.add_cell(2, std::max({(double)tri(sq(X, d, i, j), sq(X, d, j, k), sq(X, d, i, k)), C.birth[id[i][j]], C.birth[id[j][k]], C.birth[id[i][k]]}), {{id[i][j], 1}, {id[j][k], 1}, {id[i][k], -1}});
    return C;
}
// bars longer than 'tol' (relative), compared with endpoints equal up to 'tol'
static bool same(const Barcode& a, const Barcode& b, double tol, std::string& why) {
    for (int k = 0; k <= 1; ++k) {
        auto get = [&](const Barcode& B) { std::vector<Bar> v; if (k < (int)B.size()) for (auto& x : B[k]) if (!(x.death - x.birth <= tol * x.death)) v.push_back(x); return v; };
        std::vector<Bar> A = get(a), Bv = get(b);
        if (A.size() != Bv.size()) { why = "H" + std::to_string(k) + ": " + std::to_string(A.size()) + " vs " + std::to_string(Bv.size()) + " bars"; return false; }
        std::sort(Bv.begin(), Bv.end()); std::vector<char> used(Bv.size(), 0); auto eq = [&](double p, double q) { return p == q || std::fabs(p - q) <= tol * std::fabs(q); };
        for (auto& x : A) { bool hit = false; for (size_t i = 0; i < Bv.size() && !hit; ++i) if (!used[i] && eq(x.birth, Bv[i].birth) && eq(x.death, Bv[i].death)) used[i] = hit = true; if (!hit) { why = "H" + std::to_string(k) + ": no match for a bar"; return false; } }
    }
    return true;
}
struct Res { Barcode f2, f3, q; std::string bad; };
static Res solve(const FilteredComplex& C, int dir) {
    Prepared P(C); int md = std::min(1, std::max(0, P.D)); ExplicitBackend be(P, md, dir); Res r;
    r.f2 = run_field(be, 2, 0, md, nullptr).bars; r.f3 = run_field(be, 3, 0, md, nullptr).bars;
    auto q = certify(be); r.q = q.first.bars; for (auto& b : q.second.bad) r.bad += b.str() + " "; return r;
}
static long long extras = 0, swaps = 0;
static void compare(const std::string& name, const Cloud& X, int d) {
    static int turn = 0; const int width = (const int[]){4, 3, 1}[turn++ % 3];     // every vector width in turn
    cech_h1::Engine E(width, 1 + turn / 3 % 3); FilteredComplex C = E.run(X, d, [](double r2) { return r2; }); extras += (long long)E.st.extra; swaps += E.st.swaps;
    const std::string v = C.validate(true); check(v.empty(), name + ": valid (" + v + ")");
    Cloud U; { std::set<std::vector<double>> S; for (size_t i = 0; i < X.size(); i += d) { std::vector<double> p(X.begin() + i, X.begin() + i + d); if (S.insert(p).second) U.insert(U.end(), p.begin(), p.end()); } }
    Res a = solve(C, ExplicitBackend::HOMOLOGY), b = solve(brute(U, d), ExplicitBackend::COHOMOLOGY); std::string why;
    check(same(a.f2, b.f2, 1e-12, why), name + ": F_2 (" + why + ")"); check(same(a.f3, b.f3, 1e-12, why), name + ": F_3 (" + why + ")");
    check(same(a.q, b.q, 1e-12, why), name + ": Q (" + why + ")"); check(a.bad == b.bad, name + ": bad primes '" + a.bad + "' vs '" + b.bad + "'");
}
int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 20; std::mt19937_64 g(argc > 2 ? atoi(argv[2]) : 7); std::uniform_real_distribution<double> u(0, 1); std::normal_distribution<double> nd;
    auto I = [&](int lo, int hi) { return lo + (int)(g() % (uint64_t)(hi - lo + 1)); };
    for (int t = 0; t < T; ++t) {
        const std::string s = " #" + std::to_string(t); const int d = I(2, 12), n = I(2, 45); Cloud X;
        for (int i = 0; i < n * d; ++i) X.push_back(u(g));
        compare("uniform R^" + std::to_string(d) + s, X, d);
        X.clear(); for (int i = 0; i < n * d; ++i) X.push_back(I(0, 2)); compare("small integers R^" + std::to_string(d) + s, X, d);
        X.clear(); for (int i = 0; i < n * d; ++i) X.push_back(0.1 * I(0, 3)); compare("tenths R^" + std::to_string(d) + s, X, d);       // near ties of every kind
        X.clear(); for (int i = 0; i < n; ++i) { std::vector<double> p(d); double r = 0; for (auto& c : p) { c = nd(g); r += c * c; } for (auto c : p) X.push_back(c / std::sqrt(r)); } compare("sphere R^" + std::to_string(d) + s, X, d);
        X.clear(); for (int i = 0; i < n; ++i) { double a = 2 * M_PI * i / n; X.push_back(std::cos(a)); X.push_back(std::sin(a)); for (int c = 2; c < d; ++c) X.push_back(0); } compare("regular polygon R^" + std::to_string(d) + s, X, d);
        X.clear(); for (int i = 0; i < n; ++i) { double a = u(g); for (int c = 0; c < d; ++c) X.push_back(c == 0 ? a : 1e-5 * a * a * c + (t % 2 ? 1e-7 * u(g) : 0)); } compare("nearly collinear R^" + std::to_string(d) + s, X, d);
        X.clear(); { std::vector<double> c; for (int i = 0; i < 4 * d; ++i) c.push_back(u(g)); for (int i = 0; i < n; ++i) { int k = I(0, 3); for (int j = 0; j < d; ++j) X.push_back(c[(size_t)k * d + j] + 1e-6 * u(g)); } } compare("tight clusters R^" + std::to_string(d) + s, X, d);
        X.clear(); for (int i = 0; i < n; ++i) { double a = 2 * M_PI * u(g), b = 2 * M_PI * u(g); X.insert(X.end(), {std::cos(a), std::sin(a), 0.5 * std::cos(b), 0.5 * std::sin(b), 0, 0, 0}); } compare("flat torus R^7" + s, X, 7);
    }
    // the distances behind every value: exact2 against expansions, to 2^-82 relative, at every vector width and up to R^130; and the
    // value of a triangle from them against the same from the scalar code
    {
        namespace X3 = cech3::detail; X3::Arena A, *saved = X3::arena(); X3::arena() = &A;
        for (int t = 0; t < 60 * T; ++t) {
            const int d = t % 3 ? I(1, 130) : I(1, 9), dp = (d + 7) / 8 * 8, kind = I(0, 4); std::vector<double> p[3];
            for (auto& q : p) { q.assign(dp, 0.0); for (int c = 0; c < d; ++c) q[c] = kind == 0 ? u(g) : kind == 1 ? 1 + 1e-9 * u(g) : kind == 2 ? std::ldexp(u(g) - 0.5, I(-40, 40)) : kind == 3 ? 0.1 * I(0, 3) : 1e6 + nd(g); }
            for (int w : {1, 3, 4}) {
                const auto K = cech_h1::detail::Kernels::get(w); double o[4]; K.exact2(p[0].data(), p[1].data(), p[2].data(), dp, o);
                for (int k = 0; k < 2; ++k) {
                    X3::Scope sc; const X3::EX e = cech_h1::detail::sqdist_ex(p[k].data(), p[2].data(), d) - X3::EX{X3::const_exp(o[2 * k])} - X3::EX{X3::const_exp(o[2 * k + 1])}, tol{X3::const_exp(o[2 * k] * 0x1p-82)};
                    check(o[2 * k] + o[2 * k + 1] == o[2 * k] && X3::sgn_n(e - tol) <= 0 && X3::sgn_n(e + tol) >= 0, "exact2, width " + std::to_string(w) + " R^" + std::to_string(d) + " kind " + std::to_string(kind));
                }
                double ab[4]; K.exact2(p[0].data(), p[0].data(), p[1].data(), dp, ab); const cech_h1::detail::DD v[3] = {{ab[0], ab[1]}, {o[2], o[3]}, {o[0], o[1]}};
                if (ab[0] > 0 && o[0] > 0 && o[2] > 0) check(cech_h1::detail::rounded_triangle(p[0].data(), p[1].data(), p[2].data(), d, v) == cech_h1::detail::rounded_triangle(p[0].data(), p[1].data(), p[2].data(), d), "triangle from exact2");
            }
        }
        X3::arena() = saved;
    }
    // RP^2 in R^6 by the Veronese map: 2 is a bad prime
    for (int t = 0; t < std::max(2, T / 5); ++t) {
        Cloud X; for (int i = 0; i < 70; ++i) { double x = nd(g), y = nd(g), z = nd(g), r = std::sqrt(x * x + y * y + z * z); x /= r; y /= r; z /= r; const double w = std::sqrt(2.0); X.insert(X.end(), {x * x, y * y, z * z, w * x * y, w * y * z, w * x * z}); }
        compare("RP^2 in R^6 #" + std::to_string(t), X, 6);
    }
    // more than one block of points: grids, against the F_2 barcode of the brute-force complex
    for (int t = 0; t < std::max(1, T / 10); ++t) {
        Cloud X; const int n = I(65, 150), d = I(3, 9); for (int i = 0; i < n * d; ++i) X.push_back(t % 2 ? u(g) : (double)I(0, 3)); compare("two blocks R^" + std::to_string(d) + " #" + std::to_string(t), X, d);
    }
    printf("t_cech_h1: %d checks, %d failures (%lld extra relations, %lld swaps met)\n", checks, failures, extras, swaps); return failures != 0;
}
