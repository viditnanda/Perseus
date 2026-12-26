// The planar Čech engine (cech_plane.hpp) against a brute-force Čech complex, and against the edge engine on
// larger inputs; and its triangulation against the definition.   ./t_cech_plane [trials] [seed]
#include "perseus/cech_plane.hpp"
#include "perseus/cech_h1.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
#include <random>
#include <set>
#include <string>
using namespace perseus;
static int failures = 0, checks = 0;
static void check(bool ok, const std::string& what) { ++checks; if (!ok) { ++failures; if (failures < 40) printf("FAIL %s\n", what.c_str()); fflush(stdout); } }
typedef std::vector<double> Cloud; typedef long double R;
static R sq(const Cloud& X, int a, int b) { R x = (R)X[2 * a] - X[2 * b], y = (R)X[2 * a + 1] - X[2 * b + 1]; return x * x + y * y; }
static R tri(R x, R y, R z) { R m = std::max({x, y, z}); if (x + y + z <= 2 * m) return m / 4; const R a = std::min({x, y, z}), b = x == m ? std::max(y, z) : y == m ? std::max(x, z) : std::max(x, y), t = a + (b - m); return std::max(m / 4, a * b * m / (4 * a * b - t * t)); }
static FilteredComplex brute(const Cloud& X) {
    const int n = (int)(X.size() / 2); FilteredComplex C; std::vector<std::vector<int>> id(n, std::vector<int>(n, -1));
    for (int i = 0; i < n; ++i) C.add_cell(0, 0, {});
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) id[i][j] = C.add_cell(1, (double)(sq(X, i, j) / 4), {{i, -1}, {j, 1}});
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) for (int k = j + 1; k < n; ++k)
        C.add_cell(2, std::max({(double)tri(sq(X, i, j), sq(X, j, k), sq(X, i, k)), C.birth[id[i][j]], C.birth[id[j][k]], C.birth[id[i][k]]}), {{id[i][j], 1}, {id[j][k], 1}, {id[i][k], -1}});
    return C;
}
static bool same(const Barcode& a, const Barcode& b, double tol, std::string& why) {
    for (int k = 0; k <= 1; ++k) {
        auto get = [&](const Barcode& B) { std::vector<Bar> v; if (k < (int)B.size()) for (auto& x : B[k]) if (!(x.death - x.birth <= tol * x.death)) v.push_back(x); return v; };
        std::vector<Bar> A = get(a), C = get(b); if (A.size() != C.size()) { why = "H" + std::to_string(k) + ": " + std::to_string(A.size()) + " vs " + std::to_string(C.size()); return false; }
        std::sort(A.begin(), A.end()); std::sort(C.begin(), C.end()); std::vector<char> used(C.size(), 0); auto eq = [&](double p, double q) { return p == q || std::fabs(p - q) <= tol * std::fabs(q); };
        size_t lo = 0;
        for (auto& x : A) { while (lo < C.size() && (used[lo] || C[lo].birth < x.birth * (1 - 2 * tol))) { if (!used[lo]) break; ++lo; } bool hit = false; for (size_t i = lo; i < C.size() && !hit && C[i].birth <= x.birth * (1 + 2 * tol) + 1e-300; ++i) if (!used[i] && eq(x.birth, C[i].birth) && eq(x.death, C[i].death)) used[i] = hit = true; if (!hit) { why = "H" + std::to_string(k) + ": no match"; return false; } }
    }
    return true;
}
static Barcode f2(const FilteredComplex& C, int dir) { Prepared P(C); const int md = std::min(1, std::max(0, P.D)); ExplicitBackend be(P, md, dir); return run_field(be, 2, 0, md, nullptr).bars; }
static void compare(const std::string& name, const Cloud& X, bool small) {
    cech_plane::Backend B(X, 1, [](double r) { return r; }); const Barcode a = B.run(GF2(), 0, 1, nullptr).bars; std::string why;
    const FilteredComplex C = B.complex(); check(C.validate(true).empty(), name + ": complex valid"); check(same(f2(C, ExplicitBackend::COHOMOLOGY), a, 0, why), name + ": complex gives the barcode (" + why + ")");
    if (small) {
        std::set<std::pair<double, double>> S; Cloud U; for (size_t i = 0; i < X.size(); i += 2) if (S.insert({X[i], X[i + 1]}).second) { U.push_back(X[i]); U.push_back(X[i + 1]); }
        check(same(a, f2(brute(U), ExplicitBackend::COHOMOLOGY), 1e-12, why), name + ": brute force (" + why + ")");
    } else { cech_h1::Engine E; check(same(a, f2(E.run(X, 2, [](double r) { return r; }), ExplicitBackend::HOMOLOGY), 0, why), name + ": edge engine, bit for bit (" + why + ")"); }
}
// (p - d) x (q - d), exactly
static __int128 o2(const cech_plane::Delaunay2& D, int p, int q, int d) { typedef __int128 I; return (I)(D.P[p].x - D.P[d].x) * (I)(D.P[q].y - D.P[d].y) - (I)(D.P[p].y - D.P[d].y) * (I)(D.P[q].x - D.P[d].x); }
// Delaunay: every triangle counterclockwise and empty, Euler's formula, the hull convex (integer points, exactly)
static void delaunay(const std::string& name, const Cloud& X) {
    cech_plane::Delaunay2 D; std::set<std::pair<double, double>> S; for (size_t i = 0; i < X.size(); i += 2) S.insert({X[i], X[i + 1]}); for (auto& p : S) D.P.push_back({p.first, p.second});
    cech3::detail::Arena ar; cech3::detail::arena() = &ar; D.build(); const int n = (int)D.P.size(); int E = 0, T = 0; bool ok = true; typedef __int128 I;
    auto o = [&](int a, int b, int c) { const I v = (I)(D.P[b].x - D.P[a].x) * (I)(D.P[c].y - D.P[a].y) - (I)(D.P[b].y - D.P[a].y) * (I)(D.P[c].x - D.P[a].x); return v > 0 ? 1 : v < 0 ? -1 : 0; };
    std::vector<char> seen(D.org.size(), 0); int outer = 0; bool flat = true; for (int i = 2; i < n; ++i) flat = flat && o(0, 1, i) == 0;
    for (int e = 0; e < (int)D.org.size(); ++e) if (D.alive(e)) {
        E += e & 1; if (seen[e]) continue; int len = 0, turns = 0; for (int f = e; !seen[f]; f = D.lnext(f)) { seen[f] = 1; ++len; turns += o(D.org[f], D.dest(f), D.dest(D.lnext(f))) > 0; }
        const int a = D.org[e], b = D.dest(e), c = D.dest(D.lnext(e));
        if (len == 3 && turns == 3) { ++T; for (int d = 0; d < n && ok; ++d) { auto l = [&](int p) { return (I)(D.P[p].x - D.P[d].x) * (I)(D.P[p].x - D.P[d].x) + (I)(D.P[p].y - D.P[d].y) * (I)(D.P[p].y - D.P[d].y); }; if (d != a && d != b && d != c && l(a) * o2(D, b, c, d) + l(b) * o2(D, c, a, d) + l(c) * o2(D, a, b, d) > 0) ok = false; } }
        else { ++outer; ok = ok && turns == 0; }
    }
    cech3::detail::arena() = nullptr;
    check(ok && (n < 2 || (outer == 1 && n - E + T == 1)) && (n < 3 || flat || T > 0), name + ": Delaunay triangulation");
}
int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 100; std::mt19937_64 g(argc > 2 ? atoi(argv[2]) : 7); std::uniform_real_distribution<double> u(0, 1); std::normal_distribution<double> nd;
    auto I = [&](int lo, int hi) { return lo + (int)(g() % (uint64_t)(hi - lo + 1)); };
    for (int t = 0; t < T; ++t) for (bool small : {true, false}) {
        const std::string s = (small ? " #" : " large #") + std::to_string(t); const int n = small ? I(1, 40) : I(100, 900); Cloud X;
        auto go = [&](const std::string& nm) { compare(nm + s, X, small); X.clear(); };
        for (int i = 0; i < 2 * n; ++i) X.push_back(u(g)); go("uniform");
        { const int m = I(1, small ? 7 : 30); for (int i = 0; i < 2 * n; ++i) X.push_back(I(0, m)); if (small || t % 10 == 0) delaunay("integers" + s, X); go("integers"); }
        { const int m = I(1, small ? 6 : 25), k = I(1, small ? 6 : 25); for (int i = 0; i <= m; ++i) for (int j = 0; j <= k; ++j) { X.push_back(i); X.push_back(j); } if (small) delaunay("grid" + s, X); go("grid"); }
        for (int i = 0; i < 2 * n; ++i) X.push_back(0.1 * I(0, 9)); go("tenths");
        { const double c = u(g), q = u(g); for (int i = 0; i < n; ++i) { const double x = I(-9, 9) * 0.1, y = I(-9, 9) * 0.1; X.push_back(c * x - q * y); X.push_back(q * x + c * y); } } go("rotated grid");
        for (int i = 0; i < n; ++i) { const double a = 2 * M_PI * i / n; X.push_back(std::cos(a)); X.push_back(std::sin(a)); } if (t % 2) { X.push_back(0); X.push_back(0); } go("regular polygon");
        for (int i = 0; i < n; ++i) { const double a = u(g); X.push_back(a); X.push_back(t % 3 == 0 ? 0 : t % 3 == 1 ? 3 * a : 1e-9 * u(g)); } go("on or near a line");
        for (int i = 0; i < n; ++i) { X.push_back(0.5); X.push_back(I(0, 20)); } go("vertical line");
        { double c[8]; for (double& v : c) v = u(g); for (int i = 0; i < n; ++i) { const int k = I(0, 3); X.push_back(c[2 * k] + 1e-7 * nd(g)); X.push_back(c[2 * k + 1] + 1e-7 * nd(g)); } } if (small) go("tight clusters"); else X.clear();
        { const double a = 1000003.0 * I(1, 9); for (int i = 0; i < 2 * n; ++i) X.push_back(a + I(0, 5) + (i % 2 ? 0x1p-20 * I(0, 3) : 0)); } go("far from the origin");
    }
    for (Cloud X : {Cloud{}, Cloud{1, 2}, Cloud{0, 0, 0, 0}, Cloud{0, 0, 1, 1}, Cloud{0, 0, 1, 0, 0, 1}, Cloud{0, 0, 1, 0, 0, 1, 1, 1}, Cloud{0, 0, 1, 1, 2, 2, 3, 3}}) compare("tiny", X, true);
    printf("t_cech_plane: %d checks, %d failures\n", checks, failures); return failures != 0;
}
