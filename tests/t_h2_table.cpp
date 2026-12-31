// The cocycle table for long columns in degree 2 (cocycle_table.hpp, RipsBackend::sweep) against the same engine without it: bars,
// pairs and pivots that are not units have to be the same, over F_2, F_p, Q and one and two large primes, whether the table takes over
// at once, late, or keeps its cochains as tables; and every cocycle is checked from the definition. Among the inputs are
// suspensions of a projective plane and of a mod 3 Moore space with random weights, whose H_2 has 2- and 3-torsion; certify()
// must find these primes with the table as without.
// usage: t_h2_table [inputs] [seed]
#include "perseus/certify.hpp"
#include "perseus/rips_engine.hpp"
#include <cstdio>
#include <map>
#include <random>
#include <set>
using namespace perseus;
// Q64 with room for numerators and denominators up to 1 only, so that small inputs overflow
struct Tight : Q64 {
    T tight(T a) const { return a.n > 1 || a.n < -1 || a.d > 1 ? bad() : a; }
    T add(T a, T b) const { return tight(Q64::add(a, b)); }
    T mul(T a, T b) const { return tight(Q64::mul(a, b)); }
};
namespace perseus { template <> struct HasTable<Tight> : std::true_type {}; }
static long overflows = 0, exact = 0;
static long checks = 0, fails = 0, swept = 0, nonunits = 0, cocycles = 0, bad_primes = 0;
static void check(bool ok, const char* what, int t) { ++checks; if (!ok) { ++fails; if (fails <= 20) fprintf(stderr, "FAIL input %d: %s\n", t, what); } }
struct Out {
    std::vector<std::vector<std::pair<double, double>>> bars; std::vector<std::map<uint64_t, uint64_t>> pairs; std::map<uint64_t, std::vector<uint64_t>> units; bool unlucky = false; long sweeps = 0;
    bool operator==(const Out& o) const { return bars == o.bars && pairs == o.pairs && units == o.units && unlucky == o.unlucky; }
};
template <class R> Out run(RipsBackend& B, const R& ring) {
    Out o; RipsPairs p; B.pairs = &p; B.start_pairs(p); const auto r = B.run(ring, 0, 2, nullptr); B.pairs = nullptr;
    for (auto& d : r.bars) { o.bars.emplace_back(); for (auto& x : d) o.bars.back().push_back({x.birth, x.death}); std::sort(o.bars.back().begin(), o.bars.back().end()); }
    for (int k = 1; k <= 2; ++k) { o.pairs.emplace_back(); for (auto& x : p.finite[k]) o.pairs.back()[(uint64_t)x.first] = (uint64_t)x.second; for (auto x : p.essential[k]) o.pairs.back()[(uint64_t)x] = ~0ull; }
    for (auto& x : r.nonunit) { auto& v = o.units[(uint64_t)x.key * 4 + (uint64_t)x.k]; for (auto y : x.res) v.push_back((uint64_t)y); }
    o.unlucky = r.unlucky; o.sweeps = (long)r.sweeps; return o;
}
// the cochain of every bar of degree 2: coboundary 0 before the death (or everywhere), not 0 at it, and 1 on the simplex of the birth
struct Sink {
    const RipsBackend& B; const std::vector<int>& rank; int n, t; uint64_t p;
    template <class V> void operator()(int, int, const V&) const {}
    template <class V> void chain(int k, uint64_t cell, int death, const V& c, const std::vector<int32_t>& verts) const {
        if (k != 2) return;
        ++cocycles; std::map<std::array<int, 3>, long long> f; bool one = false;
        for (size_t i = 0; i < c.size(); ++i) { f[{verts[3 * i], verts[3 * i + 1], verts[3 * i + 2]}] = (long long)value(c[i].second); if ((uint64_t)c[i].first == cell) one = value(c[i].second) == 1; }
        auto rk = [&](int a, int b) { return rank[(size_t)a * n + b]; }; auto at = [&](int a, int b, int d) { const auto it = f.find({a, b, d}); return it == f.end() ? 0 : it->second; };
        bool early = false, late = false;
        for (int a = 0; a < n; ++a) for (int b = a + 1; b < n; ++b) if (rk(a, b) >= 0) for (int d = b + 1; d < n; ++d) if (rk(a, d) >= 0 && rk(b, d) >= 0) for (int e = d + 1; e < n; ++e) if (rk(a, e) >= 0 && rk(b, e) >= 0 && rk(d, e) >= 0) {
            const int r = std::max({rk(a, b), rk(a, d), rk(a, e), rk(b, d), rk(b, e), rk(d, e)}); if (death >= 0 && r > death) continue;
            if ((at(b, d, e) - at(a, d, e) + at(a, b, e) - at(a, b, d)) % (long long)p) (r == death ? late : early) = true;
        }
        check(one, "the cocycle is 1 on the birth", t); check(!early, "the coboundary vanishes before the death", t); if (death >= 0) check(late, "and not at the death", t);
    }
    static uint64_t value(uint8_t x) { return x; }
    template <class X> uint64_t value(const X& x) const { uint64_t q[1]; Mont<uint32_t, 1>(std::vector<uint64_t>{p}).residues(x, q); return q[0]; }
};
template <class R> void compare(const RipsInput& I, const R& ring, int t) {
    RipsBackend A(I, 2); A.pass_after = 1e300; A.table_limit = 0; const Out ref = run(A, ring); nonunits += (long)ref.units.size();
    for (double after : {-1e9, 0.0, 0.5}) { RipsBackend B(I, 2); B.pass_after = 1e300; B.table_after = after; const Out o = run(B, ring); check(o == ref, "with the table", t); swept += o.sweeps; }
    { RipsBackend B(I, 2); B.pass_after = 1e300; B.table_after = -1e9; B.table_keep = 0; check(run(B, ring) == ref, "with cochains kept as tables", t); }
}
// exact rationals: the same bars as with big ones and no table, or an overflow that the caller can see
static void rationals(const RipsInput& I, int t) {
    auto bars = [](Out o) { return o.bars; }; RipsBackend A(I, 2); A.pass_after = 1e300; A.table_limit = 0; const auto ref = bars(run(A, QHyb()));
    for (double keep : {0.5, 0.0}) {
        RipsBackend B(I, 2); B.pass_after = 1e300; B.table_after = -1e9; B.table_keep = keep; Tight s; Q64 q; const Out x = run(B, s), y = run(B, q), z = run(B, QHyb()); swept += x.sweeps + y.sweeps + z.sweeps;
        if (s.overflow) ++overflows; else { ++exact; check(x.bars == ref, "no overflow reported, but wrong bars", t); }
        check(q.overflow || y.bars == ref, "64-bit rationals", t); check(z.bars == ref, "big rationals", t);
    }
}
typedef std::vector<std::array<int, 3>> Tri;
// barycentric subdivision (a flag complex) of a triangulated polygon with edges identified, suspended: weights for a graph
static std::set<std::pair<int, int>> moore(int m, int& n) {
    // disc with boundary a^m, boundary word of m copies of a 3-edge loop: centre 0, ring of 3m, outer circle identified to 3 vertices
    const int q = 3 * m; Tri T; auto in = [&](int i) { return 1 + (i % q); }; auto out = [&](int i) { return 1 + q + (i % 3); };
    for (int i = 0; i < q; ++i) { T.push_back({0, in(i), in(i + 1)}); T.push_back({in(i), in(i + 1), out(i)}); T.push_back({in(i + 1), out(i), out(i + 1)}); }
    std::map<std::vector<int>, int> id; auto name = [&](std::vector<int> s) { std::sort(s.begin(), s.end()); return id.emplace(s, (int)id.size()).first->second; };
    std::set<std::pair<int, int>> E; auto edge = [&](int a, int b) { E.insert({std::min(a, b), std::max(a, b)}); };
    for (auto& x : T) { const int c = name({x[0], x[1], x[2]}); for (int i = 0; i < 3; ++i) { const int v = name({x[i]}), e = name({x[i], x[(i + 1) % 3]}), g = name({x[i], x[(i + 2) % 3]}); edge(c, v); edge(c, e); edge(v, e); edge(v, g); } }
    n = (int)id.size(); for (int i = 0; i < n; ++i) { edge(i, n); edge(i, n + 1); } n += 2; return E;
}
int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 400; std::mt19937_64 g(argc > 2 ? strtoull(argv[2], nullptr, 10) : 1); auto U = [&]() { return (double)(g() >> 11) * 0x1p-53; };
    for (int t = 0; t < T; ++t) {
        const int kind = t % 8; int n = 6 + (int)(g() % (t % 5 == 0 ? 60 : 24)); std::set<std::pair<int, int>> E; if (kind >= 6) E = moore(kind == 6 ? 2 : 3, n);
        RipsInput I; I.n = n; std::vector<double> x((size_t)n * 4); std::vector<int> perm(n); for (int i = 0; i < n; ++i) perm[i] = i; std::shuffle(perm.begin(), perm.end(), g);
        for (int i = 0; i < n; ++i) { double s = 0; for (int c = 0; c < 4; ++c) x[(size_t)i * 4 + c] = U() + U() + U() - 1.5; for (int c = 0; c < 3; ++c) s += x[(size_t)i * 4 + c] * x[(size_t)i * 4 + c]; if (kind <= 1) for (int c = 0; c < 4; ++c) x[(size_t)i * 4 + c] = c < 3 ? x[(size_t)i * 4 + c] / std::sqrt(s) : 0; }
        for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) {
            const double* p = &x[(size_t)i * 4]; const double* q = &x[(size_t)j * 4]; double s = 0; for (int c = 0; c < 4; ++c) s += (p[c] - q[c]) * (p[c] - q[c]); s = std::sqrt(s);
            if (kind == 1) s = std::ceil(8 * s);                                                                          // a sphere with ties
            else if (kind == 2) s = U(); else if (kind == 3) s = 1 + (double)(g() % 5);                                     // random metrics
            else if (kind == 4) s = std::sqrt(4 - 2 * std::cos(6.28 * (p[0] - q[0])) - 2 * std::cos(6.28 * (p[1] - q[1])));  // a torus
            else if (kind >= 6) { const int a = std::min(perm[i], perm[j]), b = std::max(perm[i], perm[j]); s = E.count({a, b}) ? 1 + U() : 3 + U(); }
            I.lower.push_back(s);
        }
        I.threshold = kind >= 6 && t % 3 ? 2.5 : enclosing_radius(I) * (t % 7 ? 1 : 0.7);
        rationals(I, t); compare(I, GF2(), t); const uint64_t small[] = {3, 5, 7, 131, 1009}; const uint64_t p = small[t % 5]; compare(I, Mont<uint32_t, 1>(std::vector<uint64_t>{p}), t); if (kind >= 6) compare(I, Mont<uint32_t, 1>(std::vector<uint64_t>{3}), t);
        compare(I, Mont<uint64_t, 1>(std::vector<uint64_t>{2305843009213693951ull}), t); if (t % 3 == 0) compare(I, Mont<uint64_t, 2>(std::vector<uint64_t>{2305843009213693951ull, 2305843009213693921ull}), t);
        if (t % 4 == 0 || kind >= 6) {                                                                                     // cocycles; bad primes
            RipsBackend B(I, 2); B.pass_after = 1e300; B.table_after = -1e9; std::vector<int> rank((size_t)n * n, -1); for (size_t r = 0; r < B.num_edges(); ++r) { int32_t v[2]; B.level_edge((int)r, v); rank[(size_t)v[0] * n + v[1]] = rank[(size_t)v[1] * n + v[0]] = (int)r; }
            if (n <= 40 || t % 16 == 0) { B.run_all(GF2(), Sink{B, rank, n, t, 2}); B.run_all(Mont<uint32_t, 1>(std::vector<uint64_t>{3}), Sink{B, rank, n, t, 3}); }
            CertifyOptions c; c.threads = 1; RipsBackend A(I, 2); A.pass_after = 1e300; A.table_limit = 0; const auto u = certify(A, c), v = certify(B, c);
            check(u.first.bars == v.first.bars, "certify: bars over Q", t); auto primes = [](const Certificate& z) { std::vector<std::pair<uint64_t, Barcode>> w; for (auto& y : z.bad) w.push_back({y.p, y.only_p}); return w; };
            check(primes(u.second) == primes(v.second) && u.second.certified() == v.second.certified() && u.second.complete() && v.second.complete(), "certify: bad primes", t); bad_primes += (long)v.second.bad.size();
            if (kind >= 6 && I.threshold == 2.5) check(std::any_of(v.second.bad.begin(), v.second.bad.end(), [&](const BadPrime& y) { return y.p == (kind == 6 ? 2u : 3u); }), "the torsion prime is found", t);
        }
    }
    printf("t_h2_table: %ld checks, %ld failures (%ld sweeps, %ld non-unit pivots, %ld cocycles, %ld bad primes; with little room for rationals %ld runs overflowed, %ld did not)\n", checks, fails, swept, nonunits, cocycles, bad_primes, overflows, exact); return fails != 0;
}
