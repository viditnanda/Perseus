// Degrees 2 and up in one pass over all live classes (RipsBackend::live_degree, live_labels.hpp) against the column engine: bars, explicit
// pairs, clearing sets, and the pivots that are not units up to sign, over F_2, F_p, large primes and Q; from the start of a degree and when the
// columns are given up in the middle; with a label for every possible cell, with pages of labels, and when the pass runs out of memory.
// Random metrics, ties, spheres, tori, and suspensions of a projective plane and of a mod 3 Moore space, whose torsion primes certify()
// must find.
// usage: t_live [inputs] [seed]
#include "perseus/certify.hpp"
#include "perseus/rips_engine.hpp"
#include <cstdio>
#include <map>
#include <random>
#include <set>
using namespace perseus;
static long checks = 0, fails = 0, nonunits = 0, bad_primes = 0, overflows = 0, exact = 0;
static void check(bool ok, const char* what, int t) { ++checks; if (!ok) { ++fails; if (fails <= 20) fprintf(stderr, "FAIL input %d: %s\n", t, what); } }
// Q64 with room for numerators and denominators up to 1 only, so that small inputs overflow
struct Tight : Q64 {
    T tight(T a) const { return a.n > 1 || a.n < -1 || a.d > 1 ? bad() : a; }
    T add(T a, T b) const { return tight(Q64::add(a, b)); }
    T mul(T a, T b) const { return tight(Q64::mul(a, b)); }
};
struct Out {
    std::vector<std::vector<std::pair<double, double>>> bars; std::vector<std::unordered_map<uint64_t, uint64_t>> finite; std::vector<std::vector<uint64_t>> essential, clear; std::set<std::pair<int, uint64_t>> units; bool unlucky = false;
    bool operator==(const Out& o) const { return bars == o.bars && finite == o.finite && essential == o.essential && clear == o.clear && units == o.units && unlucky == o.unlucky; }
};
template <class R> Out run(const RipsInput& I, int d, const R& ring, double after, size_t limit = (size_t)2 << 30) {
    RipsBackend B(I, d); B.pass_after = after; B.pass_limit = limit; RipsPairs p; B.pairs = &p; B.start_pairs(p); const auto r = B.run(ring, 0, d, nullptr); Out o; o.unlucky = r.unlucky;
    for (int k = 2; k <= d; ++k) {
        o.bars.emplace_back(); for (auto& x : r.bars[k]) o.bars.back().push_back({x.birth, x.death});
        o.finite.emplace_back(p.finite[k].begin(), p.finite[k].end()); o.essential.emplace_back(p.essential[k].begin(), p.essential[k].end()); std::sort(o.essential.back().begin(), o.essential.back().end());
        o.clear.emplace_back(r.clear_out[k].begin(), r.clear_out[k].end());
    }
    for (auto& x : r.nonunit) if (x.k >= 2) o.units.insert({x.k, (uint64_t)x.key});
    return o;
}
template <class R> void compare(const RipsInput& I, int d, const R& ring, int t) {
    const Out ref = run(I, d, ring, 1e300); nonunits += (long)ref.units.size();
    for (double after : {-1.0, 0.01, 0.1}) check(run(I, d, ring, after) == ref, "one pass", t);
    // too little room for a label of every possible k-cell: pages; with less still, the pass gives up on the way or is not begun
    long double c = 4, sets = 0; const int k = 2 + t % (d - 1); for (int i = 0; i <= k; ++i) c = c * (I.n - i) / (i + 1);
    for (double x : I.lower) sets += x <= I.threshold;
    sets = 8 * (sets + 2 * I.n) * ((I.n + 63) / 64);
    for (long double room : {c - 1, c / 2, c / 20}) check(run(I, d, ring, t % 2 ? -1.0 : 0.01, (size_t)(sets + std::max(room, 0.0L))) == ref, "one pass with little memory", t);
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
    const int T = argc > 1 ? atoi(argv[1]) : 600; std::mt19937_64 g(argc > 2 ? strtoull(argv[2], nullptr, 10) : 1); auto U = [&]() { return (double)(g() >> 11) * 0x1p-53; };
    for (int t = 0; t < T; ++t) {
        const int kind = t % 9, d = kind >= 7 ? 2 : 2 + (int)(g() % 10 >= 5) + (int)(g() % 10 >= 7) + (int)(g() % 10 >= 9);
        int n = 5 + (int)(g() % (d == 2 ? 45 : d == 3 ? 24 : 15)); std::set<std::pair<int, int>> E; if (kind >= 7) E = moore(kind == 7 ? 2 : 3, n);
        RipsInput I; I.n = n; std::vector<double> x((size_t)n * 5); std::vector<int> perm(n); for (int i = 0; i < n; ++i) perm[i] = i; std::shuffle(perm.begin(), perm.end(), g);
        for (int i = 0; i < n; ++i) { double s = 0; for (int c = 0; c < 5; ++c) { x[(size_t)i * 5 + c] = c <= d ? U() + U() + U() - 1.5 : 0; s += x[(size_t)i * 5 + c] * x[(size_t)i * 5 + c]; } if (kind <= 1) for (int c = 0; c < 5; ++c) x[(size_t)i * 5 + c] /= std::sqrt(s); }
        for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) {
            const double* p = &x[(size_t)i * 5]; const double* q = &x[(size_t)j * 5]; double s = 0; for (int c = 0; c < 5; ++c) s += (p[c] - q[c]) * (p[c] - q[c]); s = std::sqrt(s);
            if (kind == 1) s = std::ceil(6 * s);                                                                          // a sphere with ties
            else if (kind == 2 || kind == 3) s = U(); else if (kind == 4) s = 1 + (double)(g() % 5); else if (kind == 5) s = 1 + (double)(g() % 40);
            else if (kind >= 7) { const int a = std::min(perm[i], perm[j]), b = std::max(perm[i], perm[j]); s = E.count({a, b}) ? 1 + U() : 3 + U(); }
            I.lower.push_back(s);
        }
        I.threshold = kind >= 7 && t % 3 ? 2.5 : enclosing_radius(I) * (t % 7 ? 1 : 0.7);
        const uint64_t small[] = {3, 5, 7, 131, 1009}; compare(I, d, GF2(), t); compare(I, d, Mont<uint32_t, 1>(std::vector<uint64_t>{small[t % 5]}), t); if (kind >= 7) compare(I, d, Mont<uint32_t, 1>(std::vector<uint64_t>{3}), t);
        if (t % 2) compare(I, d, Mont<uint64_t, 1>(std::vector<uint64_t>{2305843009213693951ull}), t); else compare(I, d, Mont<uint64_t, 2>(std::vector<uint64_t>{2305843009213693951ull, 2305843009213693921ull}), t);
        if (kind >= 7 || t % 3 == 0) {
            const Out ref = run(I, d, QHyb(), 1e300); check(run(I, d, QHyb(), -1) == ref, "big rationals", t);
            Q64 q; const Out y = run(I, d, q, -1); check(q.overflow || y == ref, "64-bit rationals", t);
            Tight s; const Out z = run(I, d, s, -1); if (s.overflow) ++overflows; else { ++exact; check(z.bars == ref.bars, "no overflow reported, but wrong bars", t); }
            RipsBackend A(I, d), B(I, d); A.pass_after = 1e300; B.pass_after = -1; CertifyOptions c; c.threads = 1; const auto u = certify(A, c), v = certify(B, c); auto primes = [](const Certificate& z) { std::vector<std::pair<uint64_t, Barcode>> w; for (auto& y : z.bad) w.push_back({y.p, y.only_p}); return w; };
            check(u.first.bars == v.first.bars, "certify: bars over Q", t); check(primes(u.second) == primes(v.second) && u.second.certified() == v.second.certified() && u.second.complete() && v.second.complete(), "certify: bad primes", t); bad_primes += (long)v.second.bad.size();
            if (kind >= 7 && I.threshold == 2.5) check(std::any_of(v.second.bad.begin(), v.second.bad.end(), [&](const BadPrime& y) { return y.p == (kind == 7 ? 2u : 3u); }), "the torsion prime is found", t);
        }
    }
    printf("t_live: %ld checks, %ld failures (%ld non-unit pivots, %ld bad primes; with little room for rationals %ld runs overflowed, %ld did not)\n", checks, fails, nonunits, bad_primes, overflows, exact); return fails != 0;
}
