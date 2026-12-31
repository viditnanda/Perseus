// The H1 engine of rips_engine.hpp with the class store of h1_classes.hpp, in its three memory modes (bitsets, bitsets that turn into
// lists on the way, lists from the start), on tables and on neighbour lists, against the cohomology engine (which runs when H2 is within reach):
// bars over F_2, F_3, F_7 and two 61-bit primes at once; and between the modes also pairs and cocycles, which must be the same.
// usage: t_h1_classes [inputs] [seed]
#include "perseus/certify.hpp"
#include "perseus/rips_engine.hpp"
#include "perseus/rips_sparse.hpp"
#include <cstdio>
#include <map>
#include <random>
using namespace perseus;
static long checks = 0, fails = 0, killed = 0, overflows = 0, exact = 0;
static void check(bool ok, const char* what, int t) { ++checks; if (!ok) { ++fails; if (fails <= 20) fprintf(stderr, "FAIL input %d: %s\n", t, what); } }
static std::vector<std::pair<double, double>> bars(const std::vector<Bar>& b) { std::vector<std::pair<double, double>> r; for (auto& x : b) r.push_back({x.birth, x.death}); std::sort(r.begin(), r.end()); return r; }
struct Out {
    std::vector<std::pair<double, double>> b; std::map<uint64_t, uint64_t> pairs; std::map<int, std::vector<uint64_t>> cocycles;
    bool operator==(const Out& o) const { return b == o.b && pairs == o.pairs && cocycles == o.cocycles; }
};
template <class R> Out run(RipsBackend& B, const R& ring) {
    Out o; RipsPairs p; B.pairs = &p; B.start_pairs(p); auto r = B.run(ring, 1, 1, nullptr); B.pairs = nullptr;
    o.b = bars(r.bars[1]); for (auto& x : p.finite[1]) o.pairs[(uint64_t)x.first] = (uint64_t)x.second; killed += (long)r.additions;
    B.run_h1(ring, [&](int g, int d, const auto& c) { auto& v = o.cocycles[g]; v.push_back((uint64_t)(d + 1)); for (auto& z : c) { v.push_back((uint64_t)z.first); std::vector<uint64_t> q(R::lanes); ring.residues(z.second, q.data()); v.insert(v.end(), q.begin(), q.end()); } });
    return o;
}
template <class R> void compare(const RipsInput& I, const RipsInput& S, const R& ring, int t) {
    RipsBackend A(I, 1); const Out ref = run(A, ring);
    for (size_t lim : {(size_t)30000, (size_t)150000, (size_t)0}) { RipsBackend B(I, 1); B.h1_limit = lim; check(run(B, ring) == ref, "another memory limit, tables", t); }
    for (size_t lim : {(size_t)3 << 30, (size_t)60000, (size_t)0}) { RipsBackend B(S, 1); B.h1_limit = lim; const Out o = run(B, ring); check(o.b == ref.b, "neighbour lists", t); }
    RipsBackend C(I, 2); check(bars(C.run(ring, 0, 1, nullptr).bars[1]) == ref.b, "the cohomology engine", t);
}
// Q64 with room for numerators and denominators up to 1 only, so that small inputs overflow
struct Tight : Q64 {
    T tight(T a) const { return a.n > 1 || a.n < -1 || a.d > 1 ? bad() : a; }
    T add(T a, T b) const { return tight(Q64::add(a, b)); }
    T mul(T a, T b) const { return tight(Q64::mul(a, b)); }
};
// exact rationals: an overflow of the 64-bit ring has to be seen by the caller, who then repeats the run with big ones
static void rationals(const RipsInput& I, int t) {
    RipsBackend A(I, 1), C(I, 2); QHyb big; const auto ref = bars(C.run(big, 0, 1, nullptr).bars[1]);
    for (size_t lim : {(size_t)3 << 30, (size_t)0}) {
        A.h1_limit = lim; Q64 q; const auto b = bars(A.run(q, 0, 1, nullptr).bars[1]); check(q.overflow || b == ref, "64-bit rationals", t);
        Tight s; const auto d = bars(A.run(s, 0, 1, nullptr).bars[1]); if (s.overflow) ++overflows; else { ++exact; check(d == ref, "no overflow reported, but wrong bars", t); }
        QHyb h; check(bars(A.run(h, 0, 1, nullptr).bars[1]) == ref, "big rationals", t);
        CertifyOptions c; c.threads = 1; c.classify = false; check(bars(certify(A, c).first.bars[1]) == ref, "certify", t);
    }
}
// inside a run up to degree 2 or 3 the H1 engine has to give the very pairs of the cohomology engine, since degree 2 clears with them;
// dense and as a list of edges
template <class R> static void above(const RipsInput& I, const R& ring, int d, int t) {
    RipsInput L; L.n = I.n; L.threshold = I.threshold; L.from_edges = true;
    for (int i = 1; i < I.n; ++i) for (int j = 0; j < i; ++j) if (I.dist(i, j) <= I.threshold) L.edges.push_back({i, j, I.dist(i, j)});
    for (const RipsInput* J : {&I, (const RipsInput*)&L}) {
        RipsBackend A(*J, d), B(*J, d); B.use_h1_engine = false; RipsPairs p, q; A.pairs = &p; B.pairs = &q; A.start_pairs(p); B.start_pairs(q);
        const auto x = A.run(ring, 0, d, nullptr), y = B.run(ring, 0, d, nullptr); check(x.clear_out[1] == y.clear_out[1], "the clearing set", t);
        for (int k = 0; k <= d; ++k) {
            auto e = p.essential[k], f = q.essential[k]; std::sort(e.begin(), e.end()); std::sort(f.begin(), f.end());
            check(bars(x.bars[k]) == bars(y.bars[k]) && p.finite[k] == q.finite[k] && e == f, "bars and pairs inside a longer run", t);
        }
    }
}
int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 600; std::mt19937_64 g(argc > 2 ? strtoull(argv[2], nullptr, 10) : 1);
    auto U = [&]() { return (double)(g() >> 11) * 0x1p-53; };
    for (int t = 0; t < T; ++t) {
        const int n = 4 + (int)(g() % (t % 10 == 0 ? 110 : 45)), kind = t % 6; RipsInput I; I.n = n; std::vector<double> x((size_t)n * 4); for (double& v : x) v = U();
        for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) {
            double s = 0; const double* p = &x[(size_t)i * 4]; const double* q = &x[(size_t)j * 4];
            if (kind == 0) s = U();                                                            // random metric: many classes at once
            else if (kind == 1) s = 1 + (double)(g() % 6);                                     // many ties
            else if (kind == 2) { for (int c = 0; c < 4; ++c) s += (p[c] - q[c]) * (p[c] - q[c]); s = std::sqrt(s); }
            else if (kind == 3) s = std::min(i - j, n - i + j);                                // a circle: one long bar, equal levels
            else if (kind == 4) s = std::sqrt(4 - 2 * std::cos(6.28 * (p[0] - q[0])) - 2 * std::cos(6.28 * (p[1] - q[1])));   // a torus: long bars
            else s = g() % 3 ? 1 + (double)(g() % 3) : 9;                                      // a random graph
            I.lower.push_back(s);
        }
        I.threshold = t % 3 ? enclosing_radius(I) * (t % 7 ? 1 : 0.6) : 1e300;
        RipsInput S = I; if (!(S.threshold < 1e299)) S.threshold = enclosing_radius(I), I.threshold = S.threshold;
        std::vector<WEdge> E = radius_edges(S, S.threshold); as_graph(S, E);
        compare(I, S, GF2(), t); compare(I, S, Mont<uint32_t, 1>(std::vector<uint64_t>{t % 2 ? 3u : 7u}), t);
        rationals(I, t);
        if (I.n <= 60) { const int d = I.n <= 20 && t % 3 == 0 ? 3 : 2; above(I, GF2(), d, t); above(I, Mont<uint32_t, 1>(std::vector<uint64_t>{3}), d, t); above(I, QHyb(), d, t); }
        if (t % 4 == 0) compare(I, S, Mont<uint64_t, 2>(std::vector<uint64_t>{2305843009213693951ull, 2305843009213693921ull}), t);
    }
    printf("t_h1_classes: %ld checks, %ld failures (%ld classes killed; with little room for rationals %ld runs overflowed, %ld did not)\n", checks, fails, killed, overflows, exact); return fails != 0;
}
