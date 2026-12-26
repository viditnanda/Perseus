// Edge collapse on demand (RipsBackend::collapse_on_demand): stopping the run at an arbitrary moment, handing over to the collapse in
// pieces, and starting again on its result must not change a barcode, over any coefficients, with or without cycles.
#include <random>
#include <sstream>
#define private public
#include "perseus/certify.hpp"
#include "perseus/rips_engine.hpp"
#include "perseus/rips_components.hpp"
#include "perseus/cycles.hpp"
#undef private
#include <cstdio>
using namespace perseus;
static long checks = 0, fails = 0, switched = 0, given_up = 0, never = 0;
static void check(bool ok, const char* what, int t) { ++checks; if (!ok) { ++fails; fprintf(stderr, "FAIL %s, input %d\n", what, t); } }
static Barcode sorted(Barcode b) { for (auto& d : b) { d.erase(std::remove_if(d.begin(), d.end(), [](const Bar& x) { return !(x.death > x.birth); }), d.end()); std::sort(d.begin(), d.end()); } return b; }
int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 150; std::mt19937_64 g(20261226); std::uniform_real_distribution<double> u; std::normal_distribution<double> z;
    for (int t = 0; t < T; ++t) {
        RipsInput R; const int k = 2 + (int)(g() % 3), kind = (int)(g() % 5), n = R.n = 32 + (int)(g() % (kind == 0 ? 10 : k == 2 ? 50 : 14)), d = kind == 1 ? 3 : 2 + (int)(g() % 5);
        std::vector<double> x((size_t)n * d);
        for (int i = 0; i < n; ++i) { double s = 0; for (int j = 0; j < d; ++j) { x[i * d + j] = kind == 1 ? z(g) : u(g); s += x[i * d + j] * x[i * d + j]; } if (kind == 1) for (int j = 0; j < d; ++j) x[i * d + j] /= std::sqrt(s); }
        for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) {
            double s = 0; for (int q = 0; q < d; ++q) s += (x[i * d + q] - x[j * d + q]) * (x[i * d + q] - x[j * d + q]);
            R.lower.push_back(kind == 0 ? u(g) : kind == 2 ? std::ceil(6 * std::sqrt(s)) : std::sqrt(s));          // noise; ties; points
        }
        R.threshold = enclosing_radius(R);
        if (g() % 3 == 0) { auto s = R.lower; std::sort(s.begin(), s.end()); R.threshold = std::min(R.threshold, s[s.size() / 2]); }
        if (kind == 4) { R.vertex_birth.resize(n); for (auto& b : R.vertex_birth) b = 0.2 * u(g); size_t q = 0; for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j, ++q) R.lower[q] = std::max(R.lower[q], std::max(R.vertex_birth[i], R.vertex_birth[j])); }
        RipsBackend A(R, k); BRun<RipsBackend::Clear> plain = A.run(GF2(), 0, k, nullptr); const Barcode b2 = sorted(plain.bars), b3 = sorted(A.run(Mont<uint32_t, 1>({3}), 0, k, nullptr).bars);
        A.demand = std::make_shared<RipsBackend::Demand>(); A.demand->next = 1e300; A.run_plain(GF2(), 0, k, nullptr); const double total = A.demand->work; A.demand.reset();
        for (int rep = 0; rep < 3; ++rep) {
            RipsBackend B(R, k); B.collapse_on_demand(); B.demand->next = total * u(g); B.demand->share = g() % 2 ? 1e9 : 10; const size_t before = B.num_edges();
            check(sorted(B.run(GF2(), 0, k, nullptr).bars) == b2, "F_2", t);
            check(!B.demand, "decided after the first run", t); (B.num_edges() != before ? switched : never)++;
            check(sorted(B.run(Mont<uint32_t, 1>({3}), 0, k, nullptr).bars) == b3, "F_3, second run", t);
            check(sorted(B.run(GF2(), 0, k, nullptr).bars) == b2, "F_2, third run", t);
        }
        {   // over Q, certified; and the cycles, whose code checks them against the barcode
            RipsBackend B(R, k); B.collapse_on_demand(); B.demand->next = total * u(g); B.demand->share = g() % 2 ? 1e9 : 10;
            Q64 q; auto r = B.run(q, 0, k, nullptr); RipsBackend A2(R, k); Q64 q2; auto r2 = A2.run(q2, 0, k, nullptr);
            if (!q.overflow && !q2.overflow) check(sorted(r.bars) == sorted(r2.bars), "Q", t);
            RipsBackend C(R, k); C.collapse_on_demand(); C.demand->next = total * u(g); C.demand->share = 1e9; cycles::RipsModel X(C); const Barcode p = X.pair(3); check(sorted(p) == b3, "pairing run", t);
            cycles::Request rq; auto S = cycles::compute(X, nullptr, 3, p, rq); size_t c = 0, e = 0; for (auto& v : S.deg) c += v.size(); for (auto& v : b3) e += v.size(); check(c == e, "a cycle for every bar", t);
            const double thr = R.threshold; auto dist = [&](int i, int j) { return R.dist(i, j); };                 // cycles of the collapsed complex live in the original one
            for (size_t deg = 1; deg < S.deg.size(); ++deg) for (auto& y : S.deg[deg]) { const size_t m = deg + 1; bool ok = true; for (size_t i = 0; i < y.cells.size(); i += m) for (size_t a = 0; a < m; ++a) for (size_t b = 0; b < a; ++b) ok = ok && dist(y.cells[i + a], y.cells[i + b]) <= std::min(thr, y.birth); check(ok, "cycle present at its birth", t); }
        }
        for (double w : {0.0, 0.10}) {                                      // the collapse itself, in one go and in pieces
            CollapseStats st; RipsInput a = edge_collapse(R, 32, st, 0.02, w); EdgeCollapse c(R, 32, 0.02, w); double b = 1; while (!c.run(b)) b = 1 + b * (1 + u(g)); RipsInput e = c.result();
            check(st.used == c.st.used && a.lower == e.lower && st.shifted == c.st.shifted, "interrupted collapse", t);
        }
    }
    printf("t_collapse_demand: %ld checks, %ld failures (%ld runs switched to the collapsed complex, %ld did not)\n", checks, fails, switched, never);
    return fails || !switched || !never;
}
