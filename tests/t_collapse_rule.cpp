// Edge collapse (RipsBackend::collapse_if_worthwhile, lists_if_sparse) and the choices the Rips engine makes on the way: tables or
// neighbour lists, the scan for sparse graphs, when a degree changes to one pass, engines kept between the runs of a disconnected
// graph. None of them may change a barcode, over any coefficients, with or without cycles.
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
static long checks = 0, fails = 0, collapsed = 0, lists = 0, scans = 0;
static void check(bool ok, const char* what, int t) { ++checks; if (!ok) { ++fails; fprintf(stderr, "FAIL %s, input %d\n", what, t); } }
static Barcode sorted(Barcode b) { for (auto& d : b) { d.erase(std::remove_if(d.begin(), d.end(), [](const Bar& x) { return !(x.death > x.birth); }), d.end()); std::sort(d.begin(), d.end()); } return b; }
static const Mont<uint32_t, 1> F3({3});
struct Full { Barcode b2, b3; std::vector<RipsBackend::Clear> c2; size_t units; bool operator==(const Full& o) const { return b2 == o.b2 && b3 == o.b3 && c2 == o.c2 && units == o.units; } };
static Full full(const RipsBackend& B, int k) { auto r = B.run(GF2(), 0, k, nullptr), s = B.run(F3, 0, k, nullptr); return {sorted(r.bars), sorted(s.bars), r.clear_out, s.nonunit.size()}; }
int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 250; std::mt19937_64 g(20261231); std::uniform_real_distribution<double> u; std::normal_distribution<double> z;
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
        RipsBackend A(R, k); A.THIN = false; const Full ref = full(A, k);
        { RipsBackend B(R, k); B.THIN = true; check(full(B, k) == ref, "scan for sparse graphs: bars, clearing sets, pivots", t); ++scans; }
        for (int rep = 0; rep < 3; ++rep) {                             // the change to one pass, at any moment
            RipsBackend B(R, k); B.pass_after = 3 * u(g) * u(g); B.table_after = u(g) * u(g); B.THIN = g() & 1;
            check(sorted(B.run(GF2(), 0, k, nullptr).bars) == ref.b2 && sorted(B.run(F3, 0, k, nullptr).bars) == ref.b3, "one pass or columns", t);
        }
        { RipsBackend B(R, k); B.collapse_if_worthwhile(); check(sorted(B.run(GF2(), 0, k, nullptr).bars) == ref.b2 && sorted(B.run(F3, 0, k, nullptr).bars) == ref.b3, "own choice", t); }
        CollapseStats st; RipsInput S = edge_collapse(R, 32, st, 0.02, 0.0); S.vertex_birth = R.vertex_birth; collapsed += st.edges_after < st.edges_before;
        {   // the collapsed filtration on tables and on lists
            RipsBackend B(S, k); const Full on = full(B, k); check(on.b2 == ref.b2 && on.b3 == ref.b3, "collapsed, tables", t);
            RipsInput L = S; std::vector<std::tuple<int, int, double>> e = B.edge_list(); L.edges = e; L.from_edges = true; L.lower.clear(); RipsBackend C(L, k);
            check(C.SP || S.n < 2, "on lists", t); const Full off = full(C, k); check(off.b2 == ref.b2 && off.b3 == ref.b3 && off.c2 == on.c2, "collapsed, lists", t);
            RipsInput M = S; if (lists_if_sparse(M)) { ++lists; check(M.edges.size() == e.size() && sorted(RipsBackend(M, k).run(GF2(), 0, k, nullptr).bars) == ref.b2, "lists_if_sparse", t); }
            Q64 q, q2; auto r = C.run(q, 0, k, nullptr), r2 = A.run(q2, 0, k, nullptr); if (!q.overflow && !q2.overflow) check(sorted(r.bars) == sorted(r2.bars), "Q", t);
        }
        {   // cycles of the collapsed complex live in the original one
            RipsBackend C(S, k); cycles::RipsModel X(C); const Barcode p = X.pair(3); check(sorted(p) == ref.b3, "pairing run", t);
            cycles::Request rq; auto S = cycles::compute(X, nullptr, 3, p, rq); size_t c = 0, e = 0; for (auto& v : S.deg) c += v.size(); for (auto& v : ref.b3) e += v.size(); check(c == e, "a cycle for every bar", t);
            const double thr = R.threshold; auto dist = [&](int i, int j) { return R.dist(i, j); };                 // cycles of the collapsed complex live in the original one
            for (size_t deg = 1; deg < S.deg.size(); ++deg) for (auto& y : S.deg[deg]) { const size_t m = deg + 1; bool ok = true; for (size_t i = 0; i < y.cells.size(); i += m) for (size_t a = 0; a < m; ++a) for (size_t b = 0; b < a; ++b) ok = ok && dist(y.cells[i + a], y.cells[i + b]) <= std::min(thr, y.birth); check(ok, "cycle present at its birth", t); }
        }
        // a disconnected graph: the input, a different graph beside it, and an isolated vertex. The rule or nothing or a collapse
        // everywhere; engines kept between the runs, or built for each
        if (R.vertex_birth.empty()) {
            std::vector<WEdge> E; size_t q = 0; for (int i = 1; i < R.n; ++i) for (int j = 0; j < i; ++j, ++q) if (R.lower[q] <= R.threshold) { E.push_back({2 * i, 2 * j, R.lower[q]}); if ((i + j) % 7) E.push_back({2 * i + 1, 2 * j + 1, 0.5 * R.lower[q]}); }
            RipsInput whole; whole.n = 2 * R.n + 1; whole.threshold = R.threshold; whole.from_edges = true; for (auto& x : E) whole.edges.push_back({x.a, x.b, x.w});
            const Barcode twice = sorted(RipsBackend(whole, k).run(GF2(), 0, k, nullptr).bars); std::string cert; bool first = true;
            for (const char* mode : {"off", "auto", "on"}) for (int keep = 0; keep < 2; ++keep) {
                RipsInput D; D.n = 2 * R.n + 1; D.threshold = R.threshold; auto e = E; auto parts = split_rips(D, e, k, 1 + (int)(g() % 2), mode); check((bool)parts, "disconnected", t); if (!parts) continue;
                if (!keep) parts->ready.clear();
                auto a = parts->run(GF2(), 0, k, nullptr); Barcode b = sorted(a.bars); CertifyOptions o; auto c = certify(*parts, o); std::string s; for (auto& x : c.second.bad) s += x.str(); for (auto& d : sorted(c.first.bars)) for (auto& x : d) s += std::to_string(x.birth) + "," + std::to_string(x.death) + ";";
                if (first) { cert = s; first = false; }
                check(b == twice && s == cert, "components", t);
            }
        }
    }
    {   // the rule: with many cells to list the collapse goes first, otherwise not at all
        g.seed(5); auto uni = [&]() { return (double)(g() >> 11) * 0x1p-53; };            // the same numbers with every standard library
        auto points = [&](int n, int d, bool sphere) {
            RipsInput R; R.n = n; std::vector<double> x((size_t)n * d);
            for (int i = 0; i < n; ++i) { double s = 0; for (int j = 0; j < d; ++j) { double& y = x[i * d + j]; y = sphere ? 2 * uni() - 1 : uni(); s += y * y; } if (sphere) for (int j = 0; j < d; ++j) x[i * d + j] /= std::sqrt(s); }
            for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) { double s = 0; for (int q = 0; q < d; ++q) s += (x[i * d + q] - x[j * d + q]) * (x[i * d + q] - x[j * d + q]); R.lower.push_back(std::sqrt(s)); }
            R.threshold = enclosing_radius(R); return R;
        };
        const RipsInput cube = points(50, 10, false), sphere = points(200, 3, true);
        RipsBackend A(cube, 6), B(cube, 6); const size_t before = B.num_edges(); check(B.collapse_if_worthwhile() && B.num_edges() < before, "many cells in high degree: collapsed", 0);
        check(sorted(B.run(GF2(), 0, 6, nullptr).bars) == sorted(A.run(GF2(), 0, 6, nullptr).bars), "collapsed before the run", 0);
        {   // the same with births of the vertices
            RipsInput R = cube; R.vertex_birth.resize(R.n); for (auto& b : R.vertex_birth) b = 0.5 * uni(); size_t q = 0; for (int i = 1; i < R.n; ++i) for (int j = 0; j < i; ++j, ++q) R.lower[q] = std::max(R.lower[q], std::max(R.vertex_birth[i], R.vertex_birth[j]));
            RipsBackend P(R, 5), Q(R, 5); check(Q.collapse_if_worthwhile(), "vertex births: collapsed", 0); check(sorted(Q.run(GF2(), 0, 5, nullptr).bars) == sorted(P.run(GF2(), 0, 5, nullptr).bars), "vertex births", 0);
        }
        for (int n : {400, 700}) {                                      // on a circle or a sphere few edges survive: neighbour lists
            RipsInput R = points(n, n == 400 ? 2 : 3, true); R.threshold *= 0.5; const Barcode want = sorted(RipsBackend(R, 2).run(GF2(), 0, 2, nullptr).bars);
            CollapseStats st; RipsInput S = edge_collapse(R, 32, st, 0.02, 0.0); check(lists_if_sparse(S), "a sparse graph", n); lists += S.from_edges;
            RipsBackend L(S, 2); check(L.SP && sorted(L.run(GF2(), 0, 2, nullptr).bars) == want, "collapsed graph on lists", n);
        }
        {   // a sparse graph in H_3: 900 rotations, where rho is small, 2 is a bad prime and the collapse removes most edges; and two copies
            RipsInput R; const int n = R.n = 900; std::vector<double> x((size_t)n * 9); R.threshold = 1.9;
            for (int i = 0; i < n; ++i) {
                double q[4], s = 0; for (double& c : q) { do c = uni() + uni() + uni() - 1.5; while (c == 0); s += c * c; } s = std::sqrt(s); const double a = q[0] / s, b = q[1] / s, c = q[2] / s, d = q[3] / s;
                const double m[9] = {1 - 2 * (c * c + d * d), 2 * (b * c - a * d), 2 * (b * d + a * c), 2 * (b * c + a * d), 1 - 2 * (b * b + d * d), 2 * (c * d - a * b), 2 * (b * d - a * c), 2 * (c * d + a * b), 1 - 2 * (b * b + c * c)};
                std::copy(m, m + 9, &x[i * 9]);
            }
            std::vector<WEdge> E; for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) { double s = 0; for (int q = 0; q < 9; ++q) s += (x[i * 9 + q] - x[j * 9 + q]) * (x[i * 9 + q] - x[j * 9 + q]); R.lower.push_back(std::sqrt(s)); if (R.lower.back() <= R.threshold) for (int c : {0, 1}) E.push_back({i + c * n, j + c * n, R.lower.back()}); }
            RipsBackend P(R, 3), Q(R, 3), H2(R, 2); check(Q.collapse_ratio() < 3 && Q.collapse_if_worthwhile() && 2 * Q.num_edges() < P.num_edges(), "sparse graph in H3: collapsed", 0);
            check(!H2.collapse_if_worthwhile(), "the same in H2: not collapsed", 0);
            auto p = certify(P), q = certify(Q); check(sorted(p.first.bars) == sorted(q.first.bars), "sparse graph in H3: Q", 0);
            check(p.second.bad.size() == 1 && q.second.bad.size() == 1 && p.second.bad[0].p == 2 && q.second.bad[0].p == 2 && p.second.bad[0].only_p == q.second.bad[0].only_p, "sparse graph in H3: the bad prime 2", 0);
            RipsInput D; D.n = 2 * n; D.threshold = R.threshold; auto parts = split_rips(D, E, 3, 2, "auto"); check((bool)parts && parts->parts.size() == 2, "two copies", 0);
            if (parts) { for (auto& c : parts->parts) check(2 * c.edges.size() < P.num_edges(), "two copies: collapsed", 0); CertifyOptions o; auto c = certify(*parts, o); Barcode two = p.first.bars; for (auto& d : two) { auto e = d; d.insert(d.end(), e.begin(), e.end()); } check(sorted(c.first.bars) == sorted(two) && c.second.bad.size() == 1 && c.second.bad[0].p == 2, "two copies: Q", 0); }
        }
        RipsBackend C(sphere, 2); const size_t e = C.num_edges(); check(!C.collapse_if_worthwhile() && C.num_edges() == e, "few cells: not collapsed", 0);
    }
    printf("t_collapse_rule: %ld checks, %ld failures (%ld inputs lost edges, %ld collapsed graphs on lists)\n", checks, fails, collapsed, lists);
    return fails || !collapsed || !lists;
}
