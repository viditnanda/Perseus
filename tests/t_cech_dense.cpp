// The vectorised enumeration of critical simplices (cech_dense.hpp) against the clique enumeration with exact
// predicates (cechd.hpp): the same cells, one by one, for every vector width, thread count and threshold.
// Usage: t_cech_dense [trials]
#include "perseus/cechd.hpp"
#include <random>
#include <cstdio>
using namespace perseus;
static long checks = 0, bad = 0;
static void check(bool ok, const std::string& what) { ++checks; if (!ok) { ++bad; if (bad < 20) printf("FAIL %s\n", what.c_str()); } }
typedef std::vector<std::vector<int>> Cells;

template <int KV> void both(const std::vector<double>& X, int d, int md, double t, int threads, const std::string& name) {
    cechd::BuilderT<KV> a, b; a.dense = -1; b.dense = 1; b.threads = threads;
    const FilteredComplex A = a.run(X, d, md, t, cechd::Scale::Squared), B = b.run(X, d, md, t, cechd::Scale::Squared);
    check(!a.st.dense && b.st.dense, name + " routes");
    for (int k = 1; k <= std::min(md, d - 1) + 1 && k < KV; ++k) check(a.critical_cells(k) == b.critical_cells(k), name + " cells of dimension " + std::to_string(k));
    check(A.birth == B.birth, name + " values");
}
// the enumerator alone, for every width: what is sure is critical, and nothing critical is missing
static void widths(const std::vector<double>& X, int d, int md, double t, const std::string& name) {
    cechd::BuilderT<8> a; a.dense = -1; a.run(X, d, md, t, cechd::Scale::Squared);
    // X must be in lexicographic order and free of duplicates here
    for (int w : {1, 3, 4}) {
        cech_dense::Enumerator E(X.data(), (int)(X.size() / d), d, 1, w);
        for (int k = 1; k <= std::min(md, d - 1) + 1; ++k) {
            const Cells want = a.critical_cells(k); Cells sure, all;
            for (const auto& c : E.run(k, t * t)) { std::vector<int> v(c.v.begin(), c.v.begin() + k + 1); if (c.sure) sure.push_back(v); all.push_back(v); }
            check(std::includes(want.begin(), want.end(), sure.begin(), sure.end()) && std::includes(all.begin(), all.end(), want.begin(), want.end()) && std::adjacent_find(all.begin(), all.end()) == all.end(), name + " width " + std::to_string(w) + " dimension " + std::to_string(k));
        }
    }
}
int main(int argc, char** argv) {
    const int trials = argc > 1 ? atoi(argv[1]) : 40; std::mt19937_64 rng(20261226);
    auto U = [&] { return std::uniform_real_distribution<double>()(rng); }; auto N = [&] { return std::normal_distribution<double>()(rng); };
    const char* kinds[] = {"uniform", "grid", "sphere", "noisy sphere", "clusters", "tight clusters", "flat", "far away", "two scales", "circle"};
    for (int it = 0; it < trials; ++it) for (int kind = 0; kind < 10; ++kind) {
        const int d = 2 + (int)(rng() % 7), md = 1 + (int)(rng() % 4), n = md >= 4 ? 5 + (int)(rng() % 9) : md == 3 ? 6 + (int)(rng() % 14) : 6 + (int)(rng() % 34);
        std::vector<std::vector<double>> P(n, std::vector<double>(d));
        for (int i = 0; i < n; ++i) {
            auto& p = P[i]; for (double& x : p) x = U();
            if (kind == 1) for (double& x : p) x = (double)(rng() % 3);
            if (kind == 2 || kind == 3) { double s = 0; for (double& x : p) { x = N(); s += x * x; } for (double& x : p) x = x / std::sqrt(s) + (kind == 3 ? 1e-3 * N() : 0); }
            if (kind == 4 || kind == 5) for (int c = 0; c < d; ++c) p[c] = ((i % 4) >> (c % 2) & 1) + (kind == 4 ? 1e-2 : 1e-6) * N();
            if (kind == 6) for (int c = std::max(1, d - 2); c < d; ++c) p[c] = 1e-9 * N();
            if (kind == 7) for (double& x : p) x += 1e5;
            if (kind == 8 && i % 2) for (double& x : p) x *= 1e-4;
            if (kind == 9) { const double a = 2 * M_PI * i / n; for (int c = 0; c < d; ++c) p[c] = c == 0 ? std::cos(a) : c == 1 ? std::sin(a) : 0; }
        }
        std::sort(P.begin(), P.end()); P.erase(std::unique(P.begin(), P.end()), P.end());
        std::vector<double> X; for (auto& p : P) X.insert(X.end(), p.begin(), p.end());
        const double t = it % 3 == 0 ? std::numeric_limits<double>::infinity() : (kind == 7 ? 1 : 1.2) * U();
        const std::string name = std::string(kinds[kind]) + " n=" + std::to_string(P.size()) + " d=" + std::to_string(d) + " H<=" + std::to_string(md) + " t=" + std::to_string(t) + " #" + std::to_string(it);
        if (md <= 3) both<5>(X, d, md, t, 1 + it % 3, name); else both<8>(X, d, md, t, 1 + it % 3, name);
        widths(X, d, md, t, name);
    }
    printf("t_cech_dense: %ld checks, %ld failures\n", checks, bad); return bad != 0;
}
