#include "perseus/complex.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
#include <functional>
#include <cmath>
using namespace perseus;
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

int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); int64_t n, d; if (fread(&n, 8, 1, f) != 1 || fread(&d, 8, 1, f) != 1) return 1;
    std::vector<double> x((size_t)(n * d)); if (fread(x.data(), 8, x.size(), f) != x.size()) return 1; fclose(f);
    double thr = atof(argv[2]);
    std::vector<Pt> X(n, Pt(d)); for (int64_t i = 0; i < n; ++i) for (int c = 0; c < d; ++c) X[i][c] = x[i * d + c];
    FilteredComplex B = brute_cech(X, 3, thr * thr);
    fprintf(stderr, "brute Cech: %zu simplices\n", B.size());
    Prepared P(B); ExplicitBackend be(P, 2); auto r = run_field(be, 2, 0, 2, nullptr);
    for (int k = 0; k <= 2; ++k) { FILE* o = fopen((std::string(argv[3]) + "_h" + std::to_string(k) + ".txt").c_str(), "w"); for (auto& q : r.bars[k]) if (!(q.death <= q.birth)) fprintf(o, "%.17g %.17g\n", q.birth, q.death); fclose(o); }
}
