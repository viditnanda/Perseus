// lazy_run points.bin maxdim threshold|auto out_prefix|-  : lazy F_2 Čech cohomology (prototype)
#include "perseus/cechd.hpp"
#include <cstdio>
using namespace perseus;
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); int64_t n, d; if (fread(&n, 8, 1, f) != 1 || fread(&d, 8, 1, f) != 1) return 1;
    std::vector<double> x((size_t)(n * d)); if (fread(x.data(), 8, x.size(), f) != x.size()) return 1; fclose(f);
    int md = std::min(atoi(argv[2]), (int)d - 1); bool autot = std::string(argv[3]) == "auto"; double thr = autot ? 0 : atof(argv[3]); if (!autot && thr <= 0) thr = INFINITY;
    if (autot) {   // certified: at r >= the radius of the smallest ball enclosing X the union is star-shaped,
                   // so every bar of degree >= 1 has died; max |x - centroid| bounds that radius
        std::vector<double> c(d, 0.0); for (int64_t i = 0; i < n; ++i) for (int j = 0; j < d; ++j) c[j] += x[i * d + j] / n;
        double mx = 0; for (int64_t i = 0; i < n; ++i) { double q = 0; for (int j = 0; j < d; ++j) { double z = x[i * d + j] - c[j]; q += z * z; } mx = std::max(mx, q); }
        thr = std::sqrt(mx) * (1 + 1e-9); autot = false;
    }
    auto t0 = std::chrono::steady_clock::now(); int rounds = 0;
    cechd::Builder* b = nullptr; cechd::Builder::Bars bars;
    while (true) {
        ++rounds; delete b; b = new cechd::Builder();
        bars = b->lazy_f2(x, (int)d, md, thr);
        if (!autot) break;
        int inf = 0, inf0 = 0; for (int k = 0; k <= md; ++k) for (auto& q : bars[k]) if (!std::isfinite(q.second)) (k ? inf : inf0)++;
        if (inf == 0 && inf0 == 1) break;
        thr *= 1.25;
    }
    double tt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    auto& s = b->st;
    fprintf(stderr, "lazy n=%zu d=%d t=%g | crit %zu/%zu/%zu/%zu | columns %lld, adds %lld, gens %lld, deferred %lld, pushes %lld, evaluations %lld, coflows %lld, balls %lld, scans %lld, hints %lld, preds %lld\n",
            s.input_points, s.dim, s.threshold, s.critical[0], s.critical[1], s.critical[2], s.critical[3], s.columns, s.column_adds, s.generators, s.deferred, s.pushes, s.evaluations, s.coflows, s.balls, s.ball_scans, s.hint_hits, s.predicates);
    fprintf(stderr, "times: neighbours %.3f enumerate %.3f order %.3f reduce %.3f | last round %.3f | %d rounds, all %.3f\n", s.t_neighbors, s.t_enumerate, s.t_order, s.t_morse, s.t_neighbors + s.t_enumerate + s.t_order + s.t_morse, rounds, tt);
    if (std::string(argv[4]) != "-") for (int k = 0; k <= md; ++k) { FILE* o = fopen((std::string(argv[4]) + "_h" + std::to_string(k) + ".txt").c_str(), "w"); for (auto& q : bars[k]) fprintf(o, "%.17g %.17g\n", q.first, q.second); fclose(o); }
}
