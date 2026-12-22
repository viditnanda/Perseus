// cechd_run points.bin maxdim threshold out_prefix|-  : Čech in R^d via cechd.hpp, F_2 barcode (squared radii)
#include "perseus/cechd.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
using namespace perseus;
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); int64_t n, d; if (fread(&n, 8, 1, f) != 1 || fread(&d, 8, 1, f) != 1) return 1;
    std::vector<double> x((size_t)(n * d)); if (fread(x.data(), 8, x.size(), f) != x.size()) return 1; fclose(f);
    int md = atoi(argv[2]); bool autot = std::string(argv[3]) == "auto"; double thr = autot ? 0 : atof(argv[3]); if (!autot && thr <= 0) thr = INFINITY;
    md = std::min(md, (int)d - 1);
    double gab = -1;   // H1 only: half the longest Gabriel edge (an upper bound; certified rounds)
    if (autot && md == 1) {
        std::vector<std::pair<double, std::pair<int, int>>> pr; pr.reserve((size_t)n * (n - 1) / 2);
        std::vector<double> D2((size_t)n * n);
        for (int64_t i = 0; i < n; ++i) for (int64_t j = i + 1; j < n; ++j) { double q = 0; for (int c = 0; c < d; ++c) { double z = x[i * d + c] - x[j * d + c]; q += z * z; } D2[i * n + j] = D2[j * n + i] = q; pr.push_back({q, {(int)i, (int)j}}); }
        std::sort(pr.begin(), pr.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        int lastBlock = 0;
        for (auto& e : pr) {
            int a = e.second.first, b = e.second.second; double L = e.first; bool blocked = false;
            // (y - a).(y - b) = (D(y,a) + D(y,b) - L) / 2 < 0 clearly: y strictly inside the diametral ball
            auto test = [&](int y) { if (y == a || y == b) return false; double v = D2[(size_t)y * n + a] + D2[(size_t)y * n + b] - L; return v < -1e-9 * (L + D2[(size_t)y * n + a] + D2[(size_t)y * n + b]); };
            if (test(lastBlock)) blocked = true;
            for (int y = 0; y < n && !blocked; ++y) if (test(y)) { blocked = true; lastBlock = y; }
            if (!blocked) { gab = std::sqrt(L) / 2 * (1 + 1e-9); break; }
        }
        fprintf(stderr, "longest Gabriel edge: half-length <= %.6g\n", gab);
    }
    if (autot && md == 1 && gab >= 0) {   // rounds from the Gabriel bound's first guess, certified by (gab, no infinite H1 bars)
        double mx = 0; for (int64_t i = 0; i < n; ++i) { double best = INFINITY; for (int64_t j = 0; j < n; ++j) if (j != i) { double q = 0; for (int c = 0; c < d; ++c) { double z = x[i * d + c] - x[j * d + c]; q += z * z; } best = std::min(best, q); } mx = std::max(mx, best); }
        thr = std::sqrt(mx) / 2;
    } else if (autot) {   // certified threshold (see lazy_run.cpp)
        std::vector<double> c(d, 0.0); for (int64_t i = 0; i < n; ++i) for (int j = 0; j < d; ++j) c[j] += x[i * d + j] / n;
        double mx = 0; for (int64_t i = 0; i < n; ++i) { double q = 0; for (int j = 0; j < d; ++j) { double z = x[i * d + j] - c[j]; q += z * z; } mx = std::max(mx, q); }
        thr = std::sqrt(mx) * (1 + 1e-9); autot = false;
    }
    auto tstart = std::chrono::steady_clock::now();
    cechd::Builder* bp = nullptr; FilteredComplex C; BRun<ExplicitBackend::Clear> r; std::chrono::steady_clock::time_point t0, t1, t2; int rounds = 0;
    while (true) {
        ++rounds; delete bp; bp = new cechd::Builder();
        t0 = std::chrono::steady_clock::now();
        C = bp->run(x, (int)d, md, thr, cechd::Scale::Squared);
        t1 = std::chrono::steady_clock::now();
        Prepared P(C); ExplicitBackend be(P, md);
        r = run_field(be, 2, 0, md, nullptr);
        t2 = std::chrono::steady_clock::now();
        if (!autot) break;
        int inf = 0; for (int k = 0; k < (int)r.bars.size() && k <= md; ++k) for (auto& q : r.bars[k]) if (!std::isfinite(q.death)) inf += (k == 0 ? 0 : 1);
        int inf0 = 0; if (!r.bars.empty()) for (auto& q : r.bars[0]) if (!std::isfinite(q.death)) inf0++;
        if (inf == 0 && inf0 == 1 && thr >= gab) break;
        thr = (inf == 0 && inf0 == 1) ? std::max(thr * 1.25, gab) : thr * 1.25;
    }
    double ttot = std::chrono::duration<double>(t2 - tstart).count();
    cechd::Builder& b = *bp;
    auto& s = b.st;
    fprintf(stderr, "n=%zu d=%d t=%g | graph edges %zu | cand %zu/%zu/%zu/%zu | crit %zu/%zu/%zu/%zu/%zu | lens %lld, prefiltered %lld, hint hits %lld, flow cells %lld, balls %lld, scans %lld, preds %lld, exact %lld, sym %lld\n",
            s.input_points, s.dim, s.threshold, s.graph_edges, s.candidates[1], s.candidates[2], s.candidates[3], s.candidates[4],
            s.critical[0], s.critical[1], s.critical[2], s.critical[3], s.critical[4], s.lens_tests, s.prefiltered, s.hint_hits, s.flow_cells, s.balls, s.ball_scans, s.predicates, s.exact_fallbacks, s.symbolic_decisions);
    double tm = std::chrono::duration<double>(t1 - t0).count(), tr = std::chrono::duration<double>(t2 - t1).count();
    fprintf(stderr, "times: neighbours %.3f enumerate %.3f order %.3f morse %.3f | reduce %.3f | TOTAL %.3f (last round) | %d rounds, all rounds %.3f\n", s.t_neighbors, s.t_enumerate, s.t_order, s.t_morse, tr, tm + tr, rounds, ttot);
    if (std::string(argv[4]) != "-") for (int k = 0; k <= md && k < (int)r.bars.size(); ++k) {
        FILE* o = fopen((std::string(argv[4]) + "_h" + std::to_string(k) + ".txt").c_str(), "w");
        for (auto& q : r.bars[k]) if (!(q.death <= q.birth)) fprintf(o, "%.17g %.17g\n", q.birth, q.death);
        fclose(o);
    }
}
