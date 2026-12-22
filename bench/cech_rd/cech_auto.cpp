// cech_auto points.bin maxdim out|- : choose the engine, F_2 barcode (squared radii)
//   d <= 5, or d == 6 and maxdim >= 2 (full-dimensional input): exact Delaunay route
//   otherwise: lazy cohomology with a per-column budget; on a long column, the explicit Morse complex
//   (H1: certified rounds -- threshold >= half the longest Gabriel edge and no infinite bar; else the
//   certified global threshold)
#include "perseus/cechd.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
using namespace perseus;
typedef std::vector<std::vector<std::pair<double, double>>> Bars;
static Bars from_barcode(const BRun<ExplicitBackend::Clear>& r, int md) { Bars b(md + 1); for (int k = 0; k <= md && k < (int)r.bars.size(); ++k) for (auto& q : r.bars[k]) b[k].push_back({q.birth, q.death}); return b; }
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); int64_t n, d; if (fread(&n, 8, 1, f) != 1 || fread(&d, 8, 1, f) != 1) return 1;
    std::vector<double> x((size_t)(n * d)); if (fread(x.data(), 8, x.size(), f) != x.size()) return 1; fclose(f);
    int md = std::min(atoi(argv[2]), (int)d - 1);
    auto t0 = std::chrono::steady_clock::now(); std::string engine; Bars bars;
    bool done = false;
    if (d <= 5 || (d == 6 && md >= 2)) {
        cechd::Builder b; bool ok; FilteredComplex C = b.run_delaunay(x, (int)d, md, cechd::Scale::Squared, ok);
        if (ok) { Prepared P(C); ExplicitBackend be(P, md); bars = from_barcode(run_field(be, 2, 0, md, nullptr), md); engine = "delaunay"; done = true; }
    }
    // certified global threshold: max |x - centroid| >= radius of the smallest enclosing ball
    std::vector<double> c(d, 0.0); for (int64_t i = 0; i < n; ++i) for (int j = 0; j < d; ++j) c[j] += x[i * d + j] / n;
    double R = 0; for (int64_t i = 0; i < n; ++i) { double q = 0; for (int j = 0; j < d; ++j) { double z = x[i * d + j] - c[j]; q += z * z; } R = std::max(R, q); }
    R = std::sqrt(R) * (1 + 1e-9);
    if (!done) {
        cechd::Builder b; b.columnBudget = std::max<long long>(200000, 50LL * n);
        try { bars = b.lazy_f2(x, (int)d, md, R); engine = "lazy"; done = true; }
        catch (const cechd::Builder::BudgetExceeded&) { engine = "lazy gave up -> "; }
    }
    if (!done) {
        double thr = R;
        if (md == 1) {     // certified rounds
            double gab = 0;
            { std::vector<std::pair<double, std::pair<int, int>>> pr; for (int64_t i = 0; i < n; ++i) for (int64_t j = i + 1; j < n; ++j) { double q = 0; for (int cc = 0; cc < d; ++cc) { double z = x[i * d + cc] - x[j * d + cc]; q += z * z; } pr.push_back({q, {(int)i, (int)j}}); }
              std::sort(pr.begin(), pr.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
              auto D = [&](int a, int b) { double q = 0; for (int cc = 0; cc < d; ++cc) { double z = x[(size_t)a * d + cc] - x[(size_t)b * d + cc]; q += z * z; } return q; };
              int lastB = 0;
              for (auto& e : pr) { int a = e.second.first, b = e.second.second; double L = e.first; bool bl = false;
                  auto test = [&](int y) { if (y == a || y == b) return false; double da = D(y, a), db = D(y, b); return da + db - L < -1e-9 * (L + da + db); };
                  if (test(lastB)) bl = true; for (int y = 0; y < n && !bl; ++y) if (test(y)) { bl = true; lastB = y; }
                  if (!bl) { gab = std::sqrt(L) / 2 * (1 + 1e-9); break; } } }
            double mx = 0; for (int64_t i = 0; i < n; ++i) { double best = INFINITY; for (int64_t j = 0; j < n; ++j) if (j != i) { double q = 0; for (int cc = 0; cc < d; ++cc) { double z = x[i * d + cc] - x[j * d + cc]; q += z * z; } best = std::min(best, q); } mx = std::max(mx, best); }
            thr = std::sqrt(mx) / 2;
            while (true) {
                cechd::Builder b; FilteredComplex C = b.run(x, (int)d, md, thr, cechd::Scale::Squared);
                Prepared P(C); ExplicitBackend be(P, md); auto r = run_field(be, 2, 0, md, nullptr);
                int inf = 0, inf0 = 0; for (auto& q : r.bars[1]) if (!std::isfinite(q.death)) ++inf; for (auto& q : r.bars[0]) if (!std::isfinite(q.death)) ++inf0;
                if (inf == 0 && inf0 == 1 && thr >= gab) { bars = from_barcode(r, md); break; }
                thr = (inf == 0 && inf0 == 1) ? std::max(thr * 1.25, gab) : std::min(thr * 1.25, R);
            }
            engine += "explicit (certified rounds)";
        } else {
            cechd::Builder b; FilteredComplex C = b.run(x, (int)d, md, thr, cechd::Scale::Squared);
            Prepared P(C); ExplicitBackend be(P, md); bars = from_barcode(run_field(be, 2, 0, md, nullptr), md);
            engine += "explicit (certified threshold)";
        }
    }
    fprintf(stderr, "engine: %s | %.3f s\n", engine.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    if (std::string(argv[3]) != "-") for (int k = 0; k <= md; ++k) { FILE* o = fopen((std::string(argv[3]) + "_h" + std::to_string(k) + ".txt").c_str(), "w"); for (auto& q : bars[k]) if (!(q.second <= q.first)) fprintf(o, "%.17g %.17g\n", q.first, q.second); fclose(o); }
}
