// del_run points.bin maxdim out|- : Čech persistence via the exact dD Delaunay route, F_2 (squared radii)
#include "perseus/cechd.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include <cstdio>
using namespace perseus;
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "rb"); int64_t n, d; if (fread(&n, 8, 1, f) != 1 || fread(&d, 8, 1, f) != 1) return 1;
    std::vector<double> x((size_t)(n * d)); if (fread(x.data(), 8, x.size(), f) != x.size()) return 1; fclose(f);
    int md = std::min(atoi(argv[2]), (int)d - 1);
    auto t0 = std::chrono::steady_clock::now();
    cechd::Builder b; bool ok; FilteredComplex C = b.run_delaunay(x, (int)d, md, cechd::Scale::Squared, ok);
    if (!ok) { fprintf(stderr, "not full-dimensional\n"); return 2; }
    auto t1 = std::chrono::steady_clock::now();
    Prepared P(C); ExplicitBackend be(P, md); auto r = run_field(be, 2, 0, md, nullptr);
    auto t2 = std::chrono::steady_clock::now();
    auto& s = b.st;
    fprintf(stderr, "del n=%zu d=%d | Delaunay simplices %zu, graph edges %zu | faces %zu/%zu/%zu/%zu, open %zu/%zu/%zu, face tests %lld | crit %zu/%zu/%zu/%zu/%zu | flow cells %lld, balls %lld\n",
            s.input_points, s.dim, s.delaunay_simplices, s.graph_edges, s.faces[1], s.faces[2], s.faces[3], s.faces[4], s.candidates[1], s.candidates[2], s.candidates[3], s.face_tests, s.critical[0], s.critical[1], s.critical[2], s.critical[3], s.critical[4], s.flow_cells, s.balls);
    fprintf(stderr, "times: triangulate %.3f graph %.3f faces %.3f order %.3f morse %.3f | reduce %.3f | TOTAL %.3f\n", s.t_triangulate, s.t_neighbors - s.t_triangulate, s.t_enumerate, s.t_order, s.t_morse,
            std::chrono::duration<double>(t2 - t1).count(), std::chrono::duration<double>(t2 - t0).count());
    if (std::string(argv[3]) != "-") for (int k = 0; k <= md && k < (int)r.bars.size(); ++k) { FILE* o = fopen((std::string(argv[3]) + "_h" + std::to_string(k) + ".txt").c_str(), "w"); for (auto& q : r.bars[k]) if (!(q.death <= q.birth)) fprintf(o, "%.17g %.17g\n", q.birth, q.death); fclose(o); }
}
