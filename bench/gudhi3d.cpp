// gudhi3d.cpp -- driver for GUDHI's dedicated 3D alpha path (C++ only), used by bench/vs_gudhi_cech.py.
// Alpha_complex_3d on a CGAL Triangulation_3, a Simplex_tree (pruned to the 2-skeleton unless "full"),
// persistent cohomology over Z/2. Times: construction and persistence, printed on stderr.
//
// Build (GUDHI source tree in $GUDHI, CGAL >= 5 headers, GMP and MPFR installed):
//   g++ -O3 -DNDEBUG -std=c++17 $(for d in $GUDHI/src/*/include; do printf -- "-I%s " $d; done) \
//       bench/gudhi3d.cpp -o gudhi3d -lgmp -lmpfr
// Run:  gudhi3d points.bin [fast|safe|safe-double|exact] [out_h1.txt|-] [full]
//   points.bin = int64 n, then n*3 float64 coordinates (row-major).
#include <gudhi/Alpha_complex_3d.h>
#include <gudhi/Simplex_tree.h>
#include <gudhi/Persistent_cohomology.h>
#include <chrono>
#include <cstdio>
#include <vector>
#include <string>
template<Gudhi::alpha_complex::complexity C, class STO>
int run(const std::vector<double>& xyz, int n, const char* out, bool full){
    using Alpha3 = Gudhi::alpha_complex::Alpha_complex_3d<C, false, false>;
    using Point = typename Alpha3::Bare_point_3;
    using ST = Gudhi::Simplex_tree<STO>;
    using Field = Gudhi::persistent_cohomology::Field_Zp;
    using PCOH = Gudhi::persistent_cohomology::Persistent_cohomology<ST, Field>;
    auto t0 = std::chrono::steady_clock::now();
    std::vector<Point> pts; pts.reserve(n);
    for(int i=0;i<n;i++) pts.emplace_back(xyz[3*i],xyz[3*i+1],xyz[3*i+2]);
    Alpha3 ac(pts);
    ST st; ac.create_complex(st);
    auto t1 = std::chrono::steady_clock::now();
    if(!full) st.prune_above_dimension(2);
    PCOH pcoh(st); pcoh.init_coefficients(2); pcoh.compute_persistent_cohomology(0.0);
    auto t2 = std::chrono::steady_clock::now();
    auto I1 = pcoh.intervals_in_dimension(1), I0 = pcoh.intervals_in_dimension(0);
    double a = std::chrono::duration<double>(t1-t0).count(), b = std::chrono::duration<double>(t2-t1).count();
    fprintf(stderr,"GUDHI C++ Alpha_complex_3d: build %.2f s | persistence %.2f s | TOTAL %.2f s | H0 %zu H1 %zu H2 %zu\n", a, b, a+b, I0.size(), I1.size(), pcoh.intervals_in_dimension(2).size());
    if(out){ FILE* f=fopen(out,"w"); for(auto& [x,y]: I1) fprintf(f,"%.17g %.17g\n",x,y); fclose(f); }
    return 0;
}
int main(int argc, char** argv){
    FILE* f=fopen(argv[1],"rb"); int64_t nn; if(fread(&nn,8,1,f)!=1) return 1; int n=(int)nn;
    std::vector<double> xyz(3*(size_t)n); if(fread(xyz.data(),8,3*(size_t)n,f)!=3*(size_t)n) return 1; fclose(f);
    std::string mode = argc>2 ? argv[2] : "fast";
    const char* out = (argc>3 && std::string(argv[3])!="-") ? argv[3] : nullptr; bool full = argc>4;
    using F = Gudhi::Simplex_tree_options_fast_persistence; using D = Gudhi::Simplex_tree_options_full_featured;
    if(mode=="fast") return run<Gudhi::alpha_complex::complexity::FAST,F>(xyz,n,out,full);
    if(mode=="safe") return run<Gudhi::alpha_complex::complexity::SAFE,F>(xyz,n,out,full);
    if(mode=="safe-double") return run<Gudhi::alpha_complex::complexity::SAFE,D>(xyz,n,out,full);
    return run<Gudhi::alpha_complex::complexity::EXACT,F>(xyz,n,out,full);
}
