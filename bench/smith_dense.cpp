// smith_dense FILE [reps]: zlin::invariant_factors (the entry point integral_homology uses) on a dense integer matrix
// (first line "m n", then the rows), best of reps runs. Prints one JSON object: seconds, rank, the invariant factors
// in decimal, and the timings of the stages of the modular algorithm (smith.hpp) from one more run.
#include "perseus/zlin.hpp"
#include <cstdio>
#include <fstream>
using namespace perseus;
int main(int argc, char** argv) {
    std::ifstream f(argv[1]); size_t m, n; f >> m >> n;
    zlin::Mat<int64_t> A(m, std::vector<int64_t>(n));
    for (auto& r : A) for (auto& x : r) f >> x;
    int reps = argc > 2 ? atoi(argv[2]) : 3;
    double best = 1e30; std::vector<BigInt> d;
    for (int k = 0; k < reps; ++k) {
        auto t0 = std::chrono::steady_clock::now();
        d = zlin::invariant_factors(A);
        best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    smith_dense::Stats S; smith_dense::invariant_factors(A, &S);
    printf("{\"m\": %zu, \"n\": %zu, \"rank\": %zu, \"seconds\": %.5f, \"factors\": [", m, n, d.size(), best);
    bool first = true; for (auto& x : d) if (!(x == BigInt(1))) { printf("%s\"%s\"", first ? "" : ", ", x.str().c_str()); first = false; }
    printf("], \"stages\": {\"rank_profile\": %.5f, \"solves\": %.5f, \"det_mod_primes\": %.5f, \"primes\": %d, \"rough\": %.5f, \"local\": %.5f, \"hadamard_bits\": %.0f, \"det_bits\": %.0f}}\n",
           S.t_profile, S.t_solve, S.t_det, S.primes, S.t_rough, S.t_local, S.hadamard_bits, S.det_bits);
}
