// uniform.hpp -- barcodes and the bad-prime certificate of a chain complex whose cells are all born at one value b,
// read off its integral homology instead of a reduction over Q and reruns over F_p.
//
// Universal coefficients: H_k(K; F_p) = H_k(K; Z) (x) F_p + Tor(H_{k-1}(K; Z), F_p), so it has dimension
// free_k + t_k(p) + t_{k-1}(p), with t_k(p) the number of torsion coefficients of H_k divisible by p (over Q: free_k).
// Every cell is born at b, so every class of H_k(K; F) is a bar [b, inf). The pairs of a reduction are zero-length
// bars [b, b) when those are asked for: rank_F d_{k+1} of them in degree k, and rank_{F_p} d_{k+1} = rank_Z d_{k+1} - t_k(p)
// because the invariant factors of d_{k+1} divisible by p are those that vanish mod p. So the F_p barcode differs from
// the Q barcode exactly when p divides a torsion coefficient in degrees <= maxdim: the bad primes are the prime factors
// of the torsion coefficients, first in the lowest degree with such a coefficient. Numbers that could not be split
// are reported as groups ("every prime factor of N"): with a coprime base of the torsion coefficients, every prime
// factor of one base element divides the same coefficients, so they all behave alike.
#pragma once
#include "chain.hpp"
#include "certify.hpp"
#include "numtheory.hpp"
#include <chrono>

namespace perseus {
namespace uniform {

inline bool births_uniform(const FilteredComplex& C, double& b) {
    if (C.size() == 0) { b = 0; return true; }
    b = C.birth[0];
    for (size_t c = 1; c < C.size(); ++c) if (C.birth[c] != b) return false;
    return true;
}

struct Derived {
    double b = 0; int maxdim = 0; bool keep_zero = false;
    IntegralHomology H;
    std::vector<std::pair<int, double>> zero;       // cancelled pairs of an algebraic Morse reduction: [x, x) in degree k
    double seconds = 0;

    // t_k(x): torsion coefficients of H_k divisible by x (x = 0: none)
    size_t t(int k, const BigInt& x) const {
        if (x.is_zero() || k < 0 || k >= (int)H.torsion.size()) return 0;
        size_t c = 0;
        for (auto& d : H.torsion[k]) { BigInt q, r; divmod(d, x, q, r); if (r.is_zero()) ++c; }
        return c;
    }
    // the barcode over Q (x = 0) or over F_p for every prime p dividing x (x prime, or a base element of the torsion)
    Barcode bars(const BigInt& x) const {
        const double INF = std::numeric_limits<double>::infinity();
        Barcode B(maxdim + 1);
        for (int k = 0; k <= maxdim; ++k) {
            size_t fr = (k < (int)H.free.size() ? H.free[k] : 0) + t(k, x) + t(k - 1, x);
            for (size_t i = 0; i < fr; ++i) B[k].push_back({b, INF});
            if (keep_zero) {
                size_t rk = k < (int)H.rank.size() ? H.rank[k] : 0, z = rk - t(k, x);
                for (size_t i = 0; i < z; ++i) B[k].push_back({b, b});
            }
        }
        if (keep_zero) for (auto& z : zero) if (z.first >= 0 && z.first <= maxdim) B[z.first].push_back({z.second, z.second});
        for (auto& v : B) std::sort(v.begin(), v.end());
        return B;
    }
    Certificate certificate() const {
        auto t0 = std::chrono::steady_clock::now();
        Certificate c;
        c.mode = "proved"; c.arithmetic = "derived from the integral homology (every cell is born at the same value)";
        c.barcode_ok = true; c.classified = true;
        // coprime base of the torsion coefficients, then factor each element as far as is cheap
        std::vector<BigInt> base;
        for (int k = 0; k <= maxdim && k < (int)H.torsion.size(); ++k) for (auto& d : H.torsion[k]) smith_dense::coprime_base_insert(base, d);
        std::vector<std::pair<BigInt, bool>> parts;   // (number, group)
        for (auto& e : base) {
            std::map<uint64_t, int> small; std::vector<BigInt> unres, big;
            // the effort of the certificate of the Q run up to 256 bits; beyond, an eighth of it (rho steps cost the
            // square of the length, and a number that is not split is still certified, as a group)
            factor_big(e, small, unres, big, e.bits() <= 256 ? 1u << 16 : 1u << 13);
            for (auto& kv : small) parts.push_back({BigInt::from_u64(kv.first), false});
            for (auto& x : big) parts.push_back({x, false});
            for (auto& x : unres) parts.push_back({x, true});
        }
        Barcode Q = bars(BigInt(0));
        for (auto& pg : parts) {
            const BigInt& x = pg.first;
            int k0 = -1;
            for (int k = 0; k <= maxdim && k0 < 0; ++k) if (t(k, x)) k0 = k;
            if (k0 < 0) continue;
            BadPrime bp; bp.k0 = k0;
            Barcode Bp = bars(x);
            bp.only_p = bar_diff(Bp, Q, k0); bp.only_q = bar_diff(Q, Bp, k0);
            if (x.fits_u64() && x.to_u64() < (1ULL << 63) && !pg.second) { bp.p = x.to_u64(); c.candidates[bp.p] = k0; }
            else { bp.p = 0; bp.big = x; bp.is_big = true; bp.group = pg.second; c.big_candidates.push_back({x, k0}); if (pg.second) c.groups.push_back(x); }
            c.bad.push_back(std::move(bp));
        }
        std::stable_sort(c.bad.begin(), c.bad.end(), [](const BadPrime& a, const BadPrime& b) {
            if (a.is_big != b.is_big) return !a.is_big;
            return a.is_big ? a.big < b.big : a.p < b.p; });
        c.t_q = seconds; c.t_recon = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return c;
    }
};

// C: the (residual) complex, all births equal; zero: the cancelled pairs of the reduction that produced it
inline Derived derive(const FilteredComplex& C, int maxdim, bool keep_zero, const std::vector<std::pair<int, double>>* zero = nullptr) {
    auto t0 = std::chrono::steady_clock::now();
    Derived D;
    if (!births_uniform(C, D.b)) throw std::invalid_argument("uniform barcode requires equal births");
    D.maxdim = maxdim; D.keep_zero = keep_zero;
    D.H = integral_homology(C, maxdim);
    if (zero) D.zero = *zero;
    D.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return D;
}

} // namespace uniform
} // namespace perseus
