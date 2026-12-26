// cech_cycles.hpp -- representative cycles of Čech / alpha bars, as chains of simplices on the input points.
//
// The Čech engines do not work on the Čech complex but on a small complex M with the same persistent homology.
// cycles.hpp gives the cycles of M; an Expander turns a cycle of M into a cycle of the Čech complex K, by a
// filtered chain map M -> K that is a homotopy equivalence at every step. So the result is again supported on
// simplices born by the birth of the bar, is a basis of H_k(K_t) at every t together with the other bars alive
// there, and bounds in K_t from the death of the bar on. There is one Expander per engine:
//   * edges (cech_h1.hpp): a generator is a critical edge closed up through the spanning tree;
//   * plane (cech_plane.hpp): a bar of H_1 is a component of the dual graph that ends; its cycle is the boundary
//     of the union of the faces of that component;
//   * the Morse complexes of cechd.hpp: a critical simplex plus the gradient flow of its boundary.
// All three have integer coefficients, so one map serves Q (primitive integers, big ones on overflow) and F_p.
#pragma once
#include "cycles.hpp"
#include <vector>
#include <cstdint>
#include <memory>
#include <numeric>
#include <algorithm>
#include <stdexcept>

namespace perseus {
namespace cycles {

// coefficient arithmetic: a += s b
struct Small { typedef int64_t T; bool over = false; void axpy(T& a, const T& b, int64_t s) { const __int128 v = (__int128)b * s + a, L = (__int128)1 << 62; if (v > L || v < -L) over = true; else a = (T)v; } static bool zero(const T& a) { return a == 0; } };
struct Large { typedef BigInt T; bool over = false; void axpy(T& a, const T& b, int64_t s) { a = a + b * BigInt(s); } static bool zero(const T& a) { return a.is_zero(); } };
struct Modular { typedef uint64_t T; uint64_t p; bool over = false; void axpy(T& a, const T& b, int64_t s) { int64_t r = (int64_t)((__int128)s % (__int128)p); const uint64_t m = r < 0 ? p - (uint64_t)-r : (uint64_t)r; a = (uint64_t)(((unsigned __int128)b * m + a) % p); } static bool zero(const T& a) { return a == 0; } };

template <class A> struct Simplices {               // k + 1 vertices for every coefficient; the first is born with the bar
    std::vector<int32_t> v; std::vector<typename A::T> c;
};
struct Expander {
    template <class A> using Terms = std::vector<std::pair<int32_t, typename A::T>>;    // cells of the small complex
    virtual ~Expander() {}
    virtual void expand(int k, const Terms<Small>& z, Small& a, Simplices<Small>& out) = 0;
    virtual void expand(int k, const Terms<Large>& z, Large& a, Simplices<Large>& out) = 0;
    virtual void expand(int k, const Terms<Modular>& z, Modular& a, Simplices<Modular>& out) = 0;
};
// D has  template <class A> void apply(int k, const Terms<A>&, A&, Simplices<A>&)
template <class D> struct ExpanderOf : Expander {
    void expand(int k, const Terms<Small>& z, Small& a, Simplices<Small>& out) override { static_cast<D*>(this)->apply(k, z, a, out); }
    void expand(int k, const Terms<Large>& z, Large& a, Simplices<Large>& out) override { static_cast<D*>(this)->apply(k, z, a, out); }
    void expand(int k, const Terms<Modular>& z, Modular& a, Simplices<Modular>& out) override { static_cast<D*>(this)->apply(k, z, a, out); }
};

// The input index of every row of X, which holds the distinct points of pts in some order (shifted or scaled by an
// increasing map in every coordinate): the first of its copies.
inline std::vector<int32_t> input_index(const double* X, size_t n, const std::vector<double>& pts, int d) {
    const size_t m = pts.size() / d; std::vector<int32_t> a(m), b(n), out(n);
    std::iota(a.begin(), a.end(), 0); std::iota(b.begin(), b.end(), 0);
    auto cmp = [d](const double* p, const double* q) { for (int c = 0; c < d; ++c) if (p[c] != q[c]) return p[c] < q[c] ? -1 : 1; return 0; };
    std::sort(a.begin(), a.end(), [&](int32_t i, int32_t j) { const int c = cmp(&pts[(size_t)i * d], &pts[(size_t)j * d]); return c ? c < 0 : i < j; });
    std::sort(b.begin(), b.end(), [&](int32_t i, int32_t j) { return cmp(X + (size_t)i * d, X + (size_t)j * d) < 0; });
    size_t u = 0;
    for (size_t i = 0; i < m; ++i) if (i == 0 || cmp(&pts[(size_t)a[i - 1] * d], &pts[(size_t)a[i] * d])) { if (u >= n) throw std::logic_error("cycles: the points do not match"); out[b[u++]] = a[i]; }
    if (u != n) throw std::logic_error("cycles: the points do not match");
    return out;
}

namespace detail {
template <class A> bool expand_one(Expander& E, int k, Cycle& z, A ar, const std::vector<typename A::T>& c) {
    std::vector<std::pair<int32_t, typename A::T>> in; for (size_t i = 0; i < c.size(); ++i) in.push_back({z.cells[i], c[i]});
    Simplices<A> out; E.expand(k, in, ar, out);
    if (ar.over) return false;
    // vertices in increasing order, and the first coefficient positive (over F_p: 1, as it was up to sign)
    const int w = k + 1; const size_t n = out.c.size(); if (!n) throw std::logic_error("cycles: an empty cycle");
    std::vector<int64_t> sg(n, 1);
    for (size_t i = 0; i < n; ++i) { int32_t* v = &out.v[i * w]; for (int a = 1; a < w; ++a) for (int b = a; b > 0 && v[b] < v[b - 1]; --b) { std::swap(v[b], v[b - 1]); sg[i] = -sg[i]; } }
    bool flip;
    if constexpr (std::is_same<A, Small>::value) flip = (out.c[0] < 0) != (sg[0] < 0);
    else if constexpr (std::is_same<A, Large>::value) flip = out.c[0].neg != (sg[0] < 0);
    else flip = ar.p > 2 && (sg[0] < 0 ? ar.p - out.c[0] : out.c[0]) == ar.p - 1;
    z.cells = std::move(out.v); z.coef.clear(); z.big.clear();
    for (size_t i = 0; i < n; ++i) { typename A::T t{}; ar.axpy(t, out.c[i], flip ? -sg[i] : sg[i]); if constexpr (std::is_same<A, Large>::value) z.big.push_back(std::move(t)); else z.coef.push_back((int64_t)t); }
    if constexpr (std::is_same<A, Large>::value) {
        bool small = true; for (auto& x : z.big) small = small && x.bits() <= 62;
        if (small) { for (auto& x : z.big) { const int64_t t = (int64_t)x.to_u64(); z.coef.push_back(x.neg ? -t : t); } z.big.clear(); }
    }
    return true;
}
}

// the cycles of the small complex (cells by their ids) as chains of simplices; p = 0 over Q
inline void expand_all(CycleSet& S, Expander& E, uint64_t p) {
    const auto t0 = std::chrono::steady_clock::now();
    for (size_t k = 0; k < S.deg.size(); ++k) {
        for (Cycle& z : S.deg[k]) {
            if (p) { std::vector<uint64_t> c(z.coef.begin(), z.coef.end()); detail::expand_one(E, (int)k, z, Modular{p}, c); }
            else {
                Cycle keep = z;
                if (z.big.empty() && detail::expand_one(E, (int)k, z, Small(), keep.coef)) continue;
                std::vector<BigInt> c = keep.big; if (c.empty()) for (int64_t x : keep.coef) c.push_back(BigInt(x));
                z = keep; detail::expand_one(E, (int)k, z, Large(), c);
            }
        }
        S.stride[k] = (int)k + 1;
    }
    S.simplicial = true;
    S.seconds_cycles += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

} // namespace cycles
} // namespace perseus
