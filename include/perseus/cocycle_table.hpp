// One 2-cochain f of a Rips complex as a table: for every edge xy (by rank) and vertex z the value f(x, y, z), alternating in its
// arguments; the row of an edge x < y holds f(x, y, .). Used by the engine of rips_engine.hpp for a column that has become long.
//
// Let ab be the edge of level r, L its earlier common neighbours, and f a cocycle on the complex before r. The triangles abw, w in L,
// are new, and f(a, b, .) = p has to satisfy, for every edge ww' of L (a tetrahedron abww'),
//        p(w') - p(w) = f(a, w, w') - f(b, w, w').                                                                        (*)
//  * If some z in L is adjacent to all others, p(z) = 0 and p(w) = f(a, z, w) - f(b, z, w) is a solution: two rows of the table.
//  * Otherwise p is found by a search through each component of L, which starts anywhere with 0; one pass over the rows of the
//    vertices of L also checks (*). Where it fails, the edges of L that violate it go to the usual elimination.
//
// Over F_2 the values are bits. Over F_p and Q they are integers in [-63, 63], reduced modulo p when p < 128. Whatever does not fit (a
// denominator, a larger number) makes the operation fail, and the caller goes back to chains.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <new>
#include <type_traits>
#include <vector>
#include "ring.hpp"

namespace perseus {

// The integer c with |c| <= 63 that a ring element comes from, where there is one. For other rings: no table.
struct SmallInteger {
    static constexpr int MAX = 63;
    static bool range(int64_t s, int& c) { c = (int)s; return s >= -MAX && s <= MAX; }
    static bool of(const GF2&, uint8_t v, int& c) { c = v; return true; }
    static bool of(const Q64&, const Q64::T& v, int& c) { return v.d == 1 && range(v.n, c); }
    static bool of(const QHyb&, const QHyb::T& v, int& c) { return !v.b && v.d == 1 && range(v.n, c); }
    template <class U, int K> static bool of(const Mont<U, K>& ring, const typename Mont<U, K>::T& v, int& c) {
        uint64_t q[K]; ring.residues(v, q); int64_t s = 0;
        for (int l = 0; l < K; ++l) { const uint64_t p = ring.modulus(l); const int64_t x = q[l] > p / 2 ? -(int64_t)(p - q[l]) : (int64_t)q[l]; if (l && x != s) return false; s = x; }
        return range(s, c);
    }
    // the prime when it is so small that values have to be reduced, 0 when it is large (or there is none), -1: no table
    static int prime(const GF2&) { return 0; } static int prime(const Q64&) { return 0; } static int prime(const QHyb&) { return 0; }
    template <class U, int K> static int prime(const Mont<U, K>& ring) { int s = 0; for (int l = 0; l < K; ++l) { const uint64_t p = ring.modulus(l); if (p < 128) s = K > 1 ? -1 : (int)p; else if (p < 1024 && s == 0) s = -1; } return s; }
};
template <class R> struct HasTable : std::false_type {};
template <> struct HasTable<GF2> : std::true_type {};
template <> struct HasTable<Q64> : std::true_type {};
template <> struct HasTable<QHyb> : std::true_type {};
template <class U, int K> struct HasTable<Mont<U, K>> : std::true_type {};

template <class R> class CocycleTable {
public:
    typedef typename R::T T; typedef uint64_t W;
    static constexpr bool F2 = std::is_same<R, GF2>::value;
    static constexpr int MAX = SmallInteger::MAX;
    static size_t row_bytes(int words) { return (size_t)words * (F2 ? 8 : 64); }

    CocycleTable(const R& r, size_t edges, int words, const int32_t* rank, int stride)
        : ring(r), WD(words), RB(row_bytes(words)), RK(rank), ST(stride), used(edges, 0), touched(words, 0), pot(words, 0), queue(words), val(F2 ? 0 : (size_t)words * 64), mask(F2 ? 0 : (size_t)words * 64) {
        tab = (unsigned char*)std::calloc(edges, RB); if (!tab) throw std::bad_alloc();
        small = SmallInteger::prime(ring); if (small < 0) { usable = false; small = 0; } half = small / 2;
    }
    ~CocycleTable() { std::free(tab); }
    CocycleTable(const CocycleTable&) = delete; CocycleTable& operator=(const CocycleTable&) = delete;
    bool ok() const { return usable; }
    void clear() {
        for (size_t r = 0; r < used.size(); ++r) if (used[r]) { std::fill_n(tab + r * RB, RB, (unsigned char)0); used[r] = 0; }
        std::fill(touched.begin(), touched.end(), 0); count = 0; any = false;
    }
    size_t cells() const { return count; }                             // triangles stored so far, roughly

    // f += v on the triangle x < y < z with edges of ranks xy, xz, yz
    bool add(int x, int y, int z, int32_t xy, int32_t xz, int32_t yz, const T& v) {
        int c; if (!lift(v, c)) return false;
        if (!c) return true;
        ++count; touch(x); touch(y); touch(z); return put(xy, z, c) && put(xz, y, -c) && put(yz, x, c);
    }
    // the potential p of the level of ab: from the apex z
    bool cone(int a, int b, int z, const W* L) {
        const int32_t az = rk(a, z), bz = rk(b, z); any = false;
        if (!used[az] && !used[bz]) return true;
        range(L); const unsigned char* ra = tab + (size_t)az * RB; const unsigned char* rb = tab + (size_t)bz * RB;
        if constexpr (F2) { const W* x = (const W*)ra; const W* y = (const W*)rb; W o = 0; for (int t = t0; t < t1; ++t) o |= pot[t] = (x[t] ^ y[t]) & L[t]; any = o != 0; return true; }
        else {
            expand(L); const int m = 64 * t0, n = 64 * (t1 - t0); int8_t* p = val.data() + m; const int8_t* k = mask.data() + m;
            return difference(a, b, z, ra + m, rb + m, [&](auto d) {
                int8_t o = 0, big = 0; const int8_t h = (int8_t)half, q = (int8_t)small;
                if (small) for (int i = 0; i < n; ++i) { int8_t v = (int8_t)(d(i) & k[i]); v = (int8_t)(v - (v > h ? q : 0) + (v < -h ? q : 0)); p[i] = v; o |= v; }
                else for (int i = 0; i < n; ++i) { const int8_t v = (int8_t)(d(i) & k[i]); p[i] = v; o |= v; big |= (int8_t)(v > MAX) | (int8_t)(v < -MAX); }
                any = o != 0; return !big;
            });
        }
    }
    // the same by a search; G: the neighbours so far, WD words per vertex, and B the same with a byte -1 or 0 per vertex (not
    // for F_2). fits: (*) holds for every edge of L
    bool link(int a, int b, const W* L, const W* G, const int8_t* B, bool& fits) {
        fits = true; any = false; bool zero = true; range(L);
        if (has(a) || has(b)) for (int t = t0; t < t1 && zero; ++t) for (W m = L[t]; m && zero; m &= m - 1) { const int y = t * 64 + __builtin_ctzll(m); zero = !used[rk(a, y)] && !used[rk(b, y)]; }
        if (zero) return true;
        std::vector<W>& rem = queue; std::copy(L + t0, L + t1, rem.begin() + t0); order.clear();
        if constexpr (F2) std::fill(pot.begin() + t0, pot.begin() + t1, 0); else { expand(L); std::fill(val.begin() + 64 * t0, val.begin() + 64 * t1, 0); }
        for (int s = t0; s < t1; ++s) while (rem[s]) {
            size_t h = order.size(); order.push_back(s * 64 + __builtin_ctzll(rem[s])); rem[s] &= rem[s] - 1;
            for (; h < order.size(); ++h) {
                const int y = order[h]; const W* g = G + (size_t)y * WD; const unsigned char* ra = tab + (size_t)rk(a, y) * RB; const unsigned char* rb = tab + (size_t)rk(b, y) * RB;
                if constexpr (F2) {
                    const W* x = (const W*)ra; const W* z = (const W*)rb; const W py = (pot[y >> 6] >> (y & 63) & 1) ? ~W(0) : 0; W bad = 0;
                    for (int t = t0; t < t1; ++t) { const W d = x[t] ^ z[t] ^ py; W n = rem[t] & g[t]; pot[t] |= d & n; rem[t] &= ~n; bad |= (d ^ pot[t]) & g[t] & L[t]; for (; n; n &= n - 1) order.push_back(t * 64 + __builtin_ctzll(n)); }
                    if (bad) fits = false;
                } else if (!difference(a, b, y, ra, rb, [&](auto d) {                      // d(w) = f(a, y, w) - f(b, y, w)
                    int8_t* p = val.data(); const int py = p[y]; bool big = false;
                    for (int t = t0; t < t1; ++t) {
                        W n = rem[t] & g[t]; rem[t] &= ~n;
                        for (; n; n &= n - 1) { const int w = t * 64 + __builtin_ctzll(n), v = reduce(py + reduce(d(w))); big |= v > MAX || v < -MAX; p[w] = (int8_t)v; order.push_back(w); }
                    }
                    if (big) return false;
                    int8_t bad = 0; const int8_t* k = mask.data(); const int8_t* e = B + (size_t)y * WD * 64; const int8_t c = (int8_t)py, h = (int8_t)half, q = (int8_t)small; const int i1 = 64 * t1;
                    if (small) for (int i = 64 * t0; i < i1; ++i) { int8_t u = (int8_t)(p[i] - c), v = (int8_t)d(i); u = (int8_t)(u - (u > h ? q : 0) + (u < -h ? q : 0)); v = (int8_t)(v - (v > h ? q : 0) + (v < -h ? q : 0)); bad |= (int8_t)((u ^ v) & e[i] & k[i]); }
                    else for (int i = 64 * t0; i < i1; ++i) bad |= (int8_t)(((int8_t)(p[i] - c) ^ (int8_t)d(i)) & e[i] & k[i]);
                    if (bad) fits = false;
                    return true;
                })) return false;
            }
        }
        if constexpr (F2) { W o = 0; for (int t = t0; t < t1; ++t) o |= pot[t]; any = o != 0; } else { int8_t o = 0; for (int i = 64 * t0; i < 64 * t1; ++i) o |= val[i]; any = o != 0; }
        return true;
    }
    // the tetrahedra a, b, w, w' that violate (*): emit(w, w', value of the coboundary on (a, b, w, w')), w < w'
    template <class F> void misfits(int a, int b, const W* L, const W* G, F&& emit) {
        for (int s = t0; s < t1; ++s) for (W m0 = L[s]; m0; m0 &= m0 - 1) {
            const int y = s * 64 + __builtin_ctzll(m0); const W* g = G + (size_t)y * WD; const unsigned char* ra = tab + (size_t)rk(a, y) * RB; const unsigned char* rb = tab + (size_t)rk(b, y) * RB;
            if constexpr (F2) {
                const W* x = (const W*)ra; const W* z = (const W*)rb; const W py = (pot[y >> 6] >> (y & 63) & 1) ? ~W(0) : 0;
                for (int t = s; t < t1; ++t) { W d = (x[t] ^ z[t] ^ py ^ pot[t]) & g[t] & L[t]; if (t == s) d &= ~W(0) << (y & 63); for (; d; d &= d - 1) emit(y, t * 64 + __builtin_ctzll(d), 1); }
            } else difference(a, b, y, ra, rb, [&](auto d) {
                for (int t = s; t < t1; ++t) { W n = g[t] & L[t]; if (t == s) n &= ~W(0) << (y & 63); for (; n; n &= n - 1) { const int w = t * 64 + __builtin_ctzll(n), o = reduce(reduce(val[w] - val[y]) - reduce(d(w))); if (o) emit(y, w, o); } }
                return true;
            });
        }
    }
    // p(w) += v
    bool shift(int w, const T& v) { int c; if (!lift(v, c)) return false; if constexpr (F2) { pot[w >> 6] ^= (W)(c & 1) << (w & 63); return true; } else { const int s = reduce(val[w] + c); if (s > MAX || s < -MAX) return false; val[w] = (int8_t)s; return true; } }
    void changed() { any = true; }
    // f(a, b, .) = p, for the edge ab of rank r, a < b
    bool store(int32_t r, int a, int b, const W* L) {
        if (!any) return true;
        touch(a); touch(b); bool good = true;
        for (int t = t0; t < t1; ++t) for (W m = F2 ? pot[t] : L[t]; m; m &= m - 1) {
            const int w = t * 64 + __builtin_ctzll(m), c = F2 ? 1 : val[F2 ? 0 : w]; if (!c) continue;
            ++count; touch(w); good &= put(r, w, c) && put(rk(a, w), b, a < w ? -c : c) && put(rk(b, w), a, b < w ? c : -c);
        }
        return good;
    }
    // the triangles x < y < z with f != 0, those of the edge xy of rank r that come with it: emit(w, f(x, y, w))
    template <class F> void row(int32_t r, int a, int b, F&& emit) const {
        if (!used[r]) return;
        const unsigned char* p = tab + (size_t)r * RB; const int32_t* ra = RK + (size_t)a * ST; const int32_t* rb = RK + (size_t)b * ST;
        if constexpr (F2) { const W* x = (const W*)p; for (int t = 0; t < WD; ++t) for (W m = x[t]; m; m &= m - 1) { const int w = t * 64 + __builtin_ctzll(m); if (ra[w] < r && rb[w] < r) emit(w, 1); } }
        else { const W* x = (const W*)p; for (int t = 0; t < WD * 8; ++t) if (x[t]) for (int i = 0; i < 8; ++i) if (const int c = ((const int8_t*)(x + t))[i]) { const int w = t * 8 + i; if (ra[w] < r && rb[w] < r) emit(w, c); } }
    }

private:
    const R& ring; const int WD; const size_t RB; const int32_t* const RK; const int ST; unsigned char* tab = nullptr; bool usable = true, any = false; int small = 0, half = 0; size_t count = 0;
    std::vector<unsigned char> used;                                    // the rows that were ever written to
    std::vector<W> touched, pot, queue; std::vector<int8_t> val, mask; std::vector<int> order; int t0 = 0, t1 = 0;   // L is 0 outside of the words [t0, t1)

    int32_t rk(int a, int b) const { return RK[(size_t)a * ST + b]; }
    void range(const W* L) { t0 = 0; t1 = WD; while (t1 > 0 && !L[t1 - 1]) --t1; while (t0 < t1 && !L[t0]) ++t0; }
    bool has(int v) const { return touched[v >> 6] >> (v & 63) & 1; }
    void touch(int v) { touched[v >> 6] |= W(1) << (v & 63); }
    int reduce(int v) const { return small ? (v > half ? v - small : v < -half ? v + small : v) : v; }
    bool put(int32_t r, int z, int c) {
        used[r] = 1;
        if constexpr (F2) { ((W*)(tab + (size_t)r * RB))[z >> 6] ^= (W)(c & 1) << (z & 63); return true; }
        else { int8_t& x = ((int8_t*)(tab + (size_t)r * RB))[z]; const int s = reduce(x + c); if (s > MAX || s < -MAX) return false; x = (int8_t)s; return true; }
    }
    bool lift(const T& v, int& c) const { return SmallInteger::of(ring, v, c); }
    static void expand_word(W m, int8_t* o) { for (int i = 0; i < 8; ++i) { W x = (m >> (8 * i) & 0xFF) * 0x0101010101010101ull & 0x8040201008040201ull; x = ((x + 0x7F7F7F7F7F7F7F7Full) | x) >> 7 & 0x0101010101010101ull; x *= 0xFF; std::copy_n((const int8_t*)&x, 8, o + 8 * i); } }
    void expand(const W* L) { for (int t = t0; t < t1; ++t) expand_word(L[t], mask.data() + t * 64); }
    // g(d) with d(i) = f(a, y, i) - f(b, y, i), given the rows of ay and by from some vertex on; |d| <= 126
    template <class F> static bool difference(int a, int b, int y, const unsigned char* ra, const unsigned char* rb, F&& g) {
        const int8_t* x = (const int8_t*)ra; const int8_t* z = (const int8_t*)rb;
        if (a < y) { if (b < y) return g([=](int i) { return x[i] - z[i]; }); return g([=](int i) { return x[i] + z[i]; }); }
        if (b < y) return g([=](int i) { return -x[i] - z[i]; });
        return g([=](int i) { return z[i] - x[i]; });
    }
};

}  // namespace perseus
