// cubical_morse.hpp -- persistent (co)homology of a top-cell cubical filtration through a filtered discrete
// gradient (Mischaikow-Nanda 2013), with the critical cells reduced instead of all cells.
//
// The filtration. Top cubes are totally ordered by (birth index, position); a cell enters with its first top
// coface tau. The cells entering with tau form the block L(tau) = cl(tau) - A(tau), where A(tau) is the union
// of the faces tau shares with the earlier top cubes among its 3^d - 1 neighbours. A(tau) depends only on
// which neighbours are earlier, so every block is one of finitely many "patterns" (subcomplexes of the
// boundary of the d-cube).
//
// The gradient. Each pattern gets an acyclic matching on L(tau): by elements (LocalCube::elements), then, when
// that is not seen to be optimal, a deterministic greedy pass, and when this leaves more critical cells than
// rank H_*(cl tau, A; F_2) (the minimum), an exact search over removal orders. Every pattern met in 2D and 3D is perfect, and so is every pattern we have met in 4D; a pattern
// that is not costs only extra critical cells, never correctness. Matchings live inside blocks, so the
// gradient is filtered, and the Morse complex is filtered chain-homotopy equivalent (over Z) to the cubical
// complex. Barcodes therefore agree over every coefficient ring, and so does the bad-prime list. Positive-
// length bars depend only on the filtration by values; zero-length bars (--zero-length) are recovered by
// counting, n_k(v) = births_k(v) + deaths_{k-1}(v).
//
// Order inside a block: a topological order of the block's modified Hasse diagram (matched pairs point up,
// other incidences down). With ord = reverse topological position, the key (birth, tau position, ord)
// strictly increases along every coboundary V-path step and strictly decreases along every boundary step,
// so it is a filtration order on the Morse complex and a processing order for path sums.
//
// The reductions. H0 is union-find on critical vertices: the Morse boundary of a critical edge joins the
// ends of the two descending V-paths from its vertices (memoised, so every vertex is walked once). Degree
// d-1 is the dual union-find on critical top cells, the same way. Degrees 1..d-2 use the explicit Morse
// coboundary (integer path sums, computed once) and cohomology with clearing, as in the classic engine.
#pragma once
#include "io.hpp"
#include "ring.hpp"
#include "bitcol.hpp"
#include "types.hpp"
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <cstring>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <functional>
#include <map>
#include <array>
#include <atomic>
#include <deque>
#include <type_traits>
#include <mutex>
#include <thread>
#include <exception>

namespace perseus {

namespace cubdmt {

struct M128 {
    uint64_t lo = 0, hi = 0;
    bool test(int i) const { return i < 64 ? (lo >> i) & 1 : (hi >> (i - 64)) & 1; }
    void set(int i) { if (i < 64) lo |= 1ULL << i; else hi |= 1ULL << (i - 64); }
    void clr(int i) { if (i < 64) lo &= ~(1ULL << i); else hi &= ~(1ULL << (i - 64)); }
    M128& operator|=(const M128& o) { lo |= o.lo; hi |= o.hi; return *this; }
    bool operator==(const M128& o) const { return lo == o.lo && hi == o.hi; }
    bool any() const { return lo || hi; }
    M128 operator&(const M128& o) const { M128 r; r.lo = lo & o.lo; r.hi = hi & o.hi; return r; }
    M128 operator|(const M128& o) const { M128 r; r.lo = lo | o.lo; r.hi = hi | o.hi; return r; }
    M128 operator~() const { M128 r; r.lo = ~lo; r.hi = ~hi; return r; }
};

inline M128 shl(const M128& m, int s) { M128 r; r.lo = m.lo << s; r.hi = m.hi << s | m.lo >> (64 - s); return r; }     // 0 < s < 64
inline M128 shr(const M128& m, int s) { M128 r; r.hi = m.hi >> s; r.lo = m.lo >> s | m.hi << (64 - s); return r; }

// one block's matching: for each cell of L, its local index, its mate code (0 critical, else 1 + 2*axis +
// side: the mate is the cell at local offset +-1 along axis) and its order inside the block
struct PCell { uint8_t loc, code, ord; };
struct Pattern { uint32_t start = 0; uint16_t len = 0; uint8_t critical = 0, minimum = 0; };

// the closed d-cube as a local complex: cells = offset vectors in {-1,0,1}^d, index sum (o_i + 1) 3^i
class LocalCube {
public:
    int d = 0, n = 0, center = 0;
    std::vector<int> dim;
    std::vector<std::vector<int>> faces, cofaces;
    std::vector<M128> up;               // up[e]: the cells of the face shared with the neighbour at offset e
    std::vector<M128> facm, cofm;       // faces / cofaces of each cell as masks
    std::vector<int> off;               // off[i * d + a] in {-1, 0, 1}
    std::vector<int> posd;              // index of each cell among the cells of its dimension
    M128 dmask[17], all;                // the cells of each dimension, all cells
    M128 digit[5][3]; int pw[5];        // the cells with offset -1, 0, 1 along an axis; 3^axis
    mutable std::vector<int> m1, m2, ordv, sq, sq2;   // scratch
    long long exact_calls = 0, imperfect = 0, second = 0;

    explicit LocalCube(int d_) : d(d_) {
        n = 1; for (int i = 0; i < d; ++i) n *= 3;
        if (n > 128) throw std::runtime_error("LocalCube: dimension too large");
        off.assign((size_t)n * d, 0); dim.assign(n, 0); faces.assign(n, {}); cofaces.assign(n, {});
        for (int i = 0; i < n; ++i) { int r = i; for (int a = 0; a < d; ++a) { off[i * d + a] = r % 3 - 1; r /= 3; if (off[i * d + a] == 0) ++dim[i]; } }
        center = (n - 1) / 2;
        { int cnt[17] = {0}; posd.assign(n, 0); for (int i = 0; i < n; ++i) { posd[i] = cnt[dim[i]]++; dmask[dim[i]].set(i); } }
        { int q = 1; for (int a = 0; a < d; ++a, q *= 3) { pw[a] = q; for (int i = 0; i < n; ++i) digit[a][off[i * d + a] + 1].set(i); } for (int i = 0; i < n; ++i) all.set(i); }
        int p3[16]; p3[0] = 1; for (int a = 1; a < d; ++a) p3[a] = 3 * p3[a - 1];
        for (int i = 0; i < n; ++i)
            for (int a = 0; a < d; ++a) if (off[i * d + a] == 0)
                for (int s : {-1, 1}) { int j = i + s * p3[a]; faces[i].push_back(j); cofaces[j].push_back(i); }
        facm.assign(n, M128()); cofm.assign(n, M128());
        for (int i = 0; i < n; ++i) { for (int f : faces[i]) facm[i].set(f); for (int c : cofaces[i]) cofm[i].set(c); }
        up.assign(n, M128());
        for (int e = 0; e < n; ++e) {
            if (e == center) continue;
            for (int o = 0; o < n; ++o) {
                bool in = true;
                for (int a = 0; a < d && in; ++a) if (off[e * d + a] != 0 && off[e * d + a] != off[o * d + a]) in = false;
                if (in) up[e].set(o);
            }
        }
    }

    // sum of F_2 ranks of H_*(cl tau, A)
    int minimum(const M128& A) const {
        int nl = 0; for (int i = 0; i < n; ++i) if (!A.test(i)) ++nl;
        const std::vector<int>& pos = posd;
        int rk = 0;
        for (int p = 1; p <= d; ++p) {
            uint64_t rows[64]; bool have[64] = {false};
            for (int c = 0; c < n; ++c) {
                if (dim[c] != p || A.test(c)) continue;
                uint64_t v = 0;
                for (int f : faces[c]) if (!A.test(f)) v |= 1ULL << pos[f];
                while (v) {
                    int h = 63 - __builtin_clzll(v);
                    if (have[h]) v ^= rows[h]; else { have[h] = true; rows[h] = v; ++rk; break; }
                }
            }
        }
        return nl - 2 * rk;
    }

    // greedy removal from the top (and, if coreduce, from the bottom), on bit masks; returns the mate array
    // (-1 critical, -2 not in L) and the number of critical cells
    int greedy(const M128& A, bool coreduce, std::vector<int>& mate, std::vector<int>* seq = nullptr) const {
        M128 live; for (int i = 0; i < n; ++i) if (!A.test(i)) live.set(i);
        mate.assign(n, -2);
        if (seq) seq->clear();
        for (int i = 0; i < n; ++i) if (live.test(i)) mate[i] = -1;
        auto cnt = [&](const M128& m) { return __builtin_popcountll(m.lo & live.lo) + __builtin_popcountll(m.hi & live.hi); };
        auto none = [&](const M128& m) { return !(m.lo & live.lo) && !(m.hi & live.hi); };
        int crit = 0;
        while (live.any()) {
            int pf = -1, pc = -1;
            for (int w = 1; w >= 0 && pf < 0; --w) {                  // top: c maximal, f's only live coface is c
                uint64_t bits = w ? live.hi : live.lo;
                while (bits && pf < 0) {
                    int c = 63 - __builtin_clzll(bits) + 64 * w; bits &= ~(1ULL << (c - 64 * w));
                    if (!none(cofm[c])) continue;
                    for (int f : faces[c]) if (live.test(f) && cnt(cofm[f]) == 1) { pf = f; pc = c; break; }
                }
            }
            if (pf < 0 && coreduce)
                for (int f = 0; f < n && pf < 0; ++f) {                // bottom: f minimal, c's only live face is f
                    if (!live.test(f) || !none(facm[f])) continue;
                    for (int c : cofaces[f]) if (live.test(c) && cnt(facm[c]) == 1) { pf = f; pc = c; break; }
                }
            if (pf >= 0) { mate[pf] = pc; mate[pc] = pf; live.clr(pf); live.clr(pc); if (seq) { seq->push_back(pf); seq->push_back(pc); } continue; }
            int best = -1;                                            // stuck: a maximal cell of highest dimension
            for (int c = 0; c < n; ++c) if (live.test(c) && none(cofm[c]) && (best < 0 || dim[c] > dim[best])) best = c;
            ++crit; live.clr(best); if (seq) seq->push_back(best);
        }
        return crit;
    }

    // greedy(A, false, ...) with its choices, kept up to date instead of searched for: cc[f] counts the live cofaces of
    // f, and mx holds the maximal live cells. Also returns the Euler characteristic of L.
    int greedy_top(const M128& A, std::vector<int>& mate, std::vector<int>& seq, int& chi) const {
        uint8_t cc[128]; bool live[128]; uint64_t mx[2] = {0, 0}; int left = 0, crit = 0;
        mate.assign(n, -2); seq.clear(); chi = 0;
        for (int i = 0; i < n; ++i) { live[i] = !A.test(i); if (live[i]) { mate[i] = -1; ++left; chi += dim[i] & 1 ? -1 : 1; } }
        for (int i = 0; i < n; ++i) if (live[i]) { int k = 0; for (int c : cofaces[i]) k += live[c]; cc[i] = (uint8_t)k; if (!k) mx[i >> 6] |= 1ULL << (i & 63); }
        auto drop = [&](int x) {
            live[x] = false; --left; mx[x >> 6] &= ~(1ULL << (x & 63)); seq.push_back(x);
            for (int g : faces[x]) if (live[g] && --cc[g] == 0) mx[g >> 6] |= 1ULL << (g & 63);
        };
        while (left) {
            int pf = -1, pc = -1;
            for (int w = 1; w >= 0 && pf < 0; --w)
                for (uint64_t bits = mx[w]; bits && pf < 0;) {
                    const int c = 63 - __builtin_clzll(bits) + 64 * w; bits &= ~(1ULL << (c - 64 * w));
                    for (int f : faces[c]) if (live[f] && cc[f] == 1) { pf = f; pc = c; break; }
                }
            if (pf >= 0) {                                 // f is listed first; it becomes maximal only through c
                mate[pf] = pc; mate[pc] = pf; seq.push_back(pf); live[pf] = false; --left;
                for (int g : faces[pf]) if (live[g] && --cc[g] == 0) mx[g >> 6] |= 1ULL << (g & 63);
                drop(pc); continue;
            }
            int best = -1;
            for (int w = 0; w < 2; ++w) for (uint64_t bits = mx[w]; bits; bits &= bits - 1) { const int c = __builtin_ctzll(bits) + 64 * w; if (best < 0 || dim[c] > dim[best]) best = c; }
            ++crit; drop(best);
        }
        return crit;
    }

    // Matching by elements. Write a cell as the simplex of the cross-polytope spanned by its nonzero offsets. For a convex set C
    // of cells and a vertex x, match s with s + x whenever both lie in C. The rest falls into A = {s without x : s + x not in C},
    // closed upwards in C, and B = {s with x : s - x not in C}, closed downwards; both are convex, so each is treated in the same
    // way with a vertex of its own. No cell of A lies below one of B or of the matched part M, and M lies over the poset of the
    // s - x, so A, then M by falling size of s - x, then B, is a reverse topological order of the modified Hasse diagram (the
    // matching is acyclic; compare Jonsson, Simplicial Complexes of Graphs, Lemma 4.1). seq receives the cells in this order,
    // the two cells of a pair next to each other, coface first. Returns the number of critical cells.
    int elements(const M128& C, int8_t* code, uint8_t* seq, int& len) const {
        const auto cnt = [](const M128& m) { return __builtin_popcountll(m.lo) + __builtin_popcountll(m.hi); };
        const auto emit = [&](M128 m, auto&& f) { while (m.lo) { f(__builtin_ctzll(m.lo)); m.lo &= m.lo - 1; } while (m.hi) { f(64 + __builtin_ctzll(m.hi)); m.hi &= m.hi - 1; } };
        int best = 0, bx = -1; M128 bc;
        for (int a = d; a-- > 0;) {                        // the cofaces c = f +- 3^a of the matched pairs, for the vertices x = (a, -1), (a, +1)
            const M128 mid = C & digit[a][1], u = shl(C & digit[a][0], pw[a]) & mid, v = shr(C & digit[a][2], pw[a]) & mid; const int nu = cnt(u), nv = cnt(v);
            if (nu > best) { best = nu; bx = 2 * a; bc = u; }
            if (nv > best) { best = nv; bx = 2 * a + 1; bc = v; }
        }
        if (bx < 0) { int n0 = 0; for (int q = 0; q <= d; ++q) emit(C & dmask[q], [&](int c) { code[c] = 0; seq[len++] = (uint8_t)c; ++n0; }); return n0; }
        const int a = bx >> 1, o = bx & 1 ? pw[a] : -pw[a]; const M128 bf = bx & 1 ? shl(bc, pw[a]) : shr(bc, pw[a]), rest = C & ~(bc | bf);
        const M128 B = rest & digit[a][bx & 1 ? 2 : 0], A = rest & ~B; int crit = 0;
        if (A.any()) crit += elements(A, code, seq, len);
        for (int q = 1; q <= d; ++q) emit(bc & dmask[q], [&](int c) { code[c] = (int8_t)(1 + bx); code[c + o] = (int8_t)(1 + (bx ^ 1)); seq[len++] = (uint8_t)c; seq[len++] = (uint8_t)(c + o); });
        if (B.any()) crit += elements(B, code, seq, len);
        return crit;
    }

    // exact: can L be removed from the top with at most `budget` critical cells? fills mate on success
    bool exact(const M128& A, int budget, std::vector<int>& mate, long long cap) const {
        M128 full; for (int i = 0; i < n; ++i) if (!A.test(i)) full.set(i);
        struct H { size_t operator()(const std::pair<M128, int>& k) const { return std::hash<uint64_t>()(k.first.lo * 0x9E3779B97F4A7C15ULL ^ k.first.hi ^ ((uint64_t)k.second << 56)); } };
        struct E { bool operator()(const std::pair<M128, int>& a, const std::pair<M128, int>& b) const { return a.first == b.first && a.second == b.second; } };
        std::unordered_set<std::pair<M128, int>, H, E> dead;
        long long states = 0;
        std::vector<std::pair<int, int>> moves;            // (f, c) pair or (-1, c) critical
        std::function<bool(M128, int)> go = [&](M128 live, int b) -> bool {
            if (!live.any()) return true;
            if (dead.count({live, b})) return false;
            if (++states > cap) return false;
            std::vector<int> mx;
            for (int c = 0; c < n; ++c) {
                if (!live.test(c)) continue;
                bool m = true; for (int j : cofaces[c]) if (live.test(j)) { m = false; break; }
                if (m) mx.push_back(c);
            }
            for (int c : mx)
                for (int f : faces[c]) {
                    if (!live.test(f)) continue;
                    int k = 0; for (int j : cofaces[f]) k += live.test(j);
                    if (k != 1) continue;
                    M128 nl = live; nl.clr(c); nl.clr(f);
                    moves.push_back({f, c});
                    if (go(nl, b)) return true;
                    moves.pop_back();
                }
            if (b > 0)
                for (int c : mx) {
                    M128 nl = live; nl.clr(c);
                    moves.push_back({-1, c});
                    if (go(nl, b - 1)) return true;
                    moves.pop_back();
                }
            if (states <= cap) dead.insert({live, b});
            return false;
        };
        if (!go(full, budget)) return false;
        mate.assign(n, -2);
        for (int i = 0; i < n; ++i) if (!A.test(i)) mate[i] = -1;
        for (auto& m : moves) if (m.first >= 0) { mate[m.first] = m.second; mate[m.second] = m.first; }
        return true;
    }

    // reverse topological positions of the modified Hasse diagram on L (matched f -> c, otherwise c -> f);
    // false if it has a cycle
    bool order(const M128& A, const std::vector<int>& mate, std::vector<int>& ord) const {
        // successors of u: its matched coface, and its faces in L other than a face it is matched with
        int indeg[128] = {0}, q[128]; int nl = 0, qn = 0;
        for (int c = 0; c < n; ++c) {
            if (A.test(c)) continue;
            ++nl;
            for (int f : faces[c]) { if (A.test(f)) continue; if (mate[f] == c) ++indeg[c]; else ++indeg[f]; }
        }
        for (int i = 0; i < n; ++i) if (!A.test(i) && indeg[i] == 0) q[qn++] = i;
        ord.assign(n, -1); int t = 0;
        for (int h = 0; h < qn; ++h) {
            int u = q[h]; ord[u] = t++;
            if (mate[u] >= 0) for (int c : cofaces[u]) if (c == mate[u] && --indeg[c] == 0) q[qn++] = c;
            for (int f : faces[u]) if (!A.test(f) && mate[f] != u && --indeg[f] == 0) q[qn++] = f;
        }
        if (t != nl) return false;
        for (int i = 0; i < n; ++i) if (ord[i] >= 0) ord[i] = nl - 1 - ord[i];
        return true;
    }

    // the block matching for the pattern A, appended to pool. A removal from the top lists every matched
    // face just before its coface and every other incidence coface first, so its sequence is a topological
    // order of the modified Hasse diagram. The greedy count is optimal when it equals |chi(L)|, a lower
    // bound for sum rank H_*(cl tau, A); otherwise the rank decides and, if needed, an exact search.
    Pattern solve(const M128& A, std::vector<PCell>& pool) {
        Pattern P;
        {   // most patterns: one pass by elements, optimal when no two critical cells have consecutive dimensions
            int8_t code[128]; uint8_t sq0[128]; int len = 0; const M128 L = all & ~A; const int nc = elements(L, code, sq0, len);
            unsigned dm = 0; if (nc > 1) for (int t = 0; t < len; ++t) if (code[sq0[t]] == 0) dm |= 1u << dim[sq0[t]];
            if (!(dm & (dm >> 1))) {
                P.critical = P.minimum = (uint8_t)nc; P.start = (uint32_t)pool.size(); P.len = (uint16_t)len; pool.resize(P.start + len); PCell* q = pool.data() + P.start;
                for (int t = 0; t < len; ++t) q[t] = {sq0[t], (uint8_t)code[sq0[t]], (uint8_t)t};
                return P;
            }
            ++second;
        }
        std::vector<int>& mate = m1; std::vector<int>& ord = ordv;
        std::vector<int>& seq = sq;
        int chi = 0, crit = greedy_top(A, mate, seq, chi);
        int nl = (int)seq.size();
        ord.assign(n, -1);
        for (int t = 0; t < nl; ++t) ord[seq[t]] = nl - 1 - t;
        // optimal without computing ranks: the count is |chi|, or no two critical cells have consecutive dimensions
        // (then the Morse differential vanishes)
        unsigned dims = 0; for (int i = 0; i < n; ++i) if (mate[i] == -1) dims |= 1u << dim[i];
        int mn = crit == std::abs(chi) || !(dims & (dims >> 1)) ? crit : minimum(A);
        P.minimum = (uint8_t)mn;
        if (crit > mn) {
            int c2 = greedy(A, true, m2);
            if (c2 < crit && order(A, m2, sq2)) { crit = c2; mate.swap(m2); ord.swap(sq2); }
        }
        if (crit > mn) {
            ++exact_calls;
            for (int bgt = mn; bgt < crit; ++bgt) if (exact(A, bgt, m2, 200000)) { crit = bgt; mate.swap(m2); if (!order(A, mate, ord)) throw std::runtime_error("cubical morse: cyclic block matching"); break; }
        }
        if (crit > mn) ++imperfect;
        P.critical = (uint8_t)crit; P.start = (uint32_t)pool.size();
        for (int i = 0; i < n; ++i) {
            if (A.test(i)) continue;
            PCell c; c.loc = (uint8_t)i; c.ord = (uint8_t)ord[i]; c.code = 0;
            if (mate[i] >= 0)
                for (int a = 0; a < d; ++a) { int df = off[mate[i] * d + a] - off[i * d + a]; if (df) c.code = (uint8_t)(1 + 2 * a + (df > 0)); }
            pool.push_back(c);
        }
        P.len = (uint16_t)(pool.size() - P.start);
        return P;
    }
};

// open-addressing map from a 128-bit block mask to a pattern index
class PatternCache {
public:
    std::vector<M128> keys; std::vector<int32_t> vals; size_t mask = 0, used = 0;
    PatternCache() { rehash(1 << 12); }
    static uint64_t h(const M128& k) { uint64_t x = k.lo * 0x9E3779B97F4A7C15ULL ^ (k.hi + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL; return x ^ (x >> 29); }
    int32_t* find_or_slot(const M128& k) {
        size_t i = h(k) & mask;
        while (vals[i] >= 0) { if (keys[i] == k) return &vals[i]; i = (i + 1) & mask; }
        return &vals[i];
    }
    int32_t get(const M128& k) const {
        size_t i = h(k) & mask;
        while (vals[i] >= 0) { if (keys[i] == k) return vals[i]; i = (i + 1) & mask; }
        return -1;
    }
    void put(const M128& k, int32_t v) {
        if (2 * (used + 1) > keys.size()) rehash(keys.size() * 2);
        size_t i = h(k) & mask;
        while (vals[i] >= 0) i = (i + 1) & mask;
        keys[i] = k; vals[i] = v; ++used;
    }
    void rehash(size_t sz) {
        std::vector<M128> ok; std::vector<int32_t> ov; ok.swap(keys); ov.swap(vals);
        keys.assign(sz, M128()); vals.assign(sz, -1); mask = sz - 1; used = 0;
        for (size_t i = 0; i < ok.size(); ++i) if (ov[i] >= 0) put(ok[i], ov[i]);
    }
};

} // namespace cubdmt

// a small fork-join helper: f(chunk, thread) for every chunk, on up to `threads` threads; exceptions are passed on
template <class F>
void parallel_chunks(size_t chunks, int threads, F&& f) {
    int nt = (int)std::min<size_t>(chunks, (size_t)std::max(1, threads));
    if (nt <= 1) { for (size_t c = 0; c < chunks; ++c) f(c, 0); return; }
    std::atomic<size_t> next{0}; std::exception_ptr err; std::mutex mu;
    auto work = [&](int t) {
        try { for (size_t c; (c = next.fetch_add(1)) < chunks;) f(c, t); }
        catch (...) { std::lock_guard<std::mutex> g(mu); if (!err) err = std::current_exception(); next = chunks; }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < nt; ++t) pool.emplace_back(work, t);
    work(0); for (auto& th : pool) th.join();
    if (err) std::rethrow_exception(err);
}

// Storage. Nothing is stored per cell. The voxels (top cubes) live in a grid padded by one absent voxel on every
// side; each holds its place in the total order (value, position) and the number of its block pattern. A cell is
// (b, e): e has bit i set when the cell is flat along axis i, and then it lies between the voxels b and b + mt[i];
// so the voxels containing it are b + (sum of mt[i], i in S) for S inside e, and its dimension is d - |e|. Its
// block is the earliest of those voxels, and the block's pattern gives its mate and its order inside the block.
// The integer name of a cell is b << d | e.
class CubicalMorse {
public:
    typedef std::vector<uint32_t> Clear;     // critical indices (in the next degree) of the pivots
    bool keep_zero_length = false;
    static constexpr int32_t ABSENT = 0x7FFFFFFF;

    // whether this engine handles the grid (dimension 2..4, no periodic axes, cell names in 32 bits)
    static bool supports(const CubicalGrid& g) {
        int d = (int)g.ext.size();
        if (d < 2 || d > 4) return false;
        for (size_t i = 0; i < g.periodic.size(); ++i) if (g.periodic[i]) return false;
        long double cells = 1; for (int64_t e : g.ext) cells *= 2.0L * ((long double)e + 2);
        return cells < 4294967296.0L;
    }

    CubicalMorse(const CubicalGrid& g, int maxdim, int threads = 0) {
        d = (int)g.ext.size();
        if (!supports(g)) throw std::runtime_error("cubical morse: unsupported grid");
        dmax = std::min(maxdim < 0 ? d : maxdim, d);
        nthreads = threads > 0 ? threads : (int)std::max(1u, std::thread::hardware_concurrency());
        nt = 1; np = 1;
        for (int i = 0; i < d; ++i) { ntx[i] = g.ext[i]; mt[i] = np; np *= ntx[i] + 2; nt *= (size_t)ntx[i]; }
        if (nt < 20000 && !thread_test()) nthreads = 1;            // not worth starting threads
        full = (1 << d) - 1;
        for (int S = 0; S <= full; ++S) { shift[S] = 0; for (int i = 0; i < d; ++i) if (S >> i & 1) shift[S] += mt[i]; }
        auto T0 = std::chrono::steady_clock::now(); dbg = getenv("PERSEUS_DEBUG") != nullptr;
        auto lapt = [&](const char* w) { if (!dbg) return; auto t = std::chrono::steady_clock::now(); fprintf(stderr, "    [morse %s %.3f s]\n", w, std::chrono::duration<double>(t - T0).count()); T0 = t; };
        cubdmt::LocalCube lc(d); tables(lc);
        order_voxels(g);
        lapt("voxel order");
        gradient(lc);
        lapt("gradient");
        h0_ends(); if (dmax >= d - 2) top_ends();
        prune();
        lapt("H0 and dual paths");
        morse_columns();
        lapt("Morse complex");
    }

    int maxdim() const { return dmax; }
    size_t critical(int k) const { return k >= 0 && k <= d ? crit[k].size() : 0; }
    size_t count(int k) const { return k >= 0 && k <= d ? cnt_[k] : 0; }
    size_t patterns() const { return pats.size(); }
    long long imperfect_blocks() const { return imperfect_blocks_; }
    // --- test hooks -------------------------------------------------------------------------------------
    static bool& thread_test() { static bool on = false; return on; }     // use the threads asked for on small grids too
    bool same_complex(const CubicalMorse& o) const {
        bool ok = crit == o.crit && ckey == o.ckey && cval == o.cval && ends0 == o.ends0 && endsd == o.endsd && cnt_ == o.cnt_ && cols.size() == o.cols.size();
        for (size_t k = 0; ok && k < cols.size(); ++k) ok = cols[k].start == o.cols[k].start && cols[k].row == o.cols[k].row && cols[k].coef == o.cols[k].coef && cols[k].apparent == o.cols[k].apparent && cols[k].hbits == o.cols[k].hbits;
        return ok;
    }
    // nonzero entries of delta_M^(k+1) delta_M^(k) over Z, over all pairs of stored degrees, on full columns recomputed
    // here (the stored ones leave out what prune() and the apparent pairs settle; check_columns compares those)
    long long check_dd() const {
        long long bad = 0; Flow F;
        for (int k = 1; k + 1 < (int)cols.size(); ++k) {
            if (cols[k].start.empty() || cols[k + 1].start.empty()) continue;
            std::vector<std::vector<std::pair<uint32_t, int64_t>>> D[2];
            for (int h = 0; h < 2; ++h) {
                const_cast<CubicalMorse*>(this)->path_tables(k + h); D[h].resize(crit[k + h].size());
                for (size_t j = 0; j < crit[k + h].size(); ++j) { flow(crit[k + h][j], F); for (auto& x : F.out) D[h][j].push_back({first[x.first >> 8] + (uint32_t)(x.first & 0xFF), x.second}); }
            }
            for (auto& col : D[0]) {
                std::unordered_map<uint32_t, int64_t> acc; for (auto& e : col) for (auto& f : D[1][e.first]) acc[f.first] += e.second * f.second;
                for (auto& kv : acc) if (kv.second) ++bad;
            }
        }
        return bad;
    }
    // coboundary entries pointing to critical cells that are not later in the filtration order
    long long check_order() const {
        long long bad = 0;
        for (int k = 1; k < (int)cols.size(); ++k) {
            const MCols& M = cols[k]; if (M.start.empty()) continue;
            for (size_t j = 0; j + 1 < M.start.size(); ++j)
                for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) if (!(ckey[k + 1][M.row[q]] > ckey[k][j])) ++bad;
        }
        return bad;
    }
    // Hadamard bounds that are not the sum of the largest column norms, min(columns, rows) of them (they back --mode fast)
    long long check_bounds() const {
        long long bad = 0;
        for (int k = 1; k < (int)cols.size(); ++k) {
            const MCols& M = cols[k]; if (M.start.empty()) continue;
            std::vector<double> v; for (size_t j = 0; j + 1 < M.start.size(); ++j) { double n = 0; for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) n += (double)M.coef[q] * (double)M.coef[q]; v.push_back(n > 0 ? 0.5 * std::log2(n) : 0); }
            std::sort(v.rbegin(), v.rend()); double h = 0; for (size_t i = 0; i < std::min(v.size(), crit[k + 1].size()); ++i) h += v[i];
            bad += M.hbits < h - 1e-6 * (1 + h);           // rows deleted after the norms were taken can only make the bound larger
        }
        return bad;
    }
    // stored columns that differ from a recomputation by memoised recursion over V-paths (on cells handled by
    // coordinates, not by the tables above); apparent-pair flags that are wrong
    long long check_columns() const {
        long long bad = 0;
        for (int k = 1; k < (int)cols.size(); ++k) {
            const MCols& M = cols[k];
            if (M.start.empty()) continue;
            std::unordered_map<uint32_t, int32_t> index; for (size_t i = 0; i < crit[k + 1].size(); ++i) index[crit[k + 1][i]] = (int32_t)i;
            std::unordered_map<uint32_t, std::map<uint32_t, int64_t>> memo;
            std::function<const std::map<uint32_t, int64_t>&(uint32_t)> R = [&](uint32_t u) -> const std::map<uint32_t, int64_t>& {
                auto it = memo.find(u); if (it != memo.end()) return it->second;
                std::map<uint32_t, int64_t> out;
                const Info iu = info(u); const uint32_t skip = iu.code ? mate(iu) : 0xFFFFFFFFu;
                for (int i = 0; i < d; ++i) {
                    if (!(u >> i & 1)) continue;
                    for (int s2 = 0; s2 < 2; ++s2) {
                        const uint32_t rho = (u ^ (1u << i)) + (s2 ? (uint32_t)mt[i] << d : 0u);
                        const Info ir = info(rho);
                        if (ir.t < 0 || rho == skip) continue;
                        const int64_t inc = incidence(u, i, s2);
                        if (ir.code == 0) { out[rho] += inc; continue; }
                        const uint32_t f = mate(ir);
                        if (__builtin_popcount(f & full) < __builtin_popcount(rho & full)) continue;    // matched upwards
                        const int ax = (ir.code - 1) >> 1;
                        const int64_t incf = incidence(f, ax, !((ir.code - 1) & 1));     // rho lies on the other side of its face f
                        for (auto& kv : R(f)) out[kv.first] += -inc * incf * kv.second;
                    }
                }
                return memo[u] = out;
            };
            std::vector<int32_t> yf(crit[k + 1].size(), -1);
            for (size_t j = 0; j + 1 < M.start.size(); ++j) {
                std::map<int32_t, int64_t> want, got;
                if (!col_skip(k, j)) for (auto& kv : R(crit[k][j])) if (kv.second && !row_dead(k + 1, index.at(kv.first))) want[index.at(kv.first)] = kv.second;
                for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) { got[M.row[q]] = M.coef[q]; yf[M.row[q]] = (int32_t)j; }
                if (want != got) ++bad;
            }
            for (size_t j = 0; j + 1 < M.start.size(); ++j) {
                bool app = M.start[j + 1] > M.start[j] && (M.coef[M.start[j]] == 1 || M.coef[M.start[j]] == -1) && yf[M.row[M.start[j]]] == (int32_t)j;
                if (app != (bool)M.apparent[j]) ++bad;
            }
        }
        return bad;
    }

    // Rings the parallel reduction takes: one lane, and no state but Q64's overflow flag.
    template <class R> struct Lockfree { static constexpr bool ok = R::lanes == 1 && (std::is_same<R, GF2>::value || std::is_same<R, Q64>::value || std::is_same<R, Mont<uint32_t, 1>>::value || std::is_same<R, Mont<uint64_t, 1>>::value); };
    template <class R> static auto overflowed(const R& r, int) -> decltype(bool(r.overflow)) { return r.overflow; }
    template <class R> static bool overflowed(const R&, long) { return false; }
    template <class R> static auto set_overflow(const R& r, int) -> decltype(void(r.overflow = true)) { r.overflow = true; }
    template <class R> static void set_overflow(const R&, long) {}

    // Lock-free reduction (Morozov, Nigmetov, Towards lockfree persistent homology, SPAA 2020) of the columns of degree k
    // that are neither cleared nor apparent. Columns are only ever changed by adding columns that come before them in
    // the reduction order (larger index), so the result is a reduction R = D V with V unitriangular, as in the serial
    // code: the pairs and the pivot values are the same. pivot[r] points to an immutable reduced column whose first row is r;
    // a column that comes before its owner takes the row over and goes on reducing the previous owner.
    // piv(r, j, value) is called for every pair found here, zero(j) for every column that vanishes, on one thread.
    template <class R, class P, class Z>
    long long reduce_lockfree(const R& ring, int k, const std::vector<char>& clr, P&& piv, Z&& zero) const {
        typedef typename R::T T; struct Ent { int32_t row; T c; };
        const MCols& M = cols[k]; const size_t nk = crit[k].size(), nk1 = crit[k + 1].size();
        struct Ref { int32_t j; uint32_t len; const Ent* p; T inv; };      // p == nullptr: the column as stored in M
        std::vector<std::atomic<const Ref*>> pivot(nk1);
        std::vector<Ref> app; std::vector<int32_t> todo; { size_t na = 0; for (size_t j = 0; j < nk; ++j) na += M.apparent[j] && !clr[j]; app.reserve(na); }
        for (auto& x : pivot) x.store(nullptr, std::memory_order_relaxed);
        auto conv = [](const R& rg, int64_t c) { return c == 1 ? rg.one() : c == -1 ? rg.neg(rg.one()) : rg.from_int(c); };
        for (size_t jj = nk; jj-- > 0;) {
            if (clr[jj]) continue;
            if (!M.apparent[jj]) { todo.push_back((int32_t)jj); continue; }
            app.push_back({(int32_t)jj, 0, nullptr, conv(ring, M.coef[M.start[jj]])}); pivot[M.row[M.start[jj]]].store(&app.back(), std::memory_order_relaxed);
        }
        struct alignas(128) Worker { std::deque<Ref> refs; std::vector<std::unique_ptr<Ent[]>> blocks; size_t used = 0, cap = 0; std::vector<int32_t> zeros; long long adds = 0; };
        std::vector<Worker> W((size_t)nthreads); std::atomic<bool> stop{false};
        const size_t LONG = long_column_threshold(), step = 64;
        parallel_chunks((todo.size() + step - 1) / step, nthreads, [&](size_t ch, int th) {
            Worker& me = W[th]; const R rg = ring;                    // Q64 keeps its overflow flag in the ring
            std::vector<Ent> w, tmp, cob; BitCol<R> tc; bool tc_ready = false;
            auto column = [&](int32_t j, std::vector<Ent>& o) { o.clear(); for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) { T c = conv(rg, M.coef[q]); if (!rg.is_zero(c)) o.push_back({M.row[q], c}); } };
            auto publish = [&](int32_t j, bool changed, const T& lead) -> const Ref* {
                Ref r{j, 0, nullptr, rg.inv(lead)};
                if (changed) {
                    if (me.cap - me.used < w.size()) { me.cap = std::max<size_t>(w.size(), 1 << 16); me.blocks.emplace_back(new Ent[me.cap]); me.used = 0; }
                    Ent* p = me.blocks.back().get() + me.used; std::copy(w.begin(), w.end(), p); me.used += w.size(); r.p = p; r.len = (uint32_t)w.size();
                }
                me.refs.push_back(r); return &me.refs.back();
            };
            for (size_t i = ch * step; i < std::min(todo.size(), (ch + 1) * step) && !stop; ++i) {
                int32_t j = todo[i]; column(j, w); bool changed = false;
                while (!w.empty()) {
                    const int32_t r = w[0].row; const Ref* p = pivot[r].load(std::memory_order_acquire);
                    if (!p || p->j < j) {                             // free, or held by a column that comes after j
                        const Ref* mine = publish(j, changed, w[0].c);
                        if (!pivot[r].compare_exchange_strong(p, mine, std::memory_order_acq_rel, std::memory_order_acquire)) continue;
                        if (!p) break;
                        j = p->j; if (p->p) { w.assign(p->p, p->p + p->len); changed = true; } else { column(j, w); changed = false; }
                        continue;
                    }
                    // add columns until the first row is free or held by a later column; long columns in a bit tree
                    bool tree = false; Ent low = w[0];
                    while (true) {
                        const Ent* c = p->p; size_t n = p->len; if (!c) { column(p->j, cob); c = cob.data(); n = cob.size(); }
                        const T f = rg.neg(rg.mul(low.c, p->inv)); ++me.adds;
                        if (!tree && w.size() > LONG) { tree = true; if (!tc_ready) { tc.init(nk1); tc_ready = true; } for (const Ent& e : w) tc.add(rg, (uint32_t)e.row, e.c); }
                        if (tree) {
                            tc.erase((uint32_t)low.row);
                            for (size_t q = 1; q < n; ++q) { T x = rg.mul(f, c[q].c); if (!rg.is_zero(x)) tc.add(rg, (uint32_t)c[q].row, x); }
                            if (tc.empty()) { w.clear(); break; }
                            const uint32_t r0 = tc.min_row(); low = {(int32_t)r0, tc.coef(rg, r0)};
                        } else {
                            tmp.clear(); size_t a = 1, q = 1;
                            while (a < w.size() && q < n) {
                                if (w[a].row < c[q].row) tmp.push_back(w[a++]);
                                else if (c[q].row < w[a].row) { T x = rg.mul(f, c[q].c); if (!rg.is_zero(x)) tmp.push_back({c[q].row, x}); ++q; }
                                else { T x = rg.add(w[a].c, rg.mul(f, c[q].c)); if (!rg.is_zero(x)) tmp.push_back({w[a].row, x}); ++a; ++q; }
                            }
                            for (; a < w.size(); ++a) tmp.push_back(w[a]);
                            for (; q < n; ++q) { T x = rg.mul(f, c[q].c); if (!rg.is_zero(x)) tmp.push_back({c[q].row, x}); }
                            w.swap(tmp); if (w.empty()) break; low = w[0];
                        }
                        p = pivot[low.row].load(std::memory_order_acquire);
                        if (!p || p->j < j) break;
                    }
                    changed = true;
                    if (tree && !tc.empty()) { w.clear(); tc.drain(rg, [&](uint32_t r0, T c0) { w.push_back({(int32_t)r0, c0}); }); }
                }
                if (overflowed(rg, 0)) { stop = true; break; }
                if (w.empty()) me.zeros.push_back(j);
            }
        });
        if (stop) { set_overflow(ring, 0); return 0; }
        for (size_t r = 0; r < nk1; ++r) if (const Ref* p = pivot[r].load(std::memory_order_acquire)) piv((int32_t)r, p->j, p->p ? p->p[0].c : first_nonzero(ring, M, p->j));
        long long adds = 0; for (auto& x : W) { adds += x.adds; for (int32_t j : x.zeros) zero(j); }
        return adds;
    }
    template <class R, class Cols> static typename R::T first_nonzero(const R& ring, const Cols& M, int32_t j) {
        for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) { auto c = ring.from_int(M.coef[q]); if (!ring.is_zero(c)) return c; }
        return ring.zero();
    }

    template <class R>
    BRun<Clear> run(const R& ring, int kmin, int kmax, const Clear* cleared_in) const { return run(ring, kmin, kmax, cleared_in, keep_zero_length); }

    template <class R>
    BRun<Clear> run(const R& ring, int kmin, int kmax, const Clear* cleared_in, bool keep) const {
        typedef typename R::T T;
        kmax = std::min(kmax, dmax);
        if (keep && kmin > 0) {
            // zero-length bars of degree k are counted from degree k-1: run from degree 0, report from kmin
            BRun<Clear> full = run(ring, 0, kmax, nullptr, true);
            BRun<Clear> out; out.kmin = kmin; out.moduli = full.moduli; out.unlucky = full.unlucky;
            out.bars.assign(full.bars.size(), {}); out.clear_out = full.clear_out;
            for (size_t k = kmin; k < full.bars.size(); ++k) out.bars[k] = full.bars[k];
            for (auto& pv : full.nonunit) if (pv.k >= kmin) out.nonunit.push_back(pv);
            out.additions = full.additions; out.columns = full.columns; out.hbits = full.hbits; out.pairs = full.pairs;
            return out;
        }
        struct Ent { int32_t row; T c; };
        BRun<Clear> out; out.kmin = kmin;
        int nd = std::max(0, kmax + 1);
        out.bars.assign(nd, {}); out.clear_out.assign(nd, {});
        for (int l = 0; l < R::lanes; ++l) out.moduli.push_back(ring.modulus(l));
        const T ONE = ring.one(), MONE = ring.neg(ring.one());
        const double INF = std::numeric_limits<double>::infinity();
        std::vector<char> clr;                             // cleared critical cells of the current degree
        auto set_cleared = [&](int k, const Clear& cl) {         // clearing data: critical indices in degree k
            clr.assign(crit[k].size(), 0);
            for (uint32_t i : cl) clr[i] = 1;
        };
        Clear cleared; if (cleared_in) cleared = *cleared_in;
        for (int k = kmin; k <= kmax; ++k) {
            set_cleared(k, cleared);
            Clear next;
            bool top = (k == dmax);
            const std::vector<uint32_t>& C = crit[k];
            const std::vector<double>& CV = cval[k];
            if (k == d) {
                for (size_t i = 0; i < C.size(); ++i) { if (clr[i]) continue; ++out.columns; out.bars[k].push_back({CV[i], INF}); }
            } else if (k == 0) {
                // elder rule on critical vertices (index = filtration order: the representative is the oldest)
                size_t nv = C.size();
                std::vector<int32_t> par(nv); for (size_t i = 0; i < nv; ++i) par[i] = (int32_t)i;
                auto find = [&](int32_t x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
                const std::vector<uint32_t>& E = crit[1]; const std::vector<double>& EV = cval[1];
                for (size_t e = 0; e < E.size(); ++e) {
                    int32_t a = find(ends0[e].first), b = find(ends0[e].second);
                    if (a == b) continue;
                    int32_t young = std::max(a, b), old = std::min(a, b);
                    par[young] = old;
                    double bv = CV[young], dv = EV[e];
                    if (dv > bv) out.bars[0].push_back({bv, dv});
                    if (!top) next.push_back((uint32_t)e);
                    ++out.columns;
                }
                for (size_t i = 0; i < nv; ++i) if (find((int32_t)i) == (int32_t)i) out.bars[0].push_back({CV[i], INF});
            } else if (k == d - 1) {
                // dual union-find on critical top cells plus the virtual node V (index ntop, youngest of all)
                const std::vector<uint32_t>& Tc = crit[d]; const std::vector<double>& TV = cval[d];
                int32_t V = (int32_t)Tc.size();
                std::vector<int32_t> par(Tc.size() + 1); for (size_t i = 0; i < par.size(); ++i) par[i] = (int32_t)i;
                auto find = [&](int32_t x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
                for (size_t jj = C.size(); jj-- > 0;) {
                    if (clr[jj]) continue;
                    ++out.columns;
                    double bj = CV[jj];
                    int32_t ea = endsd[jj].first, eb = endsd[jj].second;
                    if (ea < 0) ea = V;
                    if (eb < 0) eb = V;
                    int32_t ra = find(ea), rb = find(eb);
                    if (ra == rb) { out.bars[k].push_back({bj, INF}); continue; }
                    int32_t lo2 = std::min(ra, rb), hi2 = std::max(ra, rb);   // representatives are the youngest
                    par[lo2] = hi2;
                    double dv = TV[lo2];
                    if (dv > bj) out.bars[k].push_back({bj, dv});
                    if (!top) next.push_back((uint32_t)lo2);
                }
            } else {
                // cohomology with clearing on the explicit Morse coboundary; apparent pairs need no column
                const MCols& M = cols[k];
                const std::vector<double>& CnV = cval[k + 1];
                size_t nk = C.size(), nk1 = CnV.size();
                out.note_bound(k, M.hbits, (double)std::min(nk, nk1));
                size_t work = 0; for (size_t j = 0; j < nk; ++j) work += !clr[j] && !M.apparent[j];
                struct Busy { std::atomic<int>& n; const int before; explicit Busy(std::atomic<int>& x) : n(x), before(x.fetch_add(1)) {} ~Busy() { --n; } } busy(*running);
                // several threads: not worth it for small matrices, nor when certify() already runs one prime per thread
                if constexpr (Lockfree<R>::ok) if (nthreads > 1 && busy.before == 0 && (work > 4096 || thread_test())) {
                    std::vector<std::pair<int32_t, Pivot>> nu; auto dbg_t1 = std::chrono::steady_clock::now();
                    for (size_t j = 0; j < nk; ++j) out.columns += !clr[j];
                    out.additions += reduce_lockfree(ring, k, clr, [&](int32_t r, int32_t j, const T& c) {
                        const double bj = CV[j], dv = CnV[r];
                        if (dv > bj) out.bars[k].push_back({bj, dv});
                        if (!top) next.push_back((uint32_t)r);
                        if (!ring.is_pm1(c)) { Pivot pv; pv.k = k; pv.key = (uint64_t)j; pv.birth = bj; pv.death = dv; ring.store(c, pv); nu.push_back({j, std::move(pv)}); }
                    }, [&](int32_t j) { out.bars[k].push_back({CV[j], INF}); });
                    std::sort(nu.begin(), nu.end(), [](const std::pair<int32_t, Pivot>& a, const std::pair<int32_t, Pivot>& b) { return a.first > b.first; });
                    for (auto& x : nu) out.nonunit.push_back(std::move(x.second));
                    if (dbg) fprintf(stderr, "    [morse reduction degree %d: %.3f s, %zu columns to reduce, %d threads]\n", k, std::chrono::duration<double>(std::chrono::steady_clock::now() - dbg_t1).count(), work, nthreads);
                    std::sort(out.bars[k].begin(), out.bars[k].end()); out.clear_out[k] = next; cleared.swap(next); continue;
                }
                std::vector<int32_t> piv_col(nk1, -1);
                std::vector<T> piv_inv(nk1);
                std::vector<Ent> arena; std::vector<uint64_t> at_(nk, 0); std::vector<uint32_t> len_(nk, 0);   // reduced columns that changed
                auto conv = [&](int64_t c) { return c == 1 ? ONE : c == -1 ? MONE : ring.from_int(c); };
                auto column = [&](int32_t j, std::vector<Ent>& o) {
                    o.clear();
                    for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) {       // path sums vanish mod p when p divides them
                        T c = conv(M.coef[q]);
                        if (!ring.is_zero(c)) o.push_back({M.row[q], c});
                    }
                };
                // Working columns are sorted vectors merged with each added column; a column longer than
                // LONG moves into a bit tree (bitcol.hpp), where duplicate rows cancel on arrival and the
                // pivot is found by descending the tree. The tree is allocated on first use in a degree.
                std::vector<Ent> w, tmp, cob;
                struct View { const Ent* p; size_t n; const Ent& operator[](size_t i) const { return p[i]; } size_t size() const { return n; } };
                BitCol<R> tc; bool tc_ready = false;
                const size_t LONG = long_column_threshold();
                size_t dbg_maxw = 0, dbg_stored = 0; long long dbg_app = 0, add0 = out.additions, dbg_merged = 0; auto dbg_t0 = std::chrono::steady_clock::now();
                for (size_t jj = nk; jj-- > 0;) {
                    int32_t j = (int32_t)jj;
                    if (clr[j]) continue;
                    ++out.columns;
                    double bj = CV[j];
                    if (M.apparent[j]) {
                        ++dbg_app;
                        int32_t r = M.row[M.start[j]];
                        piv_col[r] = j; piv_inv[r] = conv(M.coef[M.start[j]]);     // +-1 is its own inverse
                        double dv = CnV[r];
                        if (dv > bj) out.bars[k].push_back({bj, dv});
                        if (!top) next.push_back((uint32_t)r);
                        continue;
                    }
                    column(j, w);
                    bool ch = false, found = false, treemode = false; Ent piv{0, ring.zero()};
                    while (true) {
                        found = false;
                        if (!treemode) { if (!w.empty()) { piv = w[0]; found = true; } }
                        else if (!tc.empty()) { uint32_t r0 = tc.min_row(); piv = {(int32_t)r0, tc.coef(ring, r0)}; found = true; }
                        if (!found) break;
                        int32_t i = piv_col[piv.row];
                        if (i < 0) break;
                        T f = ring.neg(ring.mul(piv.c, piv_inv[piv.row]));
                        View ci;
                        if (len_[i]) ci = {arena.data() + at_[i], len_[i]}; else { column(i, cob); ci = {cob.data(), cob.size()}; }
                        if (!treemode && w.size() > LONG) {
                            treemode = true;
                            if (!tc_ready) { tc.init(nk1); tc_ready = true; }
                            for (const Ent& e : w) tc.add(ring, (uint32_t)e.row, e.c);
                        }
                        if (treemode) {
                            tc.erase((uint32_t)piv.row);           // the pivot cancels exactly
                            for (size_t q = 1; q < ci.size(); ++q) {
                                T sc = ring.mul(f, ci[q].c);
                                if (!ring.is_zero(sc)) tc.add(ring, (uint32_t)ci[q].row, sc);
                            }
                        } else {
                            tmp.clear(); size_t a2 = 1, bq = 1, be = ci.size();
                            while (a2 < w.size() && bq < be) {
                                if (w[a2].row < ci[bq].row) tmp.push_back(w[a2++]);
                                else if (ci[bq].row < w[a2].row) { T sc = ring.mul(f, ci[bq].c); if (!ring.is_zero(sc)) tmp.push_back({ci[bq].row, sc}); ++bq; }
                                else { T sc = ring.add(w[a2].c, ring.mul(f, ci[bq].c)); if (!ring.is_zero(sc)) tmp.push_back({w[a2].row, sc}); ++a2; ++bq; }
                            }
                            for (; a2 < w.size(); ++a2) tmp.push_back(w[a2]);
                            for (; bq < be; ++bq) { T sc = ring.mul(f, ci[bq].c); if (!ring.is_zero(sc)) tmp.push_back({ci[bq].row, sc}); }
                            w.swap(tmp);
                        }
                        ch = true; ++out.additions; dbg_merged += (long long)ci.size(); dbg_maxw = std::max(dbg_maxw, treemode ? tc.count : w.size());
                    }
                    if (!found) { out.bars[k].push_back({bj, INF}); continue; }
                    T pc = piv.c; int32_t r = piv.row;
                    if (ring.partly_zero(pc)) out.unlucky = true;
                    piv_col[r] = j; piv_inv[r] = ring.inv(pc);
                    double dv = CnV[r];
                    if (dv > bj) out.bars[k].push_back({bj, dv});
                    if (!top) next.push_back((uint32_t)r);
                    if (!ring.is_pm1(pc)) { Pivot pv; pv.k = k; pv.key = (uint64_t)j; pv.birth = bj; pv.death = dv; ring.store(pc, pv); out.nonunit.push_back(std::move(pv)); }
                    if (ch && !treemode) { at_[j] = arena.size(); len_[j] = (uint32_t)w.size(); arena.insert(arena.end(), w.begin(), w.end()); dbg_stored += w.size(); }
                    else if (ch) {                                // the tree still holds the pivot, its smallest row
                        at_[j] = arena.size();
                        tc.drain(ring, [&](uint32_t r0, T c0) { arena.push_back({(int32_t)r0, c0}); });
                        len_[j] = (uint32_t)(arena.size() - at_[j]); dbg_stored += len_[j];
                    }
                }
                if (dbg) fprintf(stderr, "    [morse reduction degree %d: %.3f s, %lld columns (%lld apparent), %lld additions, %lld merged entries, longest working column %zu, %zu stored entries]\n",
                                 k, std::chrono::duration<double>(std::chrono::steady_clock::now() - dbg_t0).count(), out.columns, dbg_app, out.additions - add0, dbg_merged, dbg_maxw, dbg_stored);
            }
            std::sort(out.bars[k].begin(), out.bars[k].end());
            out.clear_out[k] = next;
            cleared.swap(next);
        }
        if (keep) add_zero_length(out, kmax);
        return out;
    }

private:
    int d = 0, dmax = 0, full = 0, nthreads = 1; bool dbg = false;
    int64_t mt[16], ntx[16], np = 0;    // strides of the padded voxel grid, extents, padded size
    size_t nt = 0;                      // voxels, absent ones included
    int64_t shift[16];                  // shift[S] = sum of mt[i] over i in S
    std::vector<int32_t> ord;           // padded voxel -> place in the order (value, position), or ABSENT
    std::vector<uint32_t> pid;          // padded voxel -> pattern
    std::vector<double> top;            // the input values, unpadded (zero-length bars need them)
    std::vector<cubdmt::Pattern> pats;
    std::vector<cubdmt::PCell> pool;    // the cells of each pattern, by local index
    std::vector<uint8_t> top_code;      // the mate code of the voxel itself, by pattern
    int nloc = 0, center = 0;
    std::vector<uint8_t> loc_of;        // [e << d | S]: local index in the voxel b + shift[S] of the cell (b, e)
    std::vector<int64_t> loc_b; std::vector<uint8_t> loc_e;    // local cell l of the voxel t is (t + loc_b[l], loc_e[l])
    int64_t p3[16];
    // What the V-paths read (flow()). For a degree k in 1..d-2 the paths run through k-cells u = (b, e), |e| = d - k, and their
    // 2 (d - k) cofaces; the coface c = 2 q + s lies on side s along the q-th flat axis of u.
    std::vector<uint64_t> vox;          // padded voxel -> order << 34 | pattern (bits 30..33 are left for the corner of u); absent: largest
    std::vector<uint32_t> first;        // [k]: voxel order -> index of the block's first critical (k+1)-cell
    std::vector<uint16_t> step;         // pattern * width + cell -> 0 (matched with a coface: the path ends), 0x8000 | rank among the
    int width = 0;                      // block's critical cells of its dimension, or mate code << 8 | order in the block
    struct Go { int32_t db; uint8_t e, back; int8_t sign; };    // the face f a (k+1)-cell is matched with: its b minus the block voxel,
                                                                // its flat axes, the number of the matched coface seen from f, -[V(f) : f]
    std::vector<Go> go;                 // [local index * 9 + mate code]
    struct Around { int64_t at[8]; uint8_t cell[6][8]; uint8_t loc[6][8]; int8_t inc[6]; };
    std::array<Around, 16> around;      // by e: voxel offsets of the corners; per coface and corner the column of step, the local index; [rho : u]
    long long imperfect_blocks_ = 0;
    std::vector<size_t> cnt_;
    std::vector<std::vector<uint32_t>> crit;                        // critical cells by dimension, filtration order
    std::vector<std::vector<uint64_t>> ckey;                        // their keys: voxel order << 8 | order in the block
    std::vector<std::vector<double>> cval;                          // their values
    std::vector<std::pair<int32_t, int32_t>> ends0, endsd;          // terminal critical cells of the two V-paths
    std::vector<uint8_t> dead_edge, dead_row;                       // see prune()
    std::vector<uint8_t> born_two;                                  // d = 4: critical 2-cells creating an apparent pair of degree 2
    std::vector<uint8_t> dead_two;                                  // d = 4: critical 2-cells killed by an apparent pair of degree 1
    struct MCols { std::vector<uint64_t> start; std::vector<int32_t> row; std::vector<int64_t> coef; std::vector<char> apparent; double hbits = 0; };
    std::vector<MCols> cols;
    std::unique_ptr<std::atomic<int>> running{new std::atomic<int>(0)};     // reductions in progress

    bool col_dead(int k, size_t j) const { return k == 1 && !dead_edge.empty() && dead_edge[j]; }
    bool row_dead(int k, size_t j) const { return (k == d - 1 && !dead_row.empty() && dead_row[j]) || (k == 2 && !born_two.empty() && born_two[j]); }
    bool col_skip(int k, size_t j) const { return col_dead(k, j) || (k == 2 && !dead_two.empty() && dead_two[j]); }

    void tables(const cubdmt::LocalCube& lc) {
        nloc = lc.n; center = lc.center;
        p3[0] = 1; for (int i = 1; i < d; ++i) p3[i] = 3 * p3[i - 1];
        loc_of.assign((size_t)1 << (2 * d), 0); loc_b.assign(nloc, 0); loc_e.assign(nloc, 0);
        for (int e = 0; e <= full; ++e) for (int S = 0; S <= full; ++S) {
            if (S & ~e) continue;
            int l = center; for (int i = 0; i < d; ++i) if (e >> i & 1) l += (int)((S >> i & 1) ? -p3[i] : p3[i]);
            loc_of[(size_t)e << d | S] = (uint8_t)l;
        }
        for (int l = 0; l < nloc; ++l) for (int i = 0; i < d; ++i) {
            int o = lc.off[l * d + i]; if (o == 0) continue;
            loc_e[l] |= (uint8_t)(1 << i); if (o < 0) loc_b[l] -= mt[i];
        }
    }
    uint16_t local(uint32_t p, int l) const {              // mate code | order << 8 of the cell l in the pattern p
        const cubdmt::PCell* c = &pool[pats[p].start]; while (c->loc != l) ++c;
        return (uint16_t)(c->code | c->ord << 8);
    }
    uint32_t name(int64_t t, int l) const { return (uint32_t)(t + loc_b[l]) << d | loc_e[l]; }
    // block voxel t (-1: the cell is absent), local index, mate code (0: critical), order in the block
    struct Info { int64_t t; int l; uint8_t code, o; };
    Info info(uint32_t c) const {
        const int64_t b = c >> d; const int e = (int)(c & full);
        int32_t best = ABSENT; int bs = 0;
        for (int S = e;; S = (S - 1) & e) { int32_t x = ord[b + shift[S]]; if (x < best) { best = x; bs = S; } if (S == 0) break; }
        if (best == ABSENT) return {-1, 0, 0, 0};
        const int64_t t = b + shift[bs]; const int l = loc_of[(size_t)e << d | bs]; const uint16_t w = local(pid[t], l);
        return {t, l, (uint8_t)w, (uint8_t)(w >> 8)};
    }
    int64_t block_of(uint32_t c) const {                   // the block voxel of a cell that is present
        const int64_t b = c >> d; const int e = (int)(c & full); int32_t best = ABSENT; int64_t t = b;
        for (int S = e;; S = (S - 1) & e) { int32_t x = ord[b + shift[S]]; if (x < best) { best = x; t = b + shift[S]; } if (S == 0) break; }
        return t;
    }
    uint32_t mate(const Info& x) const { return name(x.t, x.l + (int)(((x.code - 1) & 1) ? p3[(x.code - 1) >> 1] : -p3[(x.code - 1) >> 1])); }
    // [rho : u] for the coface rho of u on side s (0: lower) along the axis i
    int64_t incidence(uint32_t u, int i, int s) const {
        static const uint8_t odd[8] = {0, 1, 1, 0, 1, 0, 0, 1};
        const int before = i + odd[u & ((1u << i) - 1)];               // parity of the axes before i along which u extends
        return (s == 0) != (bool)(before & 1) ? 1 : -1;
    }

    // LSD radix sort of 64-bit items on the bits [lo, 64), stable, 11 bits a pass, skipping constant digits
    void radix(std::vector<uint64_t>& a, int lo) const {
        const size_t n = a.size(); if (n < 2) return;
        const int T = n < 100000 && !thread_test() ? 1 : nthreads;
        std::vector<uint64_t> b(n), orv(T, 0), andv(T, ~0ULL);
        auto range = [&](size_t c) { return std::make_pair(n * c / T, n * (c + 1) / T); };
        parallel_chunks(T, T, [&](size_t c, int) { auto r = range(c); uint64_t x = 0, y = ~0ULL; for (size_t i = r.first; i < r.second; ++i) { x |= a[i]; y &= a[i]; } orv[c] = x; andv[c] = y; });
        uint64_t vary = 0, allor = 0, alland = ~0ULL; for (int c = 0; c < T; ++c) { allor |= orv[c]; alland &= andv[c]; } vary = allor ^ alland;
        std::vector<std::array<size_t, 2048>> cnt(T);
        for (int sh = lo; sh < 64; sh += 11) {
            if (((vary >> sh) & 0x7FF) == 0) continue;
            parallel_chunks(T, T, [&](size_t c, int) { auto r = range(c); auto& h = cnt[c]; h.fill(0); for (size_t i = r.first; i < r.second; ++i) ++h[(a[i] >> sh) & 0x7FF]; });
            size_t sum = 0; for (int v = 0; v < 2048; ++v) for (int c = 0; c < T; ++c) { size_t x = cnt[c][v]; cnt[c][v] = sum; sum += x; }
            parallel_chunks(T, T, [&](size_t c, int) { auto r = range(c); auto& h = cnt[c]; for (size_t i = r.first; i < r.second; ++i) b[h[(a[i] >> sh) & 0x7FF]++] = a[i]; });
            a.swap(b);
        }
    }
    // rows of voxels along axis 0: the padded index of the first voxel of row r
    size_t rows() const { return nt / (size_t)ntx[0]; }
    int64_t row_start(size_t r) const { int64_t t = mt[0]; for (int i = 1; i < d; ++i) { t += (int64_t)(r % (size_t)ntx[i] + 1) * mt[i]; r /= (size_t)ntx[i]; } return t; }
    size_t chunks_of(size_t n) const { return nthreads == 1 ? 1 : std::min<size_t>(n, (size_t)nthreads * 8); }

    // the total order of the voxels: by value, ties by position; absent (non-finite) voxels are left out
    void order_voxels(const CubicalGrid& g) {
        const int64_t m = ntx[0]; const size_t nr = rows(), nc = chunks_of(nr);
        top.resize(nt); ord.assign(np, ABSENT); pid.assign(np, 0);
        // an order-preserving integer image of each finite double (-0 and +0 are one value)
        auto enc = [](double x) { if (x == 0) x = 0.0; uint64_t u; std::memcpy(&u, &x, 8); return (u >> 63) ? ~u : (u | (1ULL << 63)); };
        std::vector<uint64_t> lo(nc, ~0ULL), hi(nc, 0); std::vector<size_t> fin(nc + 1, 0); std::vector<uint8_t> ints(nc, 1);
        std::vector<double> dlo(nc, std::numeric_limits<double>::infinity()), dhi(nc, -std::numeric_limits<double>::infinity());
        auto span = [&](size_t c) { return std::make_pair(nr * c / nc * (size_t)m, nr * (c + 1) / nc * (size_t)m); };
        parallel_chunks(nc, nthreads, [&](size_t c, int) {
            auto r = span(c); uint64_t a = ~0ULL, b = 0; size_t f = 0; bool in = true; double da = dlo[c], db = dhi[c];
            for (size_t t = r.first; t < r.second; ++t) {
                double x = g.top[t]; top[t] = x; if (!std::isfinite(x)) continue;
                uint64_t u = enc(x); a = std::min(a, u); b = std::max(b, u); ++f; da = std::min(da, x); db = std::max(db, x);
                in = in && x == std::floor(x);
            }
            lo[c] = a; hi[c] = b; fin[c + 1] = f; ints[c] = in; dlo[c] = da; dhi[c] = db;
        });
        for (size_t c = 0; c < nc; ++c) fin[c + 1] += fin[c];
        const size_t nf = fin[nc]; if (!nf) return;
        auto place = [&](size_t t) { return row_start(t / (size_t)m) + (int64_t)(t % (size_t)m); };
        const double vlo = *std::min_element(dlo.begin(), dlo.end()), vhi = *std::max_element(dhi.begin(), dhi.end());
        if (std::all_of(ints.begin(), ints.end(), [](uint8_t x) { return x; }) && vhi - vlo < 65536.0) {   // few integer levels: count
            const size_t K = (size_t)(vhi - vlo) + 1, nk = std::min<size_t>(nc, (size_t)nthreads);
            std::vector<std::vector<size_t>> cnt(nk, std::vector<size_t>(K, 0));
            auto part = [&](size_t c) { return std::make_pair(nr * c / nk, nr * (c + 1) / nk); };
            parallel_chunks(nk, nthreads, [&](size_t c, int) { auto r = part(c); for (size_t t = r.first * m; t < r.second * m; ++t) if (std::isfinite(top[t])) ++cnt[c][(size_t)(top[t] - vlo)]; });
            size_t sum = 0; for (size_t v = 0; v < K; ++v) for (size_t c = 0; c < nk; ++c) { size_t x = cnt[c][v]; cnt[c][v] = sum; sum += x; }
            parallel_chunks(nk, nthreads, [&](size_t c, int) {
                auto r = part(c);
                for (size_t q = r.first; q < r.second; ++q) { int64_t p = row_start(q); for (int64_t x = 0; x < m; ++x) { double v = top[q * m + x]; if (std::isfinite(v)) ord[p + x] = (int32_t)cnt[c][(size_t)(v - vlo)]++; } }
            });
            return;
        }
        // sort (the leading 32 bits of the image, after subtracting the smallest one | voxel); values that agree there
        // are then put in order run by run
        const uint64_t base = *std::min_element(lo.begin(), lo.end()), range = *std::max_element(hi.begin(), hi.end()) - base;
        const int sh = range >> 32 ? 32 - __builtin_clzll(range) : 0;
        std::vector<uint64_t> a(nf);
        parallel_chunks(nc, nthreads, [&](size_t c, int) {
            auto r = span(c); size_t q = fin[c];
            for (size_t t = r.first; t < r.second; ++t) if (std::isfinite(top[t])) a[q++] = ((enc(top[t]) - base) >> sh) << 32 | (uint64_t)t;
        });
        radix(a, 32);
        const size_t nk = nf < 100000 && !thread_test() ? 1 : (size_t)nthreads;
        std::vector<size_t> cut(nk + 1); cut[0] = 0; cut[nk] = nf;
        for (size_t c = 1; c < nk; ++c) { size_t q = std::max(cut[c - 1], nf * c / nk); while (q > 0 && q < nf && (a[q] >> 32) == (a[q - 1] >> 32)) ++q; cut[c] = q; }
        parallel_chunks(nk, nthreads, [&](size_t c, int) {
            for (size_t i = cut[c]; i < cut[c + 1];) {
                size_t e = i + 1; while (e < cut[c + 1] && (a[e] >> 32) == (a[i] >> 32)) ++e;
                if (sh && e - i > 1) std::sort(a.begin() + i, a.begin() + e, [&](uint64_t x, uint64_t y) {
                    uint64_t u = enc(top[(uint32_t)x]), v = enc(top[(uint32_t)y]); return u != v ? u < v : x < y; });
                for (; i < e; ++i) ord[place((uint32_t)a[i])] = (int32_t)i;
            }
        });
    }

    // the gradient: the block pattern of every voxel, then the critical cells in filtration order
    void gradient(cubdmt::LocalCube& lc) {
        auto T0 = std::chrono::steady_clock::now();
        auto lap = [&](const char* w) { if (!dbg) return; auto t = std::chrono::steady_clock::now(); fprintf(stderr, "      [gradient: %s %.3f s]\n", w, std::chrono::duration<double>(t - T0).count()); T0 = t; };
        const int n = nloc; const int64_t m = ntx[0]; const size_t nr = rows();
        std::vector<int64_t> nb; std::vector<cubdmt::M128> nbup;
        for (int e = 0; e < n; ++e) if (e != center) { int64_t o = 0; for (int i = 0; i < d; ++i) o += lc.off[e * d + i] * mt[i]; nb.push_back(o); nbup.push_back(lc.up[e]); }
        const int nn = (int)nb.size(), nw = (nn + 31) / 32;
        // the earlier neighbours as bits; the union A of the faces shared with them, one table per byte of the word
        std::vector<cubdmt::M128> TT((size_t)nw * 4 * 256);
        for (int j = 0; j < nw * 4; ++j) for (int v = 0; v < 256; ++v) { cubdmt::M128 x; for (int q = 0; q < 8; ++q) if ((v >> q & 1) && 8 * j + q < nn) x |= nbup[8 * j + q]; TT[(size_t)j * 256 + v] = x; }
        // 1. number the distinct masks A, thread by thread
        const size_t nc = chunks_of(nr); std::vector<int> owner(nc, 0);
        struct alignas(128) Local { cubdmt::PatternCache cache; std::vector<cubdmt::M128> masks; std::vector<uint32_t> remap; std::vector<size_t> uses; std::vector<std::vector<std::pair<uint64_t, uint32_t>>> found; };
        std::vector<Local> loc((size_t)nthreads);
        parallel_chunks(nc, nthreads, [&](size_t c, int th) {
            owner[c] = th; Local& Lc = loc[th];
            std::vector<uint32_t> E((size_t)nw * m); std::vector<uint32_t> last(nw); int32_t lid = -1;
            for (size_t r = nr * c / nc; r < nr * (c + 1) / nc; ++r) {
                const int64_t t0 = row_start(r); const int32_t* me = &ord[t0];
                std::fill(E.begin(), E.end(), 0u);
                for (int q = 0; q < nn; ++q) {
                    const int32_t* o = me + nb[q]; uint32_t* w = &E[(size_t)(q / 32) * m]; const int s = q % 32;
                    for (int64_t x = 0; x < m; ++x) w[x] |= (uint32_t)(o[x] < me[x]) << s;
                }
                for (int64_t x = 0; x < m; ++x) {
                    if (me[x] == ABSENT) continue;
                    bool same = lid >= 0; for (int j = 0; j < nw; ++j) { uint32_t v = E[(size_t)j * m + x]; if (same && v != last[j]) same = false; last[j] = v; }
                    if (!same) {
                        cubdmt::M128 A; for (int j = 0; j < nw; ++j) for (int q = 0; q < 4; ++q) A |= TT[(size_t)(4 * j + q) * 256 + ((last[j] >> (8 * q)) & 0xFF)];
                        lid = Lc.cache.get(A);
                        if (lid < 0) { lid = (int32_t)Lc.masks.size(); Lc.masks.push_back(A); Lc.cache.put(A, lid); }
                    }
                    pid[t0 + x] = (uint32_t)lid;
                }
            }
        });
        lap("masks");
        // 2. match each distinct pattern once
        cubdmt::PatternCache all; std::vector<cubdmt::M128> masks;
        for (auto& Lc : loc) for (auto& A : Lc.masks) {
            int32_t id = all.get(A); if (id < 0) { id = (int32_t)masks.size(); masks.push_back(A); all.put(A, id); }
            Lc.remap.push_back((uint32_t)id);
        }
        const size_t P = masks.size(), pc = P < 64 && !thread_test() ? 1 : std::min<size_t>(P, (size_t)nthreads * 8);
        pats.resize(P); std::vector<std::vector<cubdmt::PCell>> pools(pc); std::vector<long long> exact(pc, 0), imper(pc, 0); std::atomic<long long> sec{0};
        parallel_chunks(pc, nthreads, [&](size_t c, int) {
            cubdmt::LocalCube mine(lc); mine.exact_calls = mine.imperfect = mine.second = 0;
            for (size_t p = P * c / pc; p < P * (c + 1) / pc; ++p) pats[p] = mine.solve(masks[p], pools[c]);
            exact[c] = mine.exact_calls; imper[c] = mine.imperfect; sec += mine.second;
        });
        { size_t base = 0; for (size_t c = 0; c < pc; ++c) { for (size_t p = P * c / pc; p < P * (c + 1) / pc; ++p) pats[p].start += (uint32_t)base; base += pools[c].size(); }
          if (base >= (1ULL << 32)) throw std::runtime_error("cubical morse: too many patterns");
          pool.reserve(base); for (auto& v : pools) { pool.insert(pool.end(), v.begin(), v.end()); std::vector<cubdmt::PCell>().swap(v); } }
        top_code.resize(P); for (size_t p = 0; p < P; ++p) top_code[p] = (uint8_t)local((uint32_t)p, center);
        lap("matchings");
        // 3. final numbers; the critical cells
        for (auto& Lc : loc) { Lc.uses.assign(P, 0); Lc.found.assign(d + 1, {}); }
        parallel_chunks(nc, nthreads, [&](size_t c, int th) {
            const std::vector<uint32_t>& remap = loc[owner[c]].remap; Local& Lc = loc[th];
            for (size_t r = nr * c / nc; r < nr * (c + 1) / nc; ++r) {
                const int64_t t0 = row_start(r);
                for (int64_t t = t0; t < t0 + m; ++t) {
                    if (ord[t] == ABSENT) continue;
                    const uint32_t p = pid[t] = remap[pid[t]]; ++Lc.uses[p];
                    const cubdmt::Pattern& Q = pats[p]; if (!Q.critical) continue;
                    for (uint32_t q = Q.start; q < Q.start + Q.len; ++q) if (pool[q].code == 0) Lc.found[lc.dim[pool[q].loc]].push_back({(uint64_t)ord[t] << 8 | pool[q].ord, name(t, pool[q].loc)});
                }
            }
        });
        cnt_.assign(d + 1, 0); imperfect_blocks_ = 0;
        for (size_t p = 0; p < P; ++p) {
            size_t u = 0; for (auto& Lc : loc) u += Lc.uses[p];
            for (uint32_t q = pats[p].start; q < pats[p].start + pats[p].len; ++q) cnt_[lc.dim[pool[q].loc]] += u;
            if (pats[p].critical > pats[p].minimum) imperfect_blocks_ += (long long)u;
        }
        lap("critical cells");
        crit.assign(d + 1, {}); ckey.assign(d + 1, {}); cval.assign(d + 1, {});
        parallel_chunks(d + 1, nthreads, [&](size_t k, int) {
            std::vector<std::pair<uint64_t, uint32_t>> v; size_t tot = 0; for (auto& Lc : loc) tot += Lc.found[k].size();
            v.reserve(tot); for (auto& Lc : loc) { v.insert(v.end(), Lc.found[k].begin(), Lc.found[k].end()); std::vector<std::pair<uint64_t, uint32_t>>().swap(Lc.found[k]); }
            sort_keys(v);
            crit[k].resize(tot); ckey[k].resize(tot); cval[k].resize(tot);
            for (size_t i = 0; i < tot; ++i) { ckey[k][i] = v[i].first; crit[k][i] = v[i].second; cval[k][i] = value_of(block_of(v[i].second)); }
        });
        if (dbg) {
            long long ex = 0, im = 0; for (size_t c = 0; c < pc; ++c) { ex += exact[c]; im += imper[c]; }
            fprintf(stderr, "    [morse: %zu block patterns, %lld not settled by elements, %lld exact searches, %lld imperfect patterns, %lld imperfect blocks]\n", P, sec.load(), ex, im, imperfect_blocks_);
            fprintf(stderr, "    [morse: critical cells"); for (int k = 0; k <= d; ++k) fprintf(stderr, " %zu/%zu", crit[k].size(), cnt_[k]); fprintf(stderr, "]\n");
        }
    }
    double value_of(int64_t t) const {                     // the input value of a padded voxel
        size_t u = 0, f = 1; for (int i = 0; i < d; ++i) { int64_t q = i + 1 < d ? mt[i + 1] / mt[i] : ntx[i] + 2; u += (size_t)(t % q - 1) * f; t /= q; f *= (size_t)ntx[i]; }
        return top[u] == 0 ? 0.0 : top[u];
    }
    static void sort_keys(std::vector<std::pair<uint64_t, uint32_t>>& v) {    // by key (distinct), 40 bits
        if (v.size() < 512) { std::sort(v.begin(), v.end()); return; }
        std::vector<std::pair<uint64_t, uint32_t>> w(v.size()); uint64_t o = 0, a = ~0ULL; for (auto& x : v) { o |= x.first; a &= x.first; }
        for (int sh = 0; sh < 44; sh += 11) {
            if ((((o ^ a) >> sh) & 0x7FF) == 0) continue;
            size_t c[2049] = {0}; for (auto& x : v) ++c[((x.first >> sh) & 0x7FF) + 1];
            for (int i = 0; i < 2048; ++i) c[i + 1] += c[i];
            for (auto& x : v) w[c[(x.first >> sh) & 0x7FF]++] = x;
            v.swap(w);
        }
    }

    // f(j) for every critical k-cell, in the order of the names (for locality), on all threads
    template <class F> void for_critical(int k, F&& f) {
        const size_t n = crit[k].size(); std::vector<uint64_t> a(n);
        for (size_t j = 0; j < n; ++j) a[j] = (uint64_t)crit[k][j] << 32 | (uint64_t)j;
        radix(a, 32);
        const size_t nc = n < 2000 && !thread_test() ? 1 : std::min<size_t>(std::max<size_t>(n, 1), (size_t)nthreads * 16);
        parallel_chunks(nc, nthreads, [&](size_t c, int) { std::vector<int64_t> path; for (size_t q = n * c / nc; q < n * (c + 1) / nc; ++q) f((size_t)(uint32_t)a[q], path); });
    }
    // Path ends are memoised per vertex or voxel. Threads may walk the same stretch twice; they write the same answer.
    typedef std::vector<std::atomic<int32_t>> Memo;
    // H0: the two descending V-paths of each critical edge end at critical vertices
    void h0_ends() {
        Memo memo((size_t)np); for (auto& x : memo) x.store(-1, std::memory_order_relaxed);      // by the b of the vertex (b, full)
        for (size_t i = 0; i < crit[0].size(); ++i) memo[crit[0][i] >> d].store((int32_t)i, std::memory_order_relaxed);
        auto term = [&](int64_t b, std::vector<int64_t>& path) -> int32_t {
            path.clear(); int32_t r;
            while ((r = memo[b].load(std::memory_order_relaxed)) < 0) {     // a non-critical vertex is matched with an edge: go to its other end
                path.push_back(b); const uint8_t code = info((uint32_t)b << d | (uint32_t)full).code;
                b += ((code - 1) & 1) ? mt[(code - 1) >> 1] : -mt[(code - 1) >> 1];
            }
            for (int64_t u : path) memo[u].store(r, std::memory_order_relaxed);
            return r;
        };
        ends0.resize(crit[1].size());
        for_critical(1, [&](size_t j, std::vector<int64_t>& path) {
            const int64_t b = crit[1][j] >> d; const int i = __builtin_ctz(~crit[1][j]);     // the axis it extends along
            const int32_t x = term(b - mt[i], path), y = term(b, path); ends0[j] = {x, y};
        });
    }
    // degree d-1: the two ascending V-paths of each critical (d-1)-cell end at critical voxels or outside (-1)
    void top_ends() {
        const int32_t UNSET = -2, VIRT = -1;
        Memo memo((size_t)np); for (auto& x : memo) x.store(UNSET, std::memory_order_relaxed);
        for (size_t i = 0; i < crit[d].size(); ++i) memo[crit[d][i] >> d].store((int32_t)i, std::memory_order_relaxed);
        auto term = [&](int64_t t, std::vector<int64_t>& path) -> int32_t {
            path.clear(); int32_t r;
            while (true) {
                if (ord[t] == ABSENT) { r = VIRT; break; }
                if ((r = memo[t].load(std::memory_order_relaxed)) != UNSET) break;
                path.push_back(t); const uint8_t code = top_code[pid[t]];      // matched with a face: cross it
                t += ((code - 1) & 1) ? mt[(code - 1) >> 1] : -mt[(code - 1) >> 1];
            }
            for (int64_t u : path) memo[u].store(r, std::memory_order_relaxed);
            return r;
        };
        endsd.resize(crit[d - 1].size());
        for_critical(d - 1, [&](size_t j, std::vector<int64_t>& path) {
            const int64_t b = crit[d - 1][j] >> d; const int i = __builtin_ctz(crit[d - 1][j]);
            const int32_t x = term(b, path), y = term(b + mt[i], path); endsd[j] = {x, y};
        });
    }
    // What the two union-finds already settle, over every coefficient ring:
    //  * a critical edge that joins two components kills an H0 class, so degree 1 clears its column (dead_edge);
    //  * a critical (d-1)-cell that joins two dual components is paired with a voxel, so it creates a class of degree
    //    d-1 and is never a pivot of degree d-2. Such a row can be deleted beforehand (dead_row): when a column is
    //    reduced its latest addition cancels its first entry against a pivot, or that entry is the pivot, so no first
    //    entry ever sits in a row without a pivot.
    void prune() {
        if (dmax < 1 || d < 3) return;
        auto uf = [](size_t n) { std::vector<int32_t> p(n); for (size_t i = 0; i < n; ++i) p[i] = (int32_t)i; return p; };
        auto find = [](std::vector<int32_t>& p, int32_t x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; };
        std::vector<int32_t> a = uf(crit[0].size()); dead_edge.assign(crit[1].size(), 0);
        for (size_t j = 0; j < crit[1].size(); ++j) { int32_t x = find(a, ends0[j].first), y = find(a, ends0[j].second); if (x != y) { a[std::max(x, y)] = std::min(x, y); dead_edge[j] = 1; } }
        if (dmax < d - 2) return;
        const int32_t V = (int32_t)crit[d].size(); std::vector<int32_t> b = uf((size_t)V + 1); dead_row.assign(crit[d - 1].size(), 0);
        for (size_t j = crit[d - 1].size(); j-- > 0;) {
            int32_t x = endsd[j].first, y = endsd[j].second; x = find(b, x < 0 ? V : x); y = find(b, y < 0 ? V : y);
            if (x != y) { b[std::min(x, y)] = std::max(x, y); dead_row[j] = 1; }
        }
    }

    // the Morse coboundary of every critical k-cell that is still needed, 1 <= k <= min(dmax, d-2): integer sums over
    // ascending V-paths, accumulated in the order of the keys (which strictly increase along every path step)
    void morse_columns() {
        cols.assign(d + 1, MCols()); auto T0 = std::chrono::steady_clock::now();
        auto lap = [&](int k, const char* w) { if (!dbg) return; auto t = std::chrono::steady_clock::now(); fprintf(stderr, "      [columns of degree %d: %s %.3f s]\n", k, w, std::chrono::duration<double>(t - T0).count()); T0 = t; };
        const int kmax = std::min(dmax, d - 2);
        for (int k = 1; k <= kmax; ++k) {
            MCols& M = cols[k];
            const size_t nc = crit[k].size();
            path_tables(k);
            // the columns, computed in the order of the names (for locality), in pieces
            std::vector<uint32_t> todo;
            { std::vector<uint64_t> a; for (size_t j = 0; j < nc; ++j) if (!col_skip(k, j)) a.push_back((uint64_t)crit[k][j] << 32 | (uint64_t)j);
              radix(a, 32); todo.reserve(a.size()); for (uint64_t x : a) todo.push_back((uint32_t)x); }
            const size_t pieces = nthreads == 1 || (todo.size() < 64 && !thread_test()) ? 1 : std::min<size_t>(todo.size(), (size_t)nthreads * 32);
            lap(k, "tables");
            struct alignas(128) Piece { std::vector<int32_t> row; std::vector<int64_t> coef; std::vector<uint32_t> len; long long visited = 0; size_t maxreg = 0; };
            std::vector<Piece> pc(pieces); std::vector<double> lognorm(nc, 0);
            std::vector<Flow> scr((size_t)nthreads);
            parallel_chunks(pieces, nthreads, [&](size_t c, int th) {
                Piece& Q = pc[c]; Flow& W = scr[th];
                for (size_t q = todo.size() * c / pieces; q < todo.size() * (c + 1) / pieces; ++q) {
                    const uint32_t j = todo[q]; const size_t reg = flow(crit[k][j], W), at = Q.row.size();
                    Q.visited += (long long)reg; Q.maxreg = std::max(Q.maxreg, reg); double nrm = 0;
                    for (const auto& x : W.out) {          // keys are sorted, hence so are the indices
                        const uint32_t r = first[x.first >> 8] + (uint32_t)(x.first & 0xFF); if (row_dead(k + 1, r)) continue;
                        Q.row.push_back((int32_t)r); Q.coef.push_back(x.second); nrm += (double)x.second * (double)x.second;
                    }
                    Q.len.push_back((uint32_t)(Q.row.size() - at)); lognorm[j] = nrm > 0 ? 0.5 * std::log2(nrm) : 0;
                }
            });
            lap(k, "paths");
            // filtration order
            M.start.assign(nc + 1, 0);
            for (size_t c = 0; c < pieces; ++c) for (size_t i = 0, q = todo.size() * c / pieces; i < pc[c].len.size(); ++i, ++q) M.start[todo[q] + 1] = pc[c].len[i];
            for (size_t j = 0; j < nc; ++j) M.start[j + 1] += M.start[j];
            M.row.resize(M.start[nc]); M.coef.resize(M.start[nc]); long long visited = 0; size_t maxreg = 0;
            parallel_chunks(pieces, nthreads, [&](size_t c, int) {
                size_t at = 0;
                for (size_t i = 0, q = todo.size() * c / pieces; i < pc[c].len.size(); ++i, ++q) {
                    std::copy_n(pc[c].row.begin() + at, pc[c].len[i], M.row.begin() + M.start[todo[q]]); std::copy_n(pc[c].coef.begin() + at, pc[c].len[i], M.coef.begin() + M.start[todo[q]]);
                    at += pc[c].len[i];
                }
                std::vector<int32_t>().swap(pc[c].row); std::vector<int64_t>().swap(pc[c].coef);
            });
            for (auto& Q : pc) { visited += Q.visited; maxreg = std::max(maxreg, Q.maxreg); }
            size_t napp = mark_apparent(k);
            if (k == 1 && kmax == 2) { dead_two.assign(crit[2].size(), 0); for (size_t j = 0; j < nc; ++j) if (M.apparent[j]) dead_two[M.row[M.start[j]]] = 1; }
            if (k == 2) {                                  // such a 2-cell creates a class of degree 2: its row in degree 1 goes, as in prune()
                born_two.assign(nc, 0); for (size_t j = 0; j < nc; ++j) born_two[j] = (uint8_t)M.apparent[j];
                MCols& A = cols[1]; uint64_t at = 0, q = 0;
                for (size_t j = 0; j + 1 < A.start.size(); ++j) { const uint64_t e = A.start[j + 1]; for (; q < e; ++q) if (!born_two[A.row[q]]) { A.row[at] = A.row[q]; A.coef[at++] = A.coef[q]; } A.start[j + 1] = at; }
                A.row.resize(at); A.coef.resize(at); mark_apparent(1);
            }
            // Hadamard: every minor is at most the product of its columns' norms
            size_t mm = std::min(nc, crit[k + 1].size());
            if (mm < nc) std::nth_element(lognorm.begin(), lognorm.begin() + mm, lognorm.end(), std::greater<double>());
            for (size_t i = 0; i < mm; ++i) M.hbits += lognorm[i];
            lap(k, "matrix");
            if (dbg) fprintf(stderr, "    [morse degree %d: %zu columns, %zu needed (%zu apparent), %zu entries, %lld path cells visited, largest region %zu]\n", k, nc, todo.size(), napp, M.row.size(), visited, maxreg);
        }
        std::vector<uint64_t>().swap(vox); std::vector<uint16_t>().swap(step); std::vector<uint32_t>().swap(first);
    }
    // apparent pairs (on the integer matrix, hence in every ring): the oldest coface r of column j has coefficient +-1
    // and j is r's youngest face
    size_t mark_apparent(int k) {
        MCols& M = cols[k]; const size_t nc = M.start.size() - 1; size_t napp = 0;
        std::vector<int32_t> yf(crit[k + 1].size(), -1);
        for (size_t j = 0; j < nc; ++j) for (uint64_t q = M.start[j]; q < M.start[j + 1]; ++q) yf[M.row[q]] = (int32_t)j;
        M.apparent.assign(nc, 0);
        for (size_t j = 0; j < nc; ++j) {
            if (M.start[j + 1] == M.start[j]) continue;
            const int64_t c0 = M.coef[M.start[j]];
            if ((c0 == 1 || c0 == -1) && yf[M.row[M.start[j]]] == (int32_t)j) { M.apparent[j] = 1; ++napp; }
        }
        return napp;
    }
    // the tables of flow() for the columns of degree k; the voxel words are shared by all degrees. Freed by morse_columns().
    void path_tables(int k) {
        const int m = d - k; const size_t P = pats.size();
        if (vox.empty()) {
            const size_t nc = chunks_of(rows()); vox.assign((size_t)np, ((uint64_t)0x3FFFFFFF << 34) | (uint64_t)P);       // absent: the pattern without cells
            parallel_chunks(nc, nthreads, [&](size_t c, int) {
                for (size_t r = rows() * c / nc; r < rows() * (c + 1) / nc; ++r) { const int64_t t0 = row_start(r); for (int64_t t = t0; t < t0 + ntx[0]; ++t) if (ord[t] != ABSENT) vox[t] = (uint64_t)ord[t] << 34 | pid[t]; }
            });
        }
        std::vector<uint8_t> num(nloc, 0xFF); width = 0;
        for (int l = 0; l < nloc; ++l) if (d - __builtin_popcount(loc_e[l]) == k + 1) num[l] = (uint8_t)width++;
        step.assign((P + 1) * (size_t)width, 0);
        const size_t pc = P < 64 ? 1 : chunks_of(P);
        parallel_chunks(pc, nthreads, [&](size_t c, int) {
            for (size_t p = P * c / pc; p < P * (c + 1) / pc; ++p) {
                const cubdmt::PCell* q0 = pool.data() + pats[p].start; const int len = pats[p].len;
                for (int q = 0; q < len; ++q) {
                    const cubdmt::PCell& x = q0[q]; if (num[x.loc] == 0xFF) continue;
                    uint16_t& w = step[p * width + num[x.loc]];
                    if (x.code) { if (!(loc_e[x.loc] >> ((x.code - 1) >> 1) & 1)) w = (uint16_t)(x.code << 8 | x.ord); }
                    else { int r = 0; for (int i = 0; i < len; ++i) r += q0[i].code == 0 && num[q0[i].loc] != 0xFF && q0[i].ord < x.ord; w = (uint16_t)(0x8000 | r); }
                }
            }
        });
        first.assign(nt, 0); { const auto& K = ckey[k + 1]; for (size_t i = K.size(); i-- > 0;) first[K[i] >> 8] = (uint32_t)i; }
        for (int e = 0; e <= full; ++e) {
            if (__builtin_popcount(e) != m) continue;
            Around& A = around[e]; int ax[4], n = 0; for (int i = 0; i < d; ++i) if (e >> i & 1) ax[n++] = i;
            for (int c = 0; c < 1 << m; ++c) {
                int S = 0; for (int q = 0; q < m; ++q) if (c >> q & 1) S |= 1 << ax[q];
                A.at[c] = shift[S];
                for (int q = 0; q < m; ++q) for (int sd = 0; sd < 2; ++sd) {
                    const int rest = e ^ (1 << ax[q]), l = loc_of[(size_t)rest << d | (S & rest)];
                    A.loc[2 * q + sd][c] = (uint8_t)l; A.cell[2 * q + sd][c] = num[l]; A.inc[2 * q + sd] = (int8_t)incidence((uint32_t)e, ax[q], sd);
                }
            }
        }
        go.assign((size_t)nloc * 9, Go());
        for (int l = 0; l < nloc; ++l) if (num[l] != 0xFF) for (int code = 1; code <= 2 * d; ++code) {
            const int a = (code - 1) >> 1, up = (code - 1) & 1; if (loc_e[l] >> a & 1) continue;
            const int f = l + (int)(up ? p3[a] : -p3[a]); const uint32_t e = loc_e[f];
            Go& g = go[(size_t)l * 9 + code]; g.db = (int32_t)loc_b[f]; g.e = (uint8_t)e;
            g.back = (uint8_t)(2 * __builtin_popcount(e & ((1u << a) - 1)) + !up); g.sign = (int8_t)-incidence(e, a, !up);      // V(f) lies on the other side of f
        }
    }
    // One column: the k-cells u on ascending paths from sigma, taken in the order of the keys of the partners rho = V(u) through
    // which they were reached. Along a step u -> rho' -> f the key of rho' exceeds that of V(u): in one block the modified Hasse
    // diagram has rho' -> u -> V(u); otherwise rho' lies in a later block. So all paths into u have arrived when u is taken, and
    // they are recognised by their equal keys. The critical cells met go to out as (block order << 8 | rank, path sum), sorted.
    // Heap items are key << SLOT | slot; an item that comes before the whole heap is taken without entering it.
    struct alignas(128) Flow { struct Slot { int64_t w; uint32_t b; uint8_t e, back; }; std::vector<uint64_t> heap; std::vector<Slot> slot; std::vector<std::pair<uint64_t, int64_t>> out; };
    size_t flow(uint32_t sigma, Flow& F) const { return __builtin_popcount(sigma & full) == 2 ? flow_<2>(sigma, F) : flow_<3>(sigma, F); }
    template <int M> size_t flow_(uint32_t sigma, Flow& F) const {
        const int SLOT = 26;                               // keys take at most 30 + 8 bits: voxel orders are below 2^30
        std::vector<uint64_t>& H = F.heap; H.clear(); F.slot.clear(); F.out.clear(); size_t reg = 0; const int64_t lim = path_limit();
        auto push = [&](uint64_t x) { size_t i = H.size(); H.push_back(x); while (i) { const size_t p = (i - 1) >> 1; if (H[p] <= x) break; H[i] = H[p]; i = p; } H[i] = x; };
        auto pop = [&]() {
            const uint64_t x = H.back(); H.pop_back(); const size_t n = H.size(); if (!n) return;
            size_t i = 0, c = 1; for (; c + 1 < n; c = 2 * i + 1) { c += H[c + 1] < H[c]; H[i] = H[c]; i = c; }
            if (c < n) { H[i] = H[c]; i = c; }
            while (i) { const size_t p = (i - 1) >> 1; if (H[p] <= x) break; H[i] = H[p]; i = p; }
            H[i] = x;
        };
        const uint64_t* V = vox.data(); const uint16_t* ST = step.data(); const size_t wd = (size_t)width;
        typename Flow::Slot u{1, sigma >> d, (uint8_t)(sigma & full), 0xFF};
        while (true) {
            ++reg;
            uint64_t next = ~0ULL;
            if (u.w) {
                const Around& A = around[u.e]; uint64_t o[1 << M], best[2 * M];
                for (int c = 0; c < 1 << M; ++c) o[c] = V[u.b + A.at[c]] | (uint64_t)c << 30;
                auto mn = [](uint64_t a, uint64_t b) { return a < b ? a : b; };
                if constexpr (M == 2) { best[0] = mn(o[0], o[2]); best[1] = mn(o[1], o[3]); best[2] = mn(o[0], o[1]); best[3] = mn(o[2], o[3]); }
                else {
                    const uint64_t a = mn(o[0], o[1]), b = mn(o[2], o[3]), c = mn(o[4], o[5]), e = mn(o[6], o[7]);
                    best[0] = mn(mn(o[0], o[2]), mn(o[4], o[6])); best[1] = mn(mn(o[1], o[3]), mn(o[5], o[7]));
                    best[2] = mn(a, c); best[3] = mn(b, e); best[4] = mn(a, b); best[5] = mn(c, e);
                }
                uint16_t st[2 * M]; int todo[2 * M + 1], n = 0;
                for (int c = 0; c < 2 * M; ++c) { st[c] = ST[(size_t)(best[c] & 0x3FFFFFFF) * wd + A.cell[c][best[c] >> 30 & 7]]; todo[n] = c; n += (st[c] != 0) & (c != u.back); }
                for (int i = 0; i < n; ++i) {
                    const int c = todo[i], corner = (int)(best[c] >> 30 & 7); const uint64_t key = best[c] >> 34 << 8 | (st[c] & 0xFF); const int64_t w = A.inc[c] < 0 ? -u.w : u.w;
                    if (st[c] & 0x8000) { F.out.push_back({key, w}); continue; }
                    const Go& g = go[(size_t)A.loc[c][corner] * 9 + (st[c] >> 8)];
                    if (F.slot.size() >> SLOT) throw std::overflow_error("cubical morse: too many gradient paths");
                    uint64_t x = key << SLOT | F.slot.size();
                    F.slot.push_back({g.sign < 0 ? -w : w, (uint32_t)(u.b + A.at[corner] + g.db), g.e, g.back});
                    if (x < next) std::swap(next, x);
                    if (x != ~0ULL) push(x);
                }
            }
            if (next == ~0ULL) { if (H.empty()) break; next = H[0]; pop(); }
            else if (!H.empty() && H[0] < next) { const uint64_t x = H[0]; pop(); push(next); next = x; }
            u = F.slot[next & ((1ULL << SLOT) - 1)];
            while (!H.empty() && (H[0] ^ next) >> SLOT == 0) { add_ck(u.w, F.slot[H[0] & ((1ULL << SLOT) - 1)].w, lim); pop(); }
        }
        // merge the critical cells
        auto& O = F.out; if (O.size() < 24) { for (size_t i = 1; i < O.size(); ++i) { auto x = O[i]; size_t j = i; for (; j && O[j - 1].first > x.first; --j) O[j] = O[j - 1]; O[j] = x; } } else std::sort(O.begin(), O.end());
        size_t n = 0; for (size_t i = 0; i < O.size();) { auto x = O[i++]; while (i < O.size() && O[i].first == x.first) add_ck(x.second, O[i++].second, lim); if (x.second) O[n++] = x; }
        O.resize(n); return reg;
    }
    // Path sums are kept within +-path_limit() (2^62 by default), so that every product with an incidence
    // +-1 and every sum of two of them is exact in int64. Beyond it the constructor throws
    // std::overflow_error, and CubicalBackend falls back to the classic engine (or, with --engine morse,
    // reports the error). The Q reduction itself is guarded separately (Q64 overflow -> QHyb, exact).
    static void add_ck(int64_t& a, int64_t b, int64_t lim) {
        if (__builtin_add_overflow(a, b, &a) || a > lim || a < -lim) throw std::overflow_error("cubical morse: a gradient-path sum exceeds the int64 bound");
    }
public:
    // test hook: the bound on path sums (lowering it forces the overflow fallback)
    static int64_t& path_limit() { static int64_t lim = (int64_t)1 << 62; return lim; }
private:

    // zero-length bars: every k-cell is a birth in degree k or a death in degree k-1, so per value v
    //   z_k(v) = n_k(v) - (positive births_k at v) - z_{k-1}(v) - (positive deaths_{k-1} at v)
    void add_zero_length(BRun<Clear>& out, int kmax) const {
        std::vector<double> vals;                          // the distinct values, sorted
        for (double x : top) if (std::isfinite(x)) vals.push_back(x == 0 ? 0.0 : x);
        std::sort(vals.begin(), vals.end()); vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
        size_t nv = vals.size();
        std::vector<std::vector<int64_t>> n(kmax + 2, std::vector<int64_t>(nv, 0));
        for (int64_t t = 0; t < np; ++t) if (ord[t] != ABSENT) {
            const size_t v = (size_t)(std::lower_bound(vals.begin(), vals.end(), value_of(t)) - vals.begin());
            const cubdmt::Pattern& Q = pats[pid[t]];
            for (uint32_t q = Q.start; q < Q.start + Q.len; ++q) { int k = d - __builtin_popcount(loc_e[pool[q].loc]); if (k <= kmax) ++n[k][v]; }
        }
        auto vidx = [&](double v) { return (size_t)(std::lower_bound(vals.begin(), vals.end(), v) - vals.begin()); };
        std::vector<int64_t> zprev(nv, 0), dprev(nv, 0);
        for (int kk = 0; kk <= kmax; ++kk) {
            std::vector<int64_t> bpos(nv, 0), dcur(nv, 0), z(nv, 0);
            for (auto& b : out.bars[kk]) { ++bpos[vidx(b.birth)]; if (std::isfinite(b.death)) ++dcur[vidx(b.death)]; }
            for (size_t v = 0; v < nv; ++v) {
                z[v] = n[kk][v] - bpos[v] - zprev[v] - dprev[v];
                for (int64_t r = 0; r < z[v]; ++r) out.bars[kk].push_back({vals[v], vals[v]});
            }
            std::sort(out.bars[kk].begin(), out.bars[kk].end());
            zprev.swap(z); dprev.swap(dcur);
        }
    }
};

} // namespace perseus
