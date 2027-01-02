// rips_engine.hpp -- Vietoris-Rips persistence without building the complex.
//
// Two engines over any Ring:
//  * cone-level cohomology (degrees >= 1): Ripser-style lazy cohomology with clearing, where the
//    filtration is refined by levels (rank of the longest edge). A level whose link L_e has an
//    apex v adjacent to all of L_e - v is a cone level (Boissonnat-Pritam edge domination); in the
//    apex-first order (level, flag, colex) its cells pair up as apparent pairs (beta, beta u v),
//    are never enumerated as columns, and their rows never become pivots of base cells
//    (projection lemma). Apparent pairs of non-cone levels are recognised implicitly.
//  * active H1 enumeration (homology direction): used when only H0, H1 are asked for.
#pragma once
#include <cstring>
#include "ring.hpp"
#include "h1_classes.hpp"
#include "live_labels.hpp"
#include "cocycle_table.hpp"
#include "types.hpp"
#include "io.hpp"
#include <vector>
#include <array>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <memory>
#include "collapse.hpp"
#include <tuple>

namespace perseus {

inline double enclosing_radius(const RipsInput& R) {
    double enc = std::numeric_limits<double>::infinity();
    for (int i = 0; i < R.n; ++i) {
        double mx = 0;
        for (int j = 0; j < R.n; ++j) if (i != j) mx = std::max(mx, R.dist(i, j));
        enc = std::min(enc, mx);
    }
    return R.n <= 1 ? 0.0 : enc;
}

// The pairs of a run that are not implicit, recorded on request (cycles.hpp). Cells are colex indices.
struct RipsPairs {
    std::vector<std::unordered_map<uint64_t, uint64_t>> finite;    // per degree: birth cell -> death cell
    std::vector<std::vector<uint64_t>> essential;                  // per degree
    std::vector<int32_t> h1_third;   // H1 engine: edge ab killed at once by the triangle abw: w, by level (else -1)
    // (birth, death) sorted, so that the output does not depend on the hash table
    std::vector<std::pair<uint64_t, uint64_t>> finite_list(int k) const {
        std::vector<std::pair<uint64_t, uint64_t>> v(finite[k].begin(), finite[k].end());
        std::sort(v.begin(), v.end()); return v;
    }
};

class RipsBackend {
public:
    typedef std::vector<uint64_t> Clear;     // sorted colex indices of cleared cells
    typedef uint64_t W;
    typedef uint64_t idx_t;
    bool keep_zero_length = false;           // only bars computed explicitly; apparent/cone pairs are never seen
    bool use_h1_engine = true;
    // Degree k >= 2 changes from columns to one pass (live_degree) at this multiple of the predicted cost of the pass. 0.6 is where the
    // two have cost the same: the prediction is 1.6 times the measured cost (median of 180 runs; a tenth below 0.6, a tenth above 4).
    // Changing there costs at most about twice the better of the two, whatever the input, as far as the prediction holds (ski rental).
    double pass_after = 0.6;
    size_t pass_limit = (size_t)2 << 30; // and only if that needs no more memory
    size_t h1_limit = (size_t)3 << 30;    // H1 engine: bytes of bitsets, beyond which it uses lists (h1_classes.hpp)
    size_t table_limit = (size_t)2 << 30; // degree 2: bytes for the cocycle table of a long column (cocycle_table.hpp); 0: never
    double table_after = 0.005;            // the column moves to the table once it has cost this multiple of a sweep
    double table_keep = 0.5;              // its cochain stays a table where a list would take more than this share of the table's memory

    RipsBackend(const RipsInput& R, int maxdim) : dmax(maxdim) {
        N = R.n; WORDS = std::max(1, (N + 63) / 64);
        if (maxdim + 2 > 31) throw std::runtime_error("Rips: maxdim too large");
        double thr = R.threshold;
        BIN.assign((size_t)(N + 1) * (dmax + 4), 0);
        for (int i = 0; i <= N; ++i) { bin(i, 0) = 1; for (int j = 1; j < dmax + 4; ++j) bin(i, j) = i ? bin(i - 1, j - 1) + bin(i - 1, j) : 0; }
        // overflow guard for colex indices of (dmax+2)-subsets
        long double est = 1; for (int j = 0; j < dmax + 2; ++j) est = est * (N - j) / (j + 1);
        if (est > 1.8e19L) throw std::runtime_error("Rips: too many simplices to index in 64 bits; lower maxdim or n");
        // Edges in filtration order (d, ci). The colex index of {b < a} is ci = a(a-1)/2 + b, which is also the
        // position of d(a, b) in the lower triangle, so scanning that triangle produces the edges in increasing
        // ci and a stable sort by diameter gives the order (d, ci). The sort is an LSD radix sort, 11 bits a
        // pass, on an order-preserving integer key of d, skipping passes in which every key has the same
        // digit; the diameters are read back from the sorted keys. When every diameter is exactly a float
        // (bin32 input, for one) the 32-bit float key is packed above ci in a single word.
        // A graph given by its edges stays one: sparse mode, with sorted neighbour lists instead of the N x N tables.
        SP = R.from_edges && R.lower.empty() && N > 1;
        VB = R.vertex_birth; if (std::all_of(VB.begin(), VB.end(), [](double x) { return x == 0; })) VB.clear();
        if (!VB.empty()) {
            std::vector<int32_t> o(N); for (int i = 0; i < N; ++i) o[i] = i;
            std::stable_sort(o.begin(), o.end(), [&](int32_t x, int32_t y) { return VB[x] < VB[y]; });
            VR.resize(N); for (int i = 0; i < N; ++i) VR[o[i]] = i;
        }
        const size_t P = (size_t)N * (N - 1) / 2;
        std::vector<std::pair<uint64_t, double>> SE;               // sparse mode: (colex index, length), ascending
        if (SP) {
            SE.reserve(R.edges.size());
            for (auto& e : R.edges) {
                const int a = std::max(std::get<0>(e), std::get<1>(e)), b = std::min(std::get<0>(e), std::get<1>(e));
                if (a != b) SE.push_back({(uint64_t)a * (a - 1) / 2 + b, std::get<2>(e)});
            }
            if (!std::is_sorted(SE.begin(), SE.end())) std::sort(SE.begin(), SE.end());
            SE.erase(std::unique(SE.begin(), SE.end(), [](const std::pair<uint64_t, double>& x, const std::pair<uint64_t, double>& y) { return x.first == y.first; }), SE.end());
        }
        const double* LOW = R.lower.size() == P ? R.lower.data() : nullptr;
        auto dist_at = [&](size_t ci, int a, int b) { return LOW ? LOW[ci] : R.dist(a, b); };
        auto keep = [&](double d) { return std::isfinite(d) && d <= thr; };
        auto all_edges = [&](auto&& f) {                           // f(colex index, length), ascending
            if (SP) { for (auto& e : SE) if (keep(e.second)) f((size_t)e.first, e.second); return; }
            size_t ci = 0;
            for (int a = 1; a < N; ++a) for (int b = 0; b < a; ++b, ++ci) { const double d = dist_at(ci, a, b); if (keep(d)) f(ci, d); }
        };
        size_t ne = 0; bool f32 = P < (size_t(1) << 32);
        all_edges([&](size_t, double d) { ++ne; if (f32 && (double)(float)d != d) f32 = false; });
        if (ne >= (size_t)std::numeric_limits<int32_t>::max()) throw std::runtime_error("Rips: too many edges");
        // order-preserving keys (-0 sorts with +0, as with operator<) and their inverses
        auto key64 = [](double d) {
            if (d == 0) d = 0.0;
            uint64_t u; std::memcpy(&u, &d, 8);
            return (u >> 63) ? ~u : (u | (uint64_t(1) << 63));
        };
        auto unkey64 = [](uint64_t k) {
            k = (k >> 63) ? (k & ~(uint64_t(1) << 63)) : ~k;
            double d; std::memcpy(&d, &k, 8); return d;
        };
        auto key32 = [](double dd) {
            float d = (float)dd; if (d == 0) d = 0.0f;
            uint32_t u; std::memcpy(&u, &d, 4);
            return (u >> 31) ? ~u : (u | (uint32_t(1) << 31));
        };
        auto unkey32 = [](uint32_t k) {
            k = (k >> 31) ? (k & ~(uint32_t(1) << 31)) : ~k;
            float d; std::memcpy(&d, &k, 4); return (double)d;
        };
        std::vector<uint64_t> K(ne), CI(f32 ? 0 : ne);
        {
            size_t r = 0;
            all_edges([&](size_t ci, double d) {
                if (f32) K[r++] = (uint64_t)key32(d) << 32 | ci;
                else { K[r] = key64(d); CI[r++] = ci; }
            });
            // radix sort of K on the bits [lo, 64), carrying CI when it is in use
            const int BITS = 11; const uint64_t MASK = (uint64_t(1) << BITS) - 1;
            std::vector<size_t> cnt((size_t(1) << BITS) + 1);
            std::vector<uint64_t> K2(ne), C2(CI.size());
            for (int shift = f32 ? 32 : 0; shift < 64; shift += BITS) {
                std::fill(cnt.begin(), cnt.end(), 0);
                for (uint64_t k : K) ++cnt[((k >> shift) & MASK) + 1];
                if (ne == 0 || cnt[((K[0] >> shift) & MASK) + 1] == ne) continue;      // one digit: skip
                for (size_t j = 1; j < cnt.size(); ++j) cnt[j] += cnt[j - 1];
                if (f32) for (uint64_t k : K) K2[cnt[(k >> shift) & MASK]++] = k;
                else for (size_t i = 0; i < ne; ++i) { size_t at = cnt[(K[i] >> shift) & MASK]++; K2[at] = K[i]; C2[at] = CI[i]; }
                K.swap(K2); CI.swap(C2);
            }
        }
        NE = ne;
        if (!SP) RANK.assign(P + 1, -1);
        EDIAM.resize(NE); EA.resize(NE); EB.resize(NE); APEX.assign(NE, -1); if (!SP) NB.assign((size_t)N * WORDS, 0);
        for (size_t r = 0; r < NE; ++r) {
            size_t ci; double d;
            if (f32) { ci = K[r] & 0xFFFFFFFFu; d = unkey32((uint32_t)(K[r] >> 32)); }
            else { ci = CI[r]; d = unkey64(K[r]); }
            int a = (int)((1 + std::sqrt(1 + 8.0 * (double)ci)) / 2);      // a(a-1)/2 <= ci < a(a+1)/2
            while ((size_t)a * (a - 1) / 2 > ci) --a;
            while ((size_t)a * (a + 1) / 2 <= ci) ++a;
            int b = (int)(ci - (size_t)a * (a - 1) / 2);
            EDIAM[r] = d; EA[r] = a; EB[r] = b;
            if (SP) continue;
            RANK[ci] = (int32_t)r;
            NB[(size_t)a * WORDS + (b >> 6)] |= W(1) << (b & 63); NB[(size_t)b * WORDS + (a >> 6)] |= W(1) << (a & 63);
        }
        if (SP) {
            NOFF.assign(N + 1, 0); NBV.resize(2 * NE); NBR.resize(2 * NE);
            for (size_t r = 0; r < NE; ++r) { ++NOFF[EA[r] + 1]; ++NOFF[EB[r] + 1]; }
            for (int v = 0; v < N; ++v) NOFF[v + 1] += NOFF[v];
            std::vector<size_t> at(NOFF.begin(), NOFF.end() - 1);
            std::vector<int32_t> rank_of(SE.size(), -1);              // the edges by colex index give sorted lists directly
            for (size_t r = 0; r < NE; ++r) rank_of[std::lower_bound(SE.begin(), SE.end(), edge_index(EA[r], EB[r]), [](const std::pair<uint64_t, double>& x, uint64_t c) { return x.first < c; }) - SE.begin()] = (int32_t)r;
            for (int32_t r : rank_of) if (r >= 0) { size_t q = at[EA[r]]++; NBV[q] = EB[r]; NBR[q] = r; }      // smaller neighbours, ascending
            for (int32_t r : rank_of) if (r >= 0) { size_t q = at[EB[r]]++; NBV[q] = EA[r]; NBR[q] = r; }      // then the larger ones
        } else if (dmax >= 2) {
            THIN = (double)NE <= 0.05 * N * N;
            STR = (N + BLK - 1) / BLK * BLK; SQ.assign((size_t)N * STR, FAR);
            for (size_t r = 0; r < NE; ++r) SQ[(size_t)EA[r] * STR + EB[r]] = SQ[(size_t)EB[r] * STR + EA[r]] = (int32_t)r;
        }
        // cone detection: only the cone-level engine (degrees >= 2) uses APEX. With maxdim <= 1 the active H1
        // engine runs instead, and an edge without an apex is simply an ordinary level, so it is skipped.
        if (SP && dmax >= 2) {
            std::vector<int32_t> C;
            for (size_t r = 0; r < NE; ++r) {
                C.clear(); const int32_t e[2] = {EA[r], EB[r]};
                common(e, 2, (int32_t)r, [&](int w, int32_t) { C.push_back(w); return true; });
                for (int32_t v : C) {                             // v adjacent to all the others, earlier than r?
                    size_t q = NOFF[v], end = NOFF[v + 1]; bool ok = true;
                    for (int32_t w : C) { if (w == v) continue; while (q < end && NBV[q] < w) ++q; if (q == end || NBV[q] != w || NBR[q] >= (int32_t)r) { ok = false; break; } }
                    if (ok) { APEX[r] = v; ++ncone; break; }
                }
            }
        }
        std::vector<W> G(dmax >= 2 && !SP ? (size_t)N * WORDS : 0, 0), L(WORDS);
        for (size_t r = 0; r < NE && dmax >= 2 && !SP; ++r) {
            int a = EA[r], b = EB[r];
            const W* x = &G[(size_t)a * WORDS]; const W* y = &G[(size_t)b * WORDS]; for (int t = 0; t < WORDS; ++t) L[t] = x[t] & y[t];
            int t0 = 0, t1 = WORDS; while (t1 > 0 && !L[t1 - 1]) --t1;
            while (t0 < t1 && !L[t0]) ++t0;                       // the link lies in the words [t0, t1)
            int apex = -1;
            for (int t = t0; t < t1 && apex < 0; ++t) {
                W bb = L[t];
                while (bb && apex < 0) {
                    int bp = __builtin_ctzll(bb); bb &= bb - 1; int v = t * 64 + bp; bool ok = true;
                    for (int s2 = t0; s2 < t1 && ok; ++s2) { W rest = L[s2]; if (s2 == t) rest &= ~(W(1) << bp); ok = (rest & ~G[(size_t)v * WORDS + s2]) == 0; }
                    if (ok) apex = v;
                }
            }
            APEX[r] = apex;
            if (apex >= 0) ++ncone;
            else { double q = 0, u = 1; for (int t = t0; t < t1; ++t) q += __builtin_popcountll(L[t]); links += q; for (int i = 0; i < dmax - 1; ++i) u *= std::max(0.0, q - i) / (i + 1); listing += u; }
            G[(size_t)a * WORDS + (b >> 6)] |= W(1) << (b & 63); G[(size_t)b * WORDS + (a >> 6)] |= W(1) << (a & 63);
        }
        // H0 by union-find (ring independent); cone-level edges never merge components
        std::vector<int> par(N); for (int i = 0; i < N; ++i) par[i] = i;
        auto find = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
        for (size_t r = 0; r < NE; ++r) {
            if (APEX[r] >= 0) continue;
            int u = find(EA[r]), w = find(EB[r]);
            if (u != w) {
                if (younger(u, w)) std::swap(u, w);                 // w dies
                par[w] = u;
                int32_t vv[2] = {std::min(EA[r], EB[r]), std::max(EA[r], EB[r])};
                tree.push_back(comb(vv, 2));
                if (EDIAM[r] > vertex_birth(w) || keep_zero_length) bars0.push_back({vertex_birth(w), EDIAM[r]});
            }
        }
        for (int i = 0; i < N; ++i) if (find(i) == i) bars0.push_back({vertex_birth(i), std::numeric_limits<double>::infinity()});
        std::sort(bars0.begin(), bars0.end()); std::sort(tree.begin(), tree.end());
    }
    // whether the colex indices of the cells of n vertices fit
    static bool fits(int n, int maxdim) { long double e = 1; for (int j = 0; j < maxdim + 2; ++j) e = e * (n - j) / (j + 1); return maxdim + 2 <= 31 && e <= 1.8e19L; }
    double vertex_birth(int v) const { return VB.empty() ? 0.0 : VB[v]; }
    bool younger(int u, int v) const { return VB.empty() ? u > v : VR[u] > VR[v]; }
    int maxdim() const { return dmax; }
    size_t num_edges() const { return NE; }
    std::vector<std::tuple<int, int, double>> edge_list() const { std::vector<std::tuple<int, int, double>> e; e.reserve(NE); for (size_t r = 0; r < NE; ++r) e.emplace_back(EA[r], EB[r], EDIAM[r]); return e; }
    long long cone_levels() const { return ncone; }

    // ---- cells one at a time, for cycles.hpp. The total order of the reductions, inside a degree, is
    // (level, flag, colex index): the level is the rank of the longest edge (vertices: 0), and the flag is 0
    // for the cells of a cone level that contain its apex, 1 for all others.
    struct Cell {
        uint64_t lk = 0; idx_t idx = 0;           // level * 2 + flag, colex index
        bool operator<(const Cell& o) const { return lk != o.lk ? lk < o.lk : idx < o.idx; }
        bool operator==(const Cell& o) const { return idx == o.idx; }
        struct Hash { size_t operator()(const Cell& c) const { uint64_t h = c.idx * 0x9e3779b97f4a7c15ULL; return (size_t)(h ^ (h >> 32)); } };
    };
    RipsPairs* pairs = nullptr;                   // where run() records the explicit pairs
    void start_pairs(RipsPairs& p) const {
        p.finite.assign(dmax + 1, {}); p.essential.assign(dmax + 1, {});
        p.h1_third.assign(dmax == 1 && use_h1_engine ? NE : 0, -1);
        // degree 0: the union-find of the constructor again, now with names
        std::vector<int> par(N); for (int i = 0; i < N; ++i) par[i] = i;
        auto find = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
        for (size_t r = 0; r < NE; ++r) {
            int u = find(EA[r]), w = find(EB[r]); if (u == w) continue;
            if (younger(u, w)) std::swap(u, w);
            par[w] = u; p.finite[0][(uint64_t)w] = edge_index(EA[r], EB[r]);
        }
        for (int i = 0; i < N; ++i) if (find(i) == i) p.essential[0].push_back((uint64_t)i);
    }
    Cell cell_of(int k, idx_t idx) const { int32_t v[32]; decode(idx, k + 1, v); return make_cell(v, k + 1, idx); }
    void cell_vertices(int k, const Cell& c, int32_t* v) const { decode(c.idx, k + 1, v); }
    double cell_birth(int k, const Cell& c) const { return k == 0 ? vertex_birth((int)c.idx) : EDIAM[c.lk >> 1]; }
    void cell_boundary(int k, const Cell& c, std::vector<std::pair<Cell, int64_t>>& out) const {
        int32_t v[32], f[32]; decode(c.idx, k + 1, v); out.clear();
        for (int i = 0; i <= k; ++i) {
            for (int q = 0, j = 0; q <= k; ++q) if (q != i) f[j++] = v[q];
            out.push_back({make_cell(f, k, comb(f, k)), (i & 1) ? -1 : 1});
        }
    }
    // the death cell of a k-cell: recorded by the run, or one of the implicit pairs the run never looks at
    bool cell_partner(int k, const Cell& c, const RipsPairs& p, Cell& t) const {
        auto it = p.finite[k].find(c.idx);
        if (it != p.finite[k].end()) { t = cell_of(k + 1, it->second); return true; }
        if (k == 0) return false;
        const uint32_t L = (uint32_t)(c.lk >> 1);
        int32_t v[32], tv[32], fv[32]; decode(c.idx, k + 1, v);
        if (APEX[L] >= 0) {                        // cone level: paired with its join with the apex
            if ((c.lk & 1) == 0) return false;
            int m = 0; bool placed = false;
            for (int i = 0; i <= k; ++i) { if (!placed && v[i] > APEX[L]) { tv[m++] = APEX[L]; placed = true; } tv[m++] = v[i]; }
            if (!placed) tv[m++] = APEX[L];
            t = make_cell(tv, k + 2, comb(tv, k + 2)); return true;
        }
        if (k == 1 && !p.h1_third.empty()) {
            if (p.h1_third[L] < 0) return false;
            tv[0] = v[0]; tv[1] = v[1]; tv[2] = p.h1_third[L]; std::sort(tv, tv + 3);
            t = make_cell(tv, 3, comb(tv, 3)); return true;
        }
        idx_t e0; int p0, dp;
        if (!first_same_level(v, k + 1, L, e0, p0)) return false;
        decode(e0, k + 2, tv); youngest_facet(tv, k + 2, L, fv, dp);
        if (comb(fv, k + 1) != c.idx) return false;
        t = make_cell(tv, k + 2, e0); return true;
    }

    // f(cofacet, +-1) for the (k+1)-cells containing a k-cell. A cell of a cone level without its apex is left out: it is
    // never the earliest cell of a coboundary (projection lemma), so it changes neither the pairs nor the cochains.
    template <class F> void cell_coboundary(int k, const Cell& c, F&& f) const {
        int32_t v[32]; decode(c.idx, k + 1, v);
        const int m = k + 1; const uint32_t xl = k == 0 ? 0 : (uint32_t)(c.lk >> 1);
        // colex index of the cofacet with w at position pos: head[pos] (vertices below, unmoved) + tail[pos] (moved up)
        idx_t head[33], tail[33]; head[0] = 0; tail[m] = 0;
        for (int i = 0; i < m; ++i) head[i + 1] = head[i] + binc(v[i], i + 1);
        for (int i = m; i > 0; --i) tail[i - 1] = tail[i] + binc(v[i - 1], i + 1);
        int pos = 0;
        auto add = [&](int w, uint32_t L) {
            while (pos < m && v[pos] < w) ++pos;
            int flag = 1; const int ap = APEX[L];
            if (ap >= 0) {
                bool has = ap == w; for (int i = 0; i < m && !has; ++i) has = v[i] == ap;
                if (!has) return;
                flag = 0;
            }
            Cell x; x.lk = (uint64_t)L * 2 + flag; x.idx = head[pos] + binc(w, pos + 1) + tail[pos];
            f(x, (int64_t)((pos & 1) ? -1 : 1));
        };
        if (SP) { common(v, m, FAR, [&](int w, int32_t r) { add(w, std::max(xl, (uint32_t)r)); return true; }); return; }
        const W* nb[32]; for (int i = 0; i < m; ++i) nb[i] = &NB[(size_t)v[i] * WORDS];
        for (int t = 0; t < WORDS; ++t) {
            W b = nb[0][t]; for (int i = 1; i < m; ++i) b &= nb[i][t];
            while (b) {
                const int w = t * 64 + __builtin_ctzll(b); b &= b - 1;
                uint32_t L = xl; for (int i = 0; i < m; ++i) { const uint32_t r = (uint32_t)rk(v[i], w); if (r > L) L = r; }
                add(w, L);
            }
        }
    }
    // the inverse of the implicit part of cell_partner: the k-cell that a (k+1)-cell kills
    bool cell_birth_partner(int k, const Cell& c, const RipsPairs& p, Cell& s) const {
        const uint32_t L = (uint32_t)(c.lk >> 1);
        int32_t tv[32], fv[32]; decode(c.idx, k + 2, tv);
        if (APEX[L] >= 0) {
            if (c.lk & 1) return false;
            int m = 0; for (int i = 0; i < k + 2; ++i) if (tv[i] != APEX[L]) fv[m++] = tv[i];
            s = make_cell(fv, k + 1, comb(fv, k + 1)); return true;
        }
        if (k == 1 && !p.h1_third.empty()) {
            const int w = p.h1_third[L]; if (w < 0 || (tv[0] != w && tv[1] != w && tv[2] != w)) return false;
            s = cell_of(1, edge_index(EA[L], EB[L])); return true;
        }
        int dp;
        if (!apparent_upper(tv, k + 2, L, c.idx, fv, dp)) return false;
        s = make_cell(fv, k + 1, comb(fv, k + 1)); return true;
    }

    // H0 and H1 by the H1 engine, handing over the cocycle of every H1 bar: sink(g, r, c) for the bar born with the edge
    // of rank g and killed at the edge of rank r (-1: essential), c = [(rank, coefficient)] ascending, c[0] = (g, 1).
    // The engine keeps, for every edge e that closes a cycle, the class of that cycle in the basis of the live classes.
    // The coefficient of g in the class of e, just before g dies, is the value on e of the cocycle of g: it is 1 on g,
    // vanishes on earlier edges and on every boundary so far (docs/CERTIFICATE.md, section 9). Nothing has to be reduced.
    // run_all, for a field: the same for every degree. Where the engine works in cohomology the cocycle of a bar is the chain
    // its column was reduced with: sink.chain(k, cell, r, chain, vertices), for the bar born with the k-cell of that index.
    template <class R, class Sink> Barcode run_all(const R& ring, Sink&& sink) const { return run(ring, 0, dmax, nullptr, sink).bars; }
    template <class R, class Sink> Barcode run_h1(const R& ring, Sink&& sink) const {
        BRun<Clear> out; out.bars.assign(2, {}); out.clear_out.assign(2, {}); out.bars[0] = bars0;
        h1_degree(ring, out, sink); return out.bars;
    }
    // H0: the cocycle of a bar is the indicator of the component that dies. sink(v, r, members), v first
    template <class Sink> void h0_components(Sink&& sink) const {
        std::vector<int> par(N); std::vector<std::vector<int32_t>> mem(N);
        auto by_age = [&](int32_t x, int32_t y) { return younger(y, x); };
        for (int i = 0; i < N; ++i) { par[i] = i; mem[i].push_back(i); }
        auto find = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
        for (size_t r = 0; r < NE; ++r) {
            int u = find(EA[r]), w = find(EB[r]); if (u == w) continue;
            if (younger(u, w)) std::swap(u, w);
            if (EDIAM[r] > vertex_birth(w)) { std::sort(mem[w].begin(), mem[w].end(), by_age); sink(w, (int)r, mem[w]); }
            if (mem[u].size() < mem[w].size()) mem[u].swap(mem[w]);
            mem[u].insert(mem[u].end(), mem[w].begin(), mem[w].end()); std::vector<int32_t>().swap(mem[w]); par[w] = u;
        }
        for (int i = 0; i < N; ++i) if (find(i) == i) { std::sort(mem[i].begin(), mem[i].end(), by_age); sink(i, -1, mem[i]); }
    }
    double level_birth(int r) const { return EDIAM[r]; }
    Cell named_cell(const int32_t* v, int m, idx_t idx) const { return make_cell(v, m, idx); }
    void level_edge(int r, int32_t* v) const { v[0] = std::min(EA[r], EB[r]); v[1] = std::max(EA[r], EB[r]); }

    struct NoSink {
        template <class V> void operator()(int, int, const V&) const {}
        template <class V> void chain(int, idx_t, int, const V&, const std::vector<int32_t>&) const {}
    };
    // ---- edge collapse: when it goes first ----
    // rho bounds the top-degree cells to be listed, against the common neighbours of all edges: roughly the enumeration without a
    // collapse against the work of a collapse. In high degrees rho is large and the collapse can save a factor of 100. On a graph
    // with at most half of the edges rho asks too much from H_3 on: a collapse pays there once there are 5 cells to be listed per
    // edge (samples of SO(3), 3-tori, spheres). Otherwise the run is cheap enough without. docs/TECHNIQUES.md, 4.4, has the
    // measurements. The clock plays no part.
    double collapse_ratio() const {
        double common = 0; const size_t S = std::min<size_t>(256, NE); if (!S) return 0;
        for (size_t i = 0; i < S; ++i) { const size_t r = S == NE ? i : (size_t)((i * 2654435761ULL) % NE); const W* x = &NB[(size_t)EA[r] * WORDS]; const W* y = &NB[(size_t)EB[r] * WORDS]; for (int t = 0; t < WORDS; ++t) common += __builtin_popcountll(x[t] & y[t]); }
        return listing / ((double)NE * (1 + common / S));
    }
    double cells_per_edge() const { return NE ? listing / (double)NE : 0; }
    bool many_cells(double rho) const { return rho > 3 || (dmax >= 3 && (double)NE <= 0.25 * N * N && cells_per_edge() > 5); }
    // Before the first run: collapses the filtration when many_cells (and it removes enough edges). lists: the result may go on neighbour lists.
    // log: takes the lines of stats (components are prepared on several threads).
    bool collapse_if_worthwhile(bool stats = false, bool lists = true, std::string* log = nullptr) {
        auto say = [&](const char* f, auto... x) { if (!stats) return; char line[224]; snprintf(line, sizeof(line), f, x...); if (log) log->append(line); else fputs(line, stderr); };
        if (dmax < 2 || N < 32 || SP || !NE) return false;
        const double rho = collapse_ratio(); const bool first = many_cells(rho); say("  [edge collapse: rho %.3g, %.3g cells per edge, %s]\n", rho, cells_per_edge(), first ? "tried first" : "not needed");
        if (!first) return false;
        RipsInput R; R.n = N; R.threshold = std::numeric_limits<double>::infinity(); R.lower.assign((size_t)N * (N - 1) / 2, R.threshold);
        for (size_t r = 0; r < NE; ++r) R.lower[edge_index(EA[r], EB[r])] = EDIAM[r];
        CollapseStats st; RipsInput S = edge_collapse(R, 32, st, 0.02, 0.10);
        if (st.used) say("  [edge collapse: %zu -> %zu edges (%zu shifted), %d passes, %.3f s]\n", st.edges_before, st.edges_after, st.shifted, st.passes, st.seconds);
        else say("  [edge collapse not worth it here, abandoned after %.3f s]\n", st.seconds);
        if (!st.used) return false;
        S.vertex_birth = VB; S.threshold = std::numeric_limits<double>::infinity(); if (lists) lists_if_sparse(S);
        RipsBackend next(S, dmax); next.keep_zero_length = keep_zero_length; next.use_h1_engine = use_h1_engine;
        *this = std::move(next); return true;
    }
    template <class R, class Sink = NoSink>
    BRun<Clear> run(const R& ring, int kmin, int kmax, const Clear* cleared_in, Sink&& sink = Sink()) const {
        BRun<Clear> out; out.kmin = kmin;
        kmax = std::min(kmax, dmax);
        out.bars.assign(kmax + 1, {}); out.clear_out.assign(kmax + 1, {});
        for (int l = 0; l < R::lanes; ++l) out.moduli.push_back(ring.modulus(l));
        Clear cleared;
        if (kmin == 0) { out.bars[0] = bars0; out.clear_out[0] = tree; cleared = tree; }
        else if (cleared_in) cleared = *cleared_in;
        for (int k = std::max(1, kmin); k <= kmax; ++k) {
            if (k == 1 && use_h1_engine && (dmax == 1 || std::is_same<typename std::decay<Sink>::type, NoSink>::value)) h1_degree(ring, out, sink);
            else
                cone_degree(ring, k, k == dmax, cleared, out, sink);
            cleared = out.clear_out[k];
        }
        return out;
    }

private:
    int N = 0, WORDS = 1, dmax = 1;
    size_t NE = 0;
    long long ncone = 0;
    double links = 0;                        // common earlier neighbours, added up over the levels that are not cones
    std::vector<idx_t> BIN;
    std::vector<int32_t> RANK, EA, EB, APEX;
    std::vector<int32_t> SQ; int STR = 0;    // dmax >= 2: the ranks as a full matrix, FAR for a non-edge and on the diagonal, rows of STR
    static constexpr int32_t FAR = std::numeric_limits<int32_t>::max();
    static constexpr int BLK = 32;
    std::vector<double> EDIAM;
    std::vector<W> NB;
    std::vector<Bar> bars0;
    Clear tree;

    inline idx_t& bin(int i, int j) { return BIN[(size_t)i * (dmax + 4) + j]; }
    inline idx_t binc(int i, int j) const { return BIN[(size_t)i * (dmax + 4) + j]; }
    // sparse mode: the neighbours of v are NBV[NOFF[v] .. NOFF[v + 1]), ascending, their edges NBR (ranks)
    bool SP = false; std::vector<size_t> NOFF; std::vector<int32_t> NBV, NBR;
    std::vector<double> VB; std::vector<int32_t> VR;               // births of the vertices and their order; empty: all 0
    inline int rk(int a, int b) const {
        if (SP) {
            if (NOFF[a + 1] - NOFF[a] > NOFF[b + 1] - NOFF[b]) std::swap(a, b);
            const int32_t* lo = NBV.data() + NOFF[a]; const int32_t* hi = NBV.data() + NOFF[a + 1]; const int32_t* it = std::lower_bound(lo, hi, b);
            return it == hi || *it != b ? -1 : NBR[it - NBV.data()];
        }
        if (a < b) std::swap(a, b); return RANK[(size_t)a * (a - 1) / 2 + b];
    }
    // sparse mode: f(w, r) for the common neighbours w of the m vertices of x, ascending, r the last of the edges x - w, for r < below;
    // stops when f returns false
    template <class F> void common(const int32_t* xv, int m, int32_t below, F&& f) const {
        size_t at[32], end[32]; int s = 0;
        for (int i = 0; i < m; ++i) { at[i] = NOFF[xv[i]]; end[i] = NOFF[xv[i] + 1]; if (end[i] - at[i] < end[s] - at[s]) s = i; }
        std::swap(at[0], at[s]); std::swap(end[0], end[s]);        // the shortest list leads
        for (; at[0] < end[0]; ++at[0]) {
            const int32_t w = NBV[at[0]]; int32_t r = NBR[at[0]]; if (r >= below) continue;
            bool ok = true;
            for (int i = 1; i < m && ok; ++i) {
                while (at[i] < end[i] && NBV[at[i]] < w) ++at[i];
                if (at[i] == end[i]) return;
                ok = NBV[at[i]] == w && NBR[at[i]] < below; if (ok && NBR[at[i]] > r) r = NBR[at[i]];
            }
            if (ok && !f(w, r)) return;
        }
    }
    inline idx_t edge_index(int a, int b) const { if (a < b) std::swap(a, b); return (idx_t)a * (a - 1) / 2 + b; }
    Cell make_cell(const int32_t* v, int m, idx_t idx) const {
        Cell c; c.idx = idx; if (m == 1) { if (!VB.empty()) c.lk = (uint64_t)VR[v[0]] * 2; return c; }
        uint32_t L = level_of(v, m); int flag = 1;
        if (APEX[L] >= 0) for (int i = 0; i < m; ++i) if (v[i] == APEX[L]) flag = 0;
        c.lk = (uint64_t)L * 2 + flag; return c;
    }
    inline idx_t comb(const int32_t* v, int m) const { idx_t s = 0; for (int i = 0; i < m; ++i) s += binc(v[i], i + 1); return s; }
    void decode(idx_t idx, int m, int32_t* v) const {
        int top = N;
        for (int i = m; i >= 1; --i) {
            int lo = i - 1, hi = top - 1;
            while (lo < hi) { int mid = (lo + hi + 1) / 2; if (binc(mid, i) <= idx) lo = mid; else hi = mid - 1; }
            v[i - 1] = lo; idx -= binc(lo, i); top = lo;
        }
    }
    inline uint32_t level_of(const int32_t* v, int m) const {
        uint32_t L = 0; for (int i = 0; i < m; ++i) for (int j = i + 1; j < m; ++j) { uint32_t r = (uint32_t)rk(v[i], v[j]); if (r > L) L = r; }
        return L;
    }
    // Few edges: the common neighbours come from the bitsets, 64 vertices to a word, and only their levels are read. (Many edges: from
    // the rows of SQ, whatever the number of neighbours.) f(w), w ascending, until it returns false.
    bool THIN = false;
    template <class F> void thin_common(const int32_t* xv, int m, F&& f) const {
        const W* nb[32]; for (int i = 0; i < m; ++i) nb[i] = &NB[(size_t)xv[i] * WORDS];
        for (int t = 0; t < WORDS; ++t) {
            W x = nb[0][t] & nb[1][t]; for (int i = 2; i < m; ++i) x &= nb[i][t];
            for (; x; x &= x - 1) if (!f(t * 64 + __builtin_ctzll(x))) return;
        }
    }
    // f(w, level) for the cofacets x + w with lo <= level < hi, w ascending; xl = level of x. The levels come from the rows
    // of SQ, a block at a time (the inner loops vectorise), so vertices outside the window cost next to nothing.
    template <class F> void cofacets_in(const int32_t* xv, int m, int32_t xl, int32_t lo, int32_t hi, F&& f) const {
        if (SP) { common(xv, m, hi, [&](int w, int32_t r) { const int32_t L = std::max(r, xl); if (L >= lo && L < hi) f(w, L); return true; }); return; }
        const int32_t* row[32]; for (int i = 0; i < m; ++i) row[i] = &SQ[(size_t)xv[i] * STR];
        if (THIN) { thin_common(xv, m, [&](int w) { int32_t L = xl; for (int i = 0; i < m; ++i) L = std::max(L, row[i][w]); if (L >= lo && L < hi) f(w, L); return true; }); return; }
        int32_t lev[BLK];
        for (int w0 = 0; w0 < N; w0 += BLK) {
            level_block(row, m, xl, w0, lev);
            uint8_t hit[BLK]; for (int j = 0; j < BLK; ++j) hit[j] = (uint8_t)((lev[j] >= lo) & (lev[j] < hi));
            for (int q = 0; q < BLK; q += 8) {                       // the hits, without a branch per vertex
                uint64_t x; std::memcpy(&x, hit + q, 8);
                while (x) { const int j = q + (__builtin_ctzll(x) >> 3); x &= x - 1; f(w0 + j, lev[j]); }
            }
        }
    }
    static inline void level_block(const int32_t* const* row, int m, int32_t xl, int w0, int32_t* lev) {
        const int32_t* r0 = row[0] + w0; const int32_t* r1 = row[1] + w0;
        for (int j = 0; j < BLK; ++j) { int32_t a = r0[j] > r1[j] ? r0[j] : r1[j]; lev[j] = a > xl ? a : xl; }
        for (int i = 2; i < m; ++i) { const int32_t* r = row[i] + w0; for (int j = 0; j < BLK; ++j) lev[j] = lev[j] > r[j] ? lev[j] : r[j]; }
    }
    // the first w with x + w in the level of x, or -1
    int first_vertex(const int32_t* xv, int m, int32_t xl) const {
        const int32_t* row[32]; for (int i = 0; i < m; ++i) row[i] = &SQ[(size_t)xv[i] * STR];
        if (THIN) { int first = -1; thin_common(xv, m, [&](int w) { for (int i = 0; i < m; ++i) if (row[i][w] > xl) return true; first = w; return false; }); return first; }
        int32_t lev[BLK];
        for (int w0 = 0; w0 < N; w0 += BLK) {
            level_block(row, m, xl, w0, lev);
            int32_t any = 0; for (int j = 0; j < BLK; ++j) any |= -(int32_t)(lev[j] == xl);
            if (any) for (int j = 0; j < BLK; ++j) if (lev[j] == xl) return w0 + j;
        }
        return -1;
    }

    double listing = 0;                                          // a bound for the top-degree cells of the non-cone levels

    template <class T> struct Ent { uint64_t lk; idx_t idx; T c; };
    template <class T> struct HeapCmp {
        bool operator()(const Ent<T>& a, const Ent<T>& b) const { return a.lk != b.lk ? a.lk > b.lk : a.idx > b.idx; }
    };

    // the coboundary of mult * x, the rows of level in [lo, hi) only
    template <class R, class Heap>
    void push_cobd(const R& ring, const int32_t* xv, int m, uint32_t xl, typename R::T mult, int32_t lo, int32_t hi, Heap& h) const {
        idx_t head[33], tail[33]; head[0] = 0; tail[m] = 0; bool ready = false; int pos = 0;
        const typename R::T nm = ring.neg(mult);
        cofacets_in(xv, m, (int32_t)xl, lo, hi, [&](int w, int32_t L) {
            int ap = APEX[L], flag = 1;
            if (ap >= 0) {
                bool has = (ap == w); for (int i = 0; i < m && !has; ++i) has = xv[i] == ap;
                if (!has) return;                         // base cell: row deleted (projection lemma)
                flag = 0;
            }
            if (!ready) {                                 // colex index of x + w, w at position pos: head[pos] + C(w, pos + 1) + tail[pos]
                for (int i = 0; i < m; ++i) head[i + 1] = head[i] + binc(xv[i], i + 1);
                for (int i = m; i > 0; --i) tail[i - 1] = tail[i] + binc(xv[i - 1], i + 1);
                ready = true;
            }
            while (pos < m && xv[pos] < w) ++pos;
            h.push({(uint64_t)L * 2 + flag, head[pos] + binc(w, pos + 1) + tail[pos], (pos & 1) ? nm : mult});
        });
    }
    // first same-level cofacet of a cell in a non-cone level (increasing w = increasing colex index)
    bool first_same_level(const int32_t* xv, int m, uint32_t xl, idx_t& oidx, int& opos) const {
        int w = -1;
        if (SP) common(xv, m, (int32_t)xl + 1, [&](int x, int32_t) { w = x; return false; });
        else if (!SQ.empty()) w = first_vertex(xv, m, (int32_t)xl);
        else {                                            // H1 engine: only cell_partner and cell_birth_partner come here
            for (int x = 0; x < N && w < 0; ++x) { bool ok = true; for (int i = 0; i < m && ok; ++i) { const int r = x == xv[i] ? -1 : rk(xv[i], x); ok = r >= 0 && (uint32_t)r <= xl; } if (ok) w = x; }
        }
        if (w < 0) return false;
        int32_t tv[32]; int pos = 0; while (pos < m && xv[pos] < w) ++pos;
        for (int i = 0; i < pos; ++i) tv[i] = xv[i];
        tv[pos] = w; for (int i = pos; i < m; ++i) tv[i + 1] = xv[i];
        oidx = comb(tv, m + 1); opos = pos; return true;
    }
    // youngest same-level facet: drop the smallest vertex outside the level edge
    bool youngest_facet(const int32_t* tv, int m, uint32_t L, int32_t* fv, int& dropped) const {
        int a = EA[L], b = EB[L];
        for (int i = 0; i < m; ++i) if (tv[i] != a && tv[i] != b) {
            int j = 0; for (int q = 0; q < m; ++q) if (q != i) fv[j++] = tv[q];
            dropped = i; return true;
        }
        return false;
    }
    bool apparent_upper(const int32_t* tv, int m, uint32_t L, idx_t tidx, int32_t* fv, int& dpos) const {
        if (!youngest_facet(tv, m, L, fv, dpos)) return false;
        idx_t e; int p; if (!first_same_level(fv, m - 1, L, e, p)) return false;
        return e == tidx;
    }
    // The k-cells (k+1 vertices) of the non-cone levels, level by level, without those in an apparent pair: emit(level,
    // sorted vertices). Returns the number of cells. A cell of the level of ab is a, b and a clique c of common earlier
    // neighbours of a and b, taken here in decreasing order, and with F(c) = the common earlier neighbours of a, b and c:
    //  * its first cofacet of the same level adds w = min F(c). They are an apparent pair iff w is what the cofacet's
    //    youngest facet leaves out, its smallest vertex apart from a and b: iff c is empty or w < min c;
    //  * it is itself the first cofacet of its youngest facet, which leaves out x = min c, iff x = min F(c - x).
    template <class F>
    double stream_cells(int k, F&& emit) const {
        if (SP) return stream_sparse(k, emit);
        std::vector<W> G((size_t)N * WORDS, 0), cand((size_t)(k + 2) * WORDS), full((size_t)(k + 2) * WORDS);
        std::vector<int32_t> cur; double count = 0;
        auto lowest = [&](const W* f, const W* g) { for (int t = 0; t < WORDS; ++t) if (const W x = f[t] & g[t]) return t * 64 + __builtin_ctzll(x); return -1; };
        for (size_t r = 0; r < NE; ++r) {
            const int a = EA[r], b = EB[r];
            const W* Ga = &G[(size_t)a * WORDS]; const W* Gb = &G[(size_t)b * WORDS];
            if (APEX[r] < 0) {
                if (k == 1) { count += 1; if (lowest(Ga, Gb) < 0) { int32_t vv[2] = {std::min(a, b), std::max(a, b)}; emit((uint32_t)r, vv); } }
                else {
                    for (int t = 0; t < WORDS; ++t) cand[t] = full[t] = Ga[t] & Gb[t];
                    auto rec = [&](auto&& self, int sz) -> void {
                        const W* C = &cand[(size_t)sz * WORDS]; const W* Fc = &full[(size_t)sz * WORDS];
                        const bool last = sz == k - 2; const int first = lowest(Fc, Fc);
                        for (int t = 0; t < WORDS; ++t) {
                            W bb = C[t];
                            while (bb) {
                                const int x = t * 64 + __builtin_ctzll(bb); bb &= bb - 1;
                                const W* Gx = &G[(size_t)x * WORDS];
                                if (last) {
                                    count += 1;
                                    if (x == first) continue;
                                    const int w = lowest(Fc, Gx); if (w >= 0 && w < x) continue;
                                    int32_t vv[32]; int mm = 0; vv[mm++] = a; vv[mm++] = b; vv[mm++] = x; for (int y : cur) vv[mm++] = y;
                                    std::sort(vv, vv + mm); emit((uint32_t)r, vv); continue;
                                }
                                W* C2 = &cand[(size_t)(sz + 1) * WORDS]; W* F2 = &full[(size_t)(sz + 1) * WORDS];
                                for (int s2 = 0; s2 < WORDS; ++s2) { F2[s2] = Fc[s2] & Gx[s2]; C2[s2] = C[s2] & Gx[s2]; }
                                for (int s2 = t + 1; s2 < WORDS; ++s2) C2[s2] = 0;
                                const int rem = x & 63; C2[t] &= rem ? ((W(1) << rem) - 1) : 0;
                                cur.push_back(x); self(self, sz + 1); cur.pop_back();
                            }
                        }
                    };
                    rec(rec, 0);
                }
            }
            G[(size_t)a * WORDS + (b >> 6)] |= W(1) << (b & 63); G[(size_t)b * WORDS + (a >> 6)] |= W(1) << (a & 63);
        }
        return count;
    }

    // the same from the neighbour lists; the candidates for the next x are the elements of F(c) below min c
    template <class F>
    double stream_sparse(int k, F&& emit) const {
        std::vector<std::vector<int32_t>> full(k + 2); std::vector<int32_t> cur; double count = 0;
        for (size_t r = 0; r < NE; ++r) {
            if (APEX[r] >= 0) continue;
            const int32_t e[2] = {EA[r], EB[r]}; const int32_t rr = (int32_t)r;
            if (k == 1) {
                bool any = false; common(e, 2, rr, [&](int, int32_t) { any = true; return false; }); count += 1;
                if (!any) { int32_t vv[2] = {std::min(e[0], e[1]), std::max(e[0], e[1])}; emit((uint32_t)r, vv); }
                continue;
            }
            full[0].clear(); common(e, 2, rr, [&](int w, int32_t) { full[0].push_back(w); return true; });
            auto rec = [&](auto&& self, int sz, int32_t top) -> void {
                const std::vector<int32_t>& Fc = full[sz]; const bool last = sz == k - 2;
                for (int32_t x : Fc) {
                    if (x >= top) break;
                    size_t q = NOFF[x]; const size_t end = NOFF[x + 1];
                    auto adjacent = [&](int32_t w) { while (q < end && NBV[q] < w) ++q; return q < end && NBV[q] == w && NBR[q] < rr; };   // w ascending
                    if (last) {
                        count += 1;
                        if (x == Fc[0]) continue;
                        bool lower = false; for (int32_t w : Fc) { if (w >= x) break; if (adjacent(w)) { lower = true; break; } }
                        if (lower) continue;
                        int32_t vv[32]; int mm = 0; vv[mm++] = e[0]; vv[mm++] = e[1]; vv[mm++] = x; for (int32_t y : cur) vv[mm++] = y;
                        std::sort(vv, vv + mm); emit((uint32_t)r, vv); continue;
                    }
                    full[sz + 1].clear(); for (int32_t w : Fc) if (adjacent(w)) full[sz + 1].push_back(w);
                    cur.push_back(x); self(self, sz + 1, x); cur.pop_back();
                }
            };
            if (!full[0].empty()) rec(rec, 0, FAR);
        }
        return count;
    }

    // add up equal cells of a chain and drop zeros; verts has mk vertices per cell
    template <class R>
    static void merge_chain(const R& ring, int mk, std::vector<std::pair<idx_t, typename R::T>>& c, std::vector<int32_t>& verts, std::vector<int32_t>& order) {
        const size_t n = c.size(); if (n < 2) return;
        order.resize(n); for (size_t i = 0; i < n; ++i) order[i] = (int32_t)i;
        std::sort(order.begin(), order.end(), [&](int32_t x, int32_t y) { return c[x].first < c[y].first; });
        std::vector<std::pair<idx_t, typename R::T>> d; std::vector<int32_t> w; d.reserve(n); w.reserve(n * mk);
        for (size_t a = 0; a < n;) {
            const int32_t i = order[a]; typename R::T s = c[i].second;
            for (++a; a < n && c[order[a]].first == c[i].first; ++a) s = ring.add(s, c[order[a]].second);
            if (!ring.is_zero(s)) { d.push_back({c[i].first, s}); w.insert(w.end(), &verts[(size_t)i * mk], &verts[(size_t)i * mk] + mk); }
        }
        c.swap(d); verts.swap(w);
    }
    // ---- degree 2: a long column by a table ---------------------------------------------------------------------------
    template <class R> size_t row_bytes() const { return (size_t)WORDS * (std::is_same<R, GF2>::value ? 8 : 64); }
    // operations (roughly nanoseconds) of a sweep from level r on
    template <class R> double sweep_cost(size_t r) const {
        const double w = row_bytes<R>() / 32.0;
        return 3000 + (double)(NE - r) * (25 + 2 * w) + (double)(NE - r) / (double)NE * links * (15 + 3 * w);
    }
    // Continues the reduction of a column from level r0 on, later than the column's own: the chain (wv, wverts) has a coboundary that
    // vanishes before r0. Its cells of level r0 are dropped: cells of later levels than its own may be added to a column at
    // will, and the table chooses them anew. Returns 1 with the pivot in piv, 0 if there is none, -1 if a value does not fit the
    // table (then nothing has changed). With a pivot the reduced chain is left
    // in wv, or in 'tables' when the table is smaller; with 'list' always in wv, and without a pivot too.
    struct NoTable {};
    template <class R> struct Tables {
        typedef std::unique_ptr<typename std::conditional<HasTable<R>::value, CocycleTable<R>, NoTable>::type> Ptr; Ptr spare;       // memory for the next sweep
        std::unordered_map<int, std::pair<Ptr, int32_t>> of; size_t bytes = 0;   // column -> table, last level
        std::vector<W> G; std::vector<int8_t> B; int32_t upto = 0;
        std::unordered_map<int, std::vector<std::array<int32_t, 3>>> cells; size_t decoded = 0; };                          // the neighbours by edges before 'upto', as bits and (not for F_2) as bytes; vertices of the cells of chains
    // the triangles of a cochain kept as a table: g(sorted vertices, coefficient), until g returns false
    template <class R, class F> bool each_cell(const R& ring, const CocycleTable<R>& f, int32_t last, F&& g) const {
        bool go = true;
        for (int32_t r = 0; r <= last && go; ++r) {
            const int a = std::min(EA[r], EB[r]), b = std::max(EA[r], EB[r]);
            f.row(r, a, b, [&](int x, int c) {
                int32_t v[3] = {std::min(a, x), x < a ? a : std::min(b, x), std::max(b, x)};
                const typename R::T t = ring.from_int(x > a && x < b ? -c : c); if (go && !ring.is_zero(t)) go = g(v, t);
            });
        }
        return go;
    }
    template <class R, class F> bool each_cell(const R& ring, const Tables<R>& tables, int column, F&& g) const { const auto it = tables.of.find(column); return it == tables.of.end() || each_cell(ring, *it->second.first, it->second.second, g); }

    template <class R, class Pivots, class Cols, class Chains>
    int sweep(const R& ring, std::vector<std::pair<idx_t, typename R::T>>& wv, std::vector<int32_t>& wverts, int32_t r0, const Pivots& pivot_of, const Cols& cols, const Chains& V, Tables<R>& tables, int column, Ent<typename R::T>& pivot, long long& additions, double& cost, bool list) const {
        typedef typename R::T T; typedef Ent<T> E; E piv = pivot;
        if (!tables.spare) tables.spare.reset(new CocycleTable<R>(ring, NE, WORDS, SQ.data(), STR)); else tables.spare->clear();
        CocycleTable<R>& f = *tables.spare; if (!f.ok()) return -1;
        for (size_t i = 0; i < wv.size(); ++i) { const int32_t* v = &wverts[3 * i]; if ((int32_t)level_of(v, 3) < r0 && !f.add(v[0], v[1], v[2], SQ[(size_t)v[0] * STR + v[1]], SQ[(size_t)v[0] * STR + v[2]], SQ[(size_t)v[1] * STR + v[2]], wv[i].second)) return -1; }
        constexpr bool BYTES = !std::is_same<R, GF2>::value; const size_t LINE = (size_t)WORDS * 64;
        std::vector<W>& G = tables.G; std::vector<int8_t>& B = tables.B; std::vector<W> L(WORDS); int32_t& upto = tables.upto;
        if (G.empty()) { G.assign((size_t)N * WORDS, 0); if (BYTES) B.assign(N * LINE, 0); }
        auto flip = [&](size_t r) {                                    // the edge r comes in, or goes out again
            const int a = EA[r], b = EB[r]; G[(size_t)a * WORDS + (b >> 6)] ^= W(1) << (b & 63); G[(size_t)b * WORDS + (a >> 6)] ^= W(1) << (a & 63);
            if (BYTES) { B[a * LINE + b] ^= -1; B[b * LINE + a] ^= -1; }
        };
        while (upto > r0) flip((size_t)--upto);
        while (upto < r0) flip((size_t)upto++);
        bool found = false; int32_t last = (int32_t)NE - 1; double ops = 0; const double w = row_bytes<R>() / 32.0;
        std::priority_queue<E, std::vector<E>, HeapCmp<T>> h;
        for (int32_t r = r0; r < (int32_t)NE && !found; ++r) {
            const int a = std::min(EA[r], EB[r]), b = std::max(EA[r], EB[r]); const W* Ga = &G[(size_t)a * WORDS]; const W* Gb = &G[(size_t)b * WORDS];
            for (int t = 0; t < WORDS; ++t) L[t] = Ga[t] & Gb[t];
            ops += 25 + 2 * w;
            if (APEX[r] >= 0) { if (!f.cone(a, b, APEX[r], L.data())) return -1; }
            else {
                bool fits; if (!f.link(a, b, L.data(), G.data(), B.data(), fits)) return -1;
                { double q = 0; for (int t = 0; t < WORDS; ++t) q += __builtin_popcountll(L[t]); ops += q * (15 + 3 * w); }
                while (!fits) {                                        // the elimination, on the rows of this level
                    h = std::priority_queue<E, std::vector<E>, HeapCmp<T>>(); size_t hits = 0;
                    f.misfits(a, b, L.data(), G.data(), [&](int x, int y, int c) {      // x < y, a < b
                            int32_t v[4] = {a, b, x, y}; bool odd = false; for (int i = 1; i < 4; ++i) for (int q = i; q > 0 && v[q] < v[q - 1]; --q) { std::swap(v[q], v[q - 1]); odd = !odd; }
                            const T t = ring.from_int(odd ? -c : c); if (!ring.is_zero(t)) { h.push({(uint64_t)r * 2 + 1, comb(v, 4), t}); ++hits; }
                        });
                    fits = true;
                    while (true) {
                        bool some = false;
                        while (!h.empty()) { E t = h.top(); h.pop(); while (!h.empty() && h.top().idx == t.idx) { t.c = ring.add(t.c, h.top().c); h.pop(); } if (!ring.is_zero(t.c)) { piv = t; some = true; break; } }
                        if (!some) break;
                        const auto it = pivot_of.find(piv.idx);
                        if (it != pivot_of.end()) {                    // add a younger column: the table changes at earlier levels
                            const int i = it->second.first; const T factor = ring.neg(ring.mul(piv.c, it->second.second)); ++additions;
                            auto plus = [&](const int32_t* v, const T& c) {
                                const int32_t e = SQ[(size_t)v[0] * STR + v[1]], g = SQ[(size_t)v[0] * STR + v[2]], q = SQ[(size_t)v[1] * STR + v[2]]; if (e < r && g < r && q < r) return f.add(v[0], v[1], v[2], e, g, q, c);
                                const int x = v[0] != a && v[0] != b ? v[0] : v[1] != a && v[1] != b ? v[1] : v[2]; f.changed(); return f.shift(x, x > a && x < b ? ring.neg(c) : c);
                            };
                            int32_t u[4]; decode(cols[i].idx, 3, u); if (!plus(u, factor)) return -1;
                            const auto vt = V.find(i); if (vt != V.end()) { 
                                const auto& chain = vt->second; auto& cells = tables.cells[i];
                                if (cells.empty() && (tables.decoded + chain.size()) * sizeof(cells[0]) <= table_limit / 8) { tables.decoded += chain.size(); cells.resize(chain.size()); for (size_t q = 0; q < chain.size(); ++q) decode(chain[q].first, 3, cells[q].data()); }
                                for (size_t q = 0; q < chain.size(); ++q) { const int32_t* v = u; if (cells.empty()) decode(chain[q].first, 3, u); else v = cells[q].data(); if (!plus(v, ring.mul(factor, chain[q].second))) return -1; }
                                ops += 10.0 * (double)chain.size(); }
                            else if (!each_cell(ring, tables, i, [&](const int32_t* v, const T& c) { return comb(v, 3) == cols[i].idx || plus(v, ring.mul(factor, c)); })) return -1;
                            fits = false; break;
                        }
                        int32_t tv[32], fv[32]; int dp; decode(piv.idx, 4, tv);
                        if (apparent_upper(tv, 4, (uint32_t)r, piv.idx, fv, dp)) {
                            const T c = ring.neg((dp & 1) ? ring.neg(piv.c) : piv.c); const int x = fv[0] != a && fv[0] != b ? fv[0] : fv[1] != a && fv[1] != b ? fv[1] : fv[2];
                            f.changed(); if (!f.shift(x, x > a && x < b ? ring.neg(c) : c)) return -1;
                            const size_t before = h.size(); h.push(piv); push_cobd(ring, fv, 3, (uint32_t)r, c, r, r + 1, h); hits += h.size() - before; continue;
                        }
                        found = true; last = r; break;
                    }
                    ops += 45.0 * (double)hits;
                    if (found) break;
                }
            }
            if (!f.store(r, a, b, L.data())) return -1;
            flip((size_t)r); upto = r + 1; if (ops > 1e6) { cost += ops; ops = 0; }
        }
        cost += ops; pivot = piv;
        if (!found && !list) return 0;
        wv.clear(); wverts.clear();
        const size_t bytes = NE * row_bytes<R>();
        if (!list && (double)(f.cells() * sizeof(wv[0])) > table_keep * (double)bytes && tables.bytes + bytes <= table_limit) { tables.of[column] = {std::move(tables.spare), last}; tables.bytes += bytes; return 1; }
        each_cell(ring, f, last, [&](const int32_t* v, const T& t) { wv.push_back({comb(v, 3), t}); if (list) wverts.insert(wverts.end(), v, v + 3); return true; });
        return found ? 1 : 0;
    }

    // Labels of k-cells by colex index, 0 where nothing was stored.
    struct AllLabels {                                                 // an array over every possible cell
        int32_t* p; explicit AllLabels(long double n) : p((int32_t*)std::calloc((size_t)n, sizeof(int32_t))) { if (!p) throw std::bad_alloc(); }
        AllLabels(const AllLabels&) = delete; AllLabels& operator=(const AllLabels&) = delete; ~AllLabels() { std::free(p); }
        int32_t get(idx_t c) const { return p[c]; }
        int32_t& at(idx_t c) { return p[c]; }
        size_t bytes() const { return 0; }                             // the caller has made sure that it fits
    };
    struct PagedLabels {                                               // pages of 32 labels, found through a hash table (linear probing)
        std::vector<int32_t> data; std::vector<uint64_t> key; std::vector<uint32_t> page; size_t used = 0; int shift;
        explicit PagedLabels(long double) : data(32, 0), key((size_t)1 << 6, 0), page((size_t)1 << 6, 0), shift(64 - 6) {}      // page 0 stays empty
        size_t slot(uint64_t h) const { size_t i = (h * 0x9E3779B97F4A7C15ull) >> shift; while (key[i] && key[i] != h) i = (i + 1) & (key.size() - 1); return i; }
        int32_t get(idx_t c) const { return data[(size_t)page[slot(((uint64_t)c >> 5) + 1)] * 32 + (c & 31)]; }
        int32_t& at(idx_t c) {                                         // the reference holds until the next call
            size_t i = slot(((uint64_t)c >> 5) + 1);
            if (!key[i]) {
                if (2 * ++used > key.size()) { grow(); i = slot(((uint64_t)c >> 5) + 1); }
                key[i] = ((uint64_t)c >> 5) + 1; page[i] = (uint32_t)used; data.resize(data.size() + 32, 0);
            }
            return data[(size_t)page[i] * 32 + (c & 31)];
        }
        void grow() {
            std::vector<uint64_t> k0(2 * key.size(), 0); std::vector<uint32_t> p0(2 * page.size(), 0); k0.swap(key); p0.swap(page); --shift;
            for (size_t j = 0; j < k0.size(); ++j) if (k0[j]) { const size_t i = slot(k0[j]); key[i] = k0[j]; page[i] = p0[j]; }
        }
        size_t bytes() const { return data.capacity() * 4 + key.size() * 12; }
    };
    // ---- degree k >= 2 in one pass over the levels, following all live classes at once (live_labels.hpp) ---------------------
    // F(s), for a k-cell s, is its label. A cycle has the class sum F, so the boundary of every (k+1)-cell must have the sum 0.
    // At the level of ab, with link L, the new k-cells are ab + s, s a clique of k - 1 vertices of L, in colex order:
    //  * if some w before s in L is adjacent to all of s, take the first: the relation of ab + s + w defines F (an apparent pair);
    //  * if s is s' + w for the first w of s', or was cleared, it is the death of a (k-1)-class, and F = 0;
    //  * otherwise a class is born, and F is this class.
    // Of the (k+1)-cells ab + s + y only those need to be checked for which no w before y is adjacent to all: the relation of any other
    // follows from smaller ones in the level, by the boundary of the (k+2)-cell with w. A relation that is not 0 kills its youngest class.
    // At a cone level with apex z only F(ab + s) = +-F(az + s) -+ F(bz + s) is left. These are the pairs of cone_degree, and the same
    // pivots up to sign. births: its columns, by level and index.
    // Store: an array over all possible k-cells, or pages for those that occur. Returns false if the labels outgrow pass_limit.
    template <class Store, class R>
    bool live_degree(const R& ring, int k, const std::vector<std::pair<uint32_t, idx_t>>& births, BRun<Clear>& out) const {
        typedef typename R::T T; const int m = k + 2;                  // the vertices of a (k+1)-cell
        long double total = 1; for (int j = 0; j < k + 1; ++j) total = total * (N - j) / (j + 1);
        Store F(total);
        LiveLabels<R> labels(ring); std::vector<size_t> born; size_t next = 0; Clear deaths;
        // Bitsets that say where a label may be nonzero. TRI[xy]: the vertices of cells containing xy; ACT[x]: the same for x. They are
        // supersets, renewed now and then. ON[x] and ON0: the same for the cells of the present level, without a and b.
        std::vector<W> G((size_t)N * WORDS, 0), ACT((size_t)N * WORDS, 0), TRI(NE * WORDS, 0), ON((size_t)N * WORDS, 0), ON0(WORDS, 0);
        struct Depth { W *full, *cand, *ta, *tb, *one; }; std::vector<W> room((size_t)(k + 1) * 5 * WORDS, 0); std::vector<Depth> D;
        for (int d = 0; d <= k; ++d) { W* p = &room[(size_t)d * 5 * WORDS]; D.push_back({p, p + WORDS, p + 2 * WORDS, p + 3 * WORDS, p + 4 * WORDS}); }
        int32_t t[34]; std::pair<int32_t, bool> face[34]; int32_t x[34], due[34]; int a = 0, b = 0, t0 = 0, t1 = 0; uint32_t r = 0; bool birth = false;
        std::vector<idx_t> fresh, stored; double work = 0, renewed = 0; size_t kills = 0, sweep_at = pass_limit / 64;
        auto lowest = [&](const W* f, const W* g) { for (int i = t0; i < t1; ++i) if (const W q = f[i] & g[i]) return i * 64 + __builtin_ctzll(q); return -1; };
        auto bit = [](const W* f, int v) { return (f[v >> 6] >> (v & 63) & 1) != 0; };
        auto put = [](W* f, int v) { f[v >> 6] |= W(1) << (v & 63); };
        // the next birth, if it is in this level: due = its vertices other than a and b, descending
        auto advance = [&]() {
            birth = next < births.size() && births[next].first == r; if (!birth) return;
            int32_t v[34]; decode(births[next].second, k + 1, v); int n = 0; for (int i = k; i >= 0; --i) if (v[i] != a && v[i] != b) due[n++] = v[i];
        };
        auto due_in = [&](int n) { if (!birth) return false; for (int i = 0; i < n; ++i) if (due[i] != x[i]) return false; return true; };
        // t = the cell ab + x[0..n) + w, sorted; returns the position of w. face[i]: the label of the face without t[i], and its sign
        auto faces = [&](int n, int w) {
            int q = 0; for (int i = n; i-- > 0;) t[q++] = x[i];        // x descends
            for (int v : {w, a, b}) { int i = q++; while (i > 0 && t[i - 1] > v) { t[i] = t[i - 1]; --i; } t[i] = v; }
            idx_t head = 0, tail = 0; for (int i = 1; i < m; ++i) tail += binc(t[i], i);
            int pos = 0; work += 25;
            for (int i = 0; i < m; ++i) { face[i] = {F.get(head + tail), (i & 1) != 0}; if (t[i] == w) pos = i; head += binc(t[i], i + 1); if (i + 1 < m) tail -= binc(t[i + 1], i + 1); }
            return pos;
        };
        auto set = [&](int n, int32_t label) {                         // F(ab + x[0..n)) = label
            int q = 0; for (int i = n; i-- > 0;) t[q++] = x[i];
            for (int v : {a, b}) { int i = q++; while (i > 0 && t[i - 1] > v) { t[i] = t[i - 1]; --i; } t[i] = v; }
            const idx_t c = comb(t, k + 1); F.at(c) = label; fresh.push_back(c);
            for (int i = 0; i < n; ++i) { put(ON0.data(), x[i]); for (int j = 0; j < n; ++j) if (j != i) put(&ON[(size_t)x[i] * WORDS], x[j]); }
        };
        auto mark = [&](idx_t c) {                                     // F(c) != 0 is known to the later levels
            decode(c, k + 1, t);
            for (int i = 0; i <= k; ++i) { W* A = &ACT[(size_t)t[i] * WORDS]; for (int j = 0; j <= k; ++j) if (j != i) put(A, t[j]); for (int j = 0; j < i; ++j) { W* T3 = &TRI[(size_t)SQ[(size_t)t[i] * STR + t[j]] * WORDS]; for (int q = 0; q <= k; ++q) put(T3, t[q]); } }
        };
        auto define = [&](int n, int w) {                              // from the relation of ab + x + w
            const int pos = faces(n, w); face[pos] = {0, false}; bool any = false; for (int i = 0; i < m; ++i) any |= face[i].first != 0;
            if (!any || !labels.add(face, m)) return false;
            if (!(pos & 1)) labels.negate();
            set(n, labels.label()); return true;
        };
        auto check = [&](int n, int w) {
            faces(n, w); bool any = false; for (int i = 0; i < m; ++i) any |= face[i].first != 0;
            if (!any || !labels.add(face, m)) return;
            const auto y = labels.youngest(); const auto& g = births[born[(size_t)y.first]]; const T cg = y.second; ++out.additions; ++kills;
            const double bd = EDIAM[g.first], dd = EDIAM[r]; const idx_t cell = comb(t, m);
            if (ring.partly_zero(cg)) out.unlucky = true;
            if (!ring.is_pm1(cg)) { Pivot pv; pv.k = k; pv.key = g.second; pv.birth = bd; pv.death = dd; ring.store(cg, pv); out.nonunit.push_back(std::move(pv)); }
            if (dd > bd) out.bars[k].push_back({bd, dd});
            if (k < dmax) deaths.push_back(cell);
            if (pairs) pairs->finite[k][g.second] = cell;
            labels.kill(y.first, cg);
        };
        // x[n - 1] has been chosen: the sets of depth n
        auto descend = [&](int n) {
            const int v = x[n - 1]; const Depth& p = D[(size_t)n - 1]; const Depth& d = D[(size_t)n];
            const W* Gv = &G[(size_t)v * WORDS]; const W* A = &TRI[(size_t)SQ[(size_t)a * STR + v] * WORDS]; const W* B = &TRI[(size_t)SQ[(size_t)b * STR + v] * WORDS]; W any = 0;
            for (int j = t0; j < t1; ++j) {
                W all = ON0[j], one = 0; for (int i = 0; i < n; ++i) { const W o = ON[(size_t)x[i] * WORDS + j]; one = (one & o) | all; all &= o; }      // afresh: cells are added all the time
                d.full[j] = p.full[j] & Gv[j]; d.ta[j] = p.ta[j] & A[j]; d.tb[j] = p.tb[j] & B[j]; d.one[j] = one; any |= d.full[j] & (d.ta[j] | d.tb[j] | one);
            }
            work += 5 + 0.7 * (t1 - t0); return any != 0;
        };
        auto cell = [&](int n) {                                       // the k-cell ab + x[0..n), n = k - 1
            const bool some = descend(n), mine = due_in(n); if (!some && !mine) return;
            const Depth& d = D[(size_t)n]; const int last = x[n - 1], w = lowest(d.full, d.full); bool on = false;
            if (mine) { born.push_back(next++); set(n, labels.born()); on = true; advance(); }
            else if (w >= 0 && w < last && (bit(d.ta, w) || bit(d.tb, w) || bit(d.one, w))) on = define(n, w);
            if (w < 0 || w >= last) return;
            const W* Gw = &G[(size_t)w * WORDS];
            for (int i = t0; i <= last >> 6; ++i) {
                W q = d.full[i] & ~Gw[i]; if (!on) q &= d.ta[i] | d.tb[i] | d.one[i];
                if (i == last >> 6) q &= (W(1) << (last & 63)) - 1;
                for (; q; q &= q - 1) { const int y = i * 64 + __builtin_ctzll(q); if (y == w) continue; const int l = lowest(d.full, &G[(size_t)y * WORDS]); work += 3; if (l < 0 || l > y) check(n, y); }
            }
        };
        auto rec = [&](auto&& self, int n) -> void {                   // x[0..n) chosen; cand: what may come next, full: all common neighbours
            const Depth& p = D[(size_t)n]; const Depth& d = D[(size_t)n + 1];
            for (int i = t0; i < t1; ++i) for (W q = p.cand[i]; q; q &= q - 1) {
                const int v = i * 64 + __builtin_ctzll(q); x[n] = v;
                if (n + 1 == k - 1) { cell(n + 1); continue; }
                if (!descend(n + 1) && !due_in(n + 1)) continue;
                for (int j = t0; j < t1; ++j) d.cand[j] = j < i ? p.cand[j] & d.full[j] : 0;
                d.cand[i] = p.cand[i] & d.full[i] & ((W(1) << (v & 63)) - 1); self(self, n + 1);
            }
        };
        // a cone level: ab + x from az + x and bz + x; here every vertex of x lies in ta, or every one in tb
        auto cone = [&](auto&& self, int n, int z) -> void {
            const Depth& p = D[(size_t)n]; const Depth& d = D[(size_t)n + 1];
            for (int i = t0; i < t1; ++i) for (W q = p.cand[i]; q; q &= q - 1) {
                const int v = i * 64 + __builtin_ctzll(q); x[n] = v; if (n + 1 == k - 1) { define(n + 1, z); continue; }
                const W* Gv = &G[(size_t)v * WORDS]; const W* A = &TRI[(size_t)SQ[(size_t)a * STR + v] * WORDS]; const W* B = &TRI[(size_t)SQ[(size_t)b * STR + v] * WORDS];
                for (int j = t0; j < t1; ++j) { d.ta[j] = p.ta[j] & A[j]; d.tb[j] = p.tb[j] & B[j]; d.cand[j] = j < i ? p.cand[j] & Gv[j] & (d.ta[j] | d.tb[j]) : 0; }
                d.cand[i] = p.cand[i] & Gv[i] & (d.ta[i] | d.tb[i]) & ((W(1) << (v & 63)) - 1); work += 5 + 0.7 * (t1 - t0); self(self, n + 1, z);
            }
        };
        for (r = 0; r < NE; ++r) {
            if (labels.bytes() > sweep_at) {                           // labels that no cell has any more
                labels.start(); for (idx_t c : stored) { int32_t& l = F.at(c); if ((l = labels.now(l))) labels.keep(l); }
                labels.finish(); sweep_at = std::max(sweep_at, 2 * labels.bytes());
            }
            if (F.bytes() + labels.bytes() > pass_limit) return false;
            a = std::min(EA[r], EB[r]); b = std::max(EA[r], EB[r]); const W* Ga = &G[(size_t)a * WORDS]; const W* Gb = &G[(size_t)b * WORDS]; const W* Aa = &ACT[(size_t)a * WORDS]; const W* Ab = &ACT[(size_t)b * WORDS];
            const Depth& d = D[0]; for (int i = 0; i < WORDS; ++i) d.full[i] = Ga[i] & Gb[i];
            t0 = 0; t1 = WORDS; while (t1 > 0 && !d.full[t1 - 1]) --t1;
            while (t0 < t1 && !d.full[t0]) ++t0;
            work += 10 + WORDS; W any = 0;
            if (const int z = APEX[r]; z >= 0) {
                const W* Ta = &TRI[(size_t)SQ[(size_t)a * STR + z] * WORDS]; const W* Tb = &TRI[(size_t)SQ[(size_t)b * STR + z] * WORDS];
                for (int i = t0; i < t1; ++i) { d.ta[i] = Ta[i]; d.tb[i] = Tb[i]; any |= d.cand[i] = d.full[i] & (Ta[i] | Tb[i]); }
                if (any) { d.cand[z >> 6] &= ~(W(1) << (z & 63)); cone(cone, 0, z); }
            } else if (t0 < t1) {
                advance(); for (int i = t0; i < t1; ++i) { d.cand[i] = d.full[i]; d.ta[i] = Aa[i]; d.tb[i] = Ab[i]; any |= d.full[i] & (Aa[i] | Ab[i]); }
                if (any || birth) rec(rec, 0);
            }
            G[(size_t)a * WORDS + (b >> 6)] |= W(1) << (b & 63); G[(size_t)b * WORDS + (a >> 6)] |= W(1) << (a & 63);
            for (idx_t c : fresh) {
                decode(c, k + 1, t); for (int i = 0; i <= k; ++i) for (int j = 0; j < WORDS; ++j) ON[(size_t)t[i] * WORDS + j] = 0;
                int32_t& l = F.at(c); if ((l = labels.now(l))) { stored.push_back(c); mark(c); }
            }
            if (!fresh.empty()) { fresh.clear(); std::fill(ON0.begin(), ON0.end(), 0); }
            if (kills > 8 && work - renewed > 200.0 * (double)stored.size() + 5.0 * (double)TRI.size()) {
                std::fill(ACT.begin(), ACT.end(), 0); std::fill(TRI.begin(), TRI.end(), 0); size_t o = 0;
                for (idx_t c : stored) { int32_t& l = F.at(c); if ((l = labels.now(l))) { stored[o++] = c; mark(c); } }
                stored.resize(o); renewed = work; kills = 0;
            }
        }
        const double INF = std::numeric_limits<double>::infinity();
        labels.each_alive([&](int32_t g) { const auto& c = births[born[(size_t)g]]; out.bars[k].push_back({EDIAM[c.first], INF}); if (pairs) pairs->essential[k].push_back(c.second); });
        std::sort(out.bars[k].begin(), out.bars[k].end()); std::sort(deaths.begin(), deaths.end()); out.clear_out[k] = std::move(deaths); return true;
    }

    template <class R, class Sink>
    void cone_degree(const R& ring, int k, bool top, const Clear& cleared, BRun<Clear>& out, Sink&& sink) const {
        typedef typename R::T T;
        typedef Ent<T> E;
        typedef std::priority_queue<E, std::vector<E>, HeapCmp<T>> Heap;
        const T ONE = ring.one(), MONE = ring.neg(ring.one());
        auto pm = [&](int s) { return s ? MONE : ONE; };
        int mk = k + 1;
        std::vector<std::pair<idx_t, T>> wv; std::vector<int32_t> wverts, order;      // a chain, and the vertices of its cells
        const double SCAN = 100 + 0.3 * N * mk, HIT = 45;                   // operations, roughly nanoseconds
        const int64_t first_width = std::max<int64_t>(8, (int64_t)NE / 128);
        struct Col { uint32_t lvl; idx_t idx; };
        std::vector<Col> cols;
        const double streamed = stream_cells(k, [&](uint32_t lvl, const int32_t* cv) {
            const idx_t ci = comb(cv, mk);
            if (!std::binary_search(cleared.begin(), cleared.end(), ci)) cols.push_back({lvl, ci});
        });
        std::sort(cols.begin(), cols.end(), [](const Col& x, const Col& y) { return x.lvl != y.lvl ? x.lvl > y.lvl : x.idx > y.idx; });
        out.columns += (long long)cols.size();
        // the matrix reduced here has at most `streamed` columns, and every row (a (k+1)-cell) has at most k+2
        // entries +-1: every minor is at most (k+2)^(s/2) in absolute value, s <= streamed
        out.note_bound(k, streamed * 0.5 * std::log2((double)k + 2), streamed);
        std::unordered_map<idx_t, std::pair<int, T>> pivot_of;           // pivot cell -> (column, inverse pivot coeff)
        std::unordered_map<int, std::vector<std::pair<idx_t, T>>> V; Tables<R> tables;      // chains, as lists or as tables
        Clear next_cleared;
        const double INF = std::numeric_limits<double>::infinity();
        constexpr bool NOSINK = std::is_same<typename std::decay<Sink>::type, NoSink>::value;
        double all = 0; bool may_pass = NOSINK && k >= 2 && !SP; double pass = streamed * (20 + 6 * WORDS) + (double)NE * (60 + 40 * WORDS);
        bool all_labels = true;                                        // room for a label of every possible cell; otherwise pages for those met
        if (may_pass) { long double c = 4; for (int i = 0; i <= k; ++i) c = c * (N - i) / (i + 1); const long double sets = 8.0L * (NE + 2 * N) * WORDS;
            all_labels = c + sets <= (long double)pass_limit; may_pass = sets <= (long double)pass_limit;
            // the labels lie scattered over c bytes of fresh memory: a page fault for each page met, about min(pages, cells) of them
            const double pages = (double)c / 4096; pass += 400 * pages * -std::expm1(-streamed / std::max(1.0, pages)); }
        pass *= pass_after;
        const size_t h_max = pass_limit / (8 * sizeof(E));             // entries of one working column; beyond, the pass is the better choice whatever it costs
        const size_t units_before = out.nonunit.size(); const bool unlucky_before = out.unlucky; const long long additions_before = out.additions;
        auto reset = [&]() {
            { decltype(pivot_of) p; p.swap(pivot_of); decltype(V) v; v.swap(V); Tables<R> t; std::swap(t, tables); } next_cleared.clear();
            out.bars[k].clear(); out.nonunit.erase(out.nonunit.begin() + (std::ptrdiff_t)units_before, out.nonunit.end()); out.unlucky = unlucky_before; out.additions = additions_before;
            if (pairs) { pairs->finite[k].clear(); pairs->essential[k].clear(); }
        };
        auto change = [&]() {                                          // give up the columns: one pass from the start
            std::vector<std::pair<uint32_t, idx_t>> births(cols.size()); for (size_t i = 0; i < cols.size(); ++i) births[cols.size() - 1 - i] = {cols[i].lvl, cols[i].idx};
            reset();
            if (all_labels ? live_degree<AllLabels>(ring, k, births, out) : live_degree<PagedLabels>(ring, k, births, out)) return true;
            reset(); may_pass = false; return false;                   // too much memory: columns after all
        };
        for (size_t j = 0; j < cols.size(); ++j) {
            if (may_pass && all > pass) { if (change()) return; j = 0; }
            double bd = EDIAM[cols[j].lvl];
            int32_t cv[32]; decode(cols[j].idx, mk, cv);
            {   // emergent pair: the first same-level cofacet is not yet a pivot and not apparent
                idx_t e0; int p0;
                if (first_same_level(cv, mk, cols[j].lvl, e0, p0)) {
                    int32_t tv[32], fv[32]; int dp; decode(e0, mk + 1, tv);
                    if (!pivot_of.count(e0) && !apparent_upper(tv, mk + 1, cols[j].lvl, e0, fv, dp)) {
                        pivot_of[e0] = {(int)j, pm(p0 & 1)};          // coefficient +-1 is its own inverse
                        if (!top) next_cleared.push_back(e0);
                        if (pairs) pairs->finite[k][cols[j].idx] = e0;
                        continue;
                    }
                }
            }
            // The working column, by levels: its entries only ever move up, so the coboundary of the chain wv is generated
            // for one window [lo, hi) of levels at a time, and most of it, beyond the pivot, never.
            Heap h; wv.clear(); wverts.clear(); size_t scans = 0, hits = 0;
            int32_t lo = (int32_t)cols[j].lvl, hi = lo; int64_t width = first_width;
            auto add_cell = [&](const int32_t* v, idx_t cidx, T fac) {
                const uint32_t L = level_of(v, mk);
                wv.push_back({cidx, fac}); wverts.insert(wverts.end(), v, v + mk);
                const size_t before = h.size(); push_cobd(ring, v, mk, L, fac, lo, hi, h); ++scans; hits += h.size() - before;
            };
            add_cell(cv, cols[j].idx, ONE);
            E piv; bool found = false, again = false, swept = false, may_sweep = HasTable<R>::value && k == 2 && !SP && NE * row_bytes<R>() <= table_limit; double cost = 0;
            while (true) {
                if (may_pass && (all > pass || h.size() > h_max)) { if (change()) return; again = true; break; }
                found = false; const double ops = 60 + SCAN * scans + HIT * hits; cost += ops; all += ops; scans = hits = 0;
                while (!h.empty()) {
                    E t = h.top(); h.pop();
                    T c = t.c;
                    while (!h.empty() && h.top().idx == t.idx && h.top().lk == t.lk) { c = ring.add(c, h.top().c); h.pop(); }
                    if (!ring.is_zero(c)) { t.c = c; piv = t; found = true; break; }
                }
                if (!found) {                                          // the next window
                    if (hi >= (int32_t)NE) break;
                    merge_chain(ring, mk, wv, wverts, order);
                    lo = hi; hi = (int32_t)std::min<int64_t>((int64_t)NE, (int64_t)hi + width); width *= 2; scans += wv.size(); hits += wv.size();
                    for (size_t i = 0; i < wv.size() && !(may_pass && h.size() > h_max); ++i) { const int32_t* v = &wverts[i * mk]; push_cobd(ring, v, mk, level_of(v, mk), wv[i].second, lo, hi, h); }
                    continue;
                }
                if constexpr (HasTable<R>::value) if (may_sweep && (uint32_t)(piv.lk >> 1) > cols[j].lvl && cost > table_after * sweep_cost<R>((size_t)(piv.lk >> 1)) + 2.0 * (double)NE + (tables.G.empty() ? 2.0 * N * row_bytes<R>() : 0)) {
                    const int e = sweep(ring, wv, wverts, (int32_t)(piv.lk >> 1), pivot_of, cols, V, tables, (int)j, piv, out.additions, all, !std::is_same<typename std::decay<Sink>::type, NoSink>::value);
                    if (e >= 0) { swept = true; ++out.sweeps; found = e == 1; break; }
                    may_sweep = false;                                  // a value that does not fit the table: on with chains
                }
                auto it = pivot_of.find(piv.idx);
                if (it != pivot_of.end()) {
                    int i = it->second.first; T factor = ring.neg(ring.mul(piv.c, it->second.second));
                    h.push(piv); ++out.additions;
                    int32_t v[32]; decode(cols[i].idx, mk, v); add_cell(v, cols[i].idx, factor);
                    auto vt = V.find(i);
                    if (vt != V.end()) for (auto& pr : vt->second) { decode(pr.first, mk, v); add_cell(v, pr.first, ring.mul(factor, pr.second)); }
                    else if constexpr (HasTable<R>::value) each_cell(ring, tables, i, [&](const int32_t* u, const T& c) { const idx_t ci = comb(u, 3); if (ci != cols[i].idx) add_cell(u, ci, ring.mul(factor, c)); return true; });
                    continue;
                }
                uint32_t pl = (uint32_t)(piv.lk >> 1); int flag = (int)(piv.lk & 1);
                int32_t tv[32]; decode(piv.idx, mk + 1, tv);
                if (flag == 0) {                                       // cone cell: add the coboundary of its partner
                    int ap = APEX[pl], apos = 0; while (tv[apos] != ap) ++apos;
                    int32_t bv[32]; int jj = 0; for (int i = 0; i <= mk; ++i) if (i != apos) bv[jj++] = tv[i];
                    T factor = ring.neg(ring.mul(piv.c, pm(apos & 1)));
                    h.push(piv); add_cell(bv, comb(bv, mk), factor);
                    continue;
                }
                int32_t fv[32]; int dp;
                if (apparent_upper(tv, mk + 1, pl, piv.idx, fv, dp)) {
                    T factor = ring.neg(ring.mul(piv.c, pm(dp & 1)));
                    h.push(piv); add_cell(fv, comb(fv, mk), factor);
                    continue;
                }
                break;
            }
            if (again) { j = (size_t)-1; continue; }                       // from the first column
            if (found) {
                double dd = EDIAM[piv.lk >> 1];
                if (ring.partly_zero(piv.c)) out.unlucky = true;
                if (!ring.is_pm1(piv.c)) {
                    Pivot pv; pv.k = k; pv.key = cols[j].idx; pv.birth = bd; pv.death = dd; ring.store(piv.c, pv); out.nonunit.push_back(std::move(pv));
                }
                pivot_of[piv.idx] = {(int)j, ring.inv(piv.c)};
                if (!top) next_cleared.push_back(piv.idx);
                if (pairs) pairs->finite[k][cols[j].idx] = piv.idx;
                if (!swept || !std::is_same<typename std::decay<Sink>::type, NoSink>::value) merge_chain(ring, mk, wv, wverts, order);
                if (dd > bd) sink.chain(k, cols[j].idx, (int)(piv.lk >> 1), wv, wverts);
                std::vector<std::pair<idx_t, T>> mv;                   // the chain without cols[j] itself
                for (auto& e : wv) if (e.first != cols[j].idx) mv.push_back(e);
                if (!mv.empty()) V[(int)j] = std::move(mv);
                if (dd > bd) out.bars[k].push_back({bd, dd});
            } else {
                out.bars[k].push_back({bd, INF});
                if (pairs) pairs->essential[k].push_back(cols[j].idx);
                merge_chain(ring, mk, wv, wverts, order); sink.chain(k, cols[j].idx, -1, wv, wverts);
            }
        }
        std::sort(out.bars[k].begin(), out.bars[k].end());
        std::sort(next_cleared.begin(), next_cleared.end());
        out.clear_out[k] = std::move(next_cleared);
    }

    // ---- H1, homology direction, active enumeration ------------------------------------
    template <class R, class Sink = NoSink>
    void h1_degree(const R& ring, BRun<Clear>& out, Sink&& sink = Sink()) const {
        constexpr bool SINK = !std::is_same<typename std::decay<Sink>::type, NoSink>::value;
        typedef typename R::T T;
        typedef std::vector<std::pair<int, T>> SVec;
        // With degrees above 1 to follow, the pairs have to be those of cone_degree, whose order inside a level is by colex index, that
        // is by w for the triangles abw, except that the triangle with the apex comes first at a cone level. There it is the only one
        // that counts, since the relations of the others follow. At other levels ab is killed by abw for the first w, a pair that
        // stays implicit, and the killing triangles of older classes are what degree 2 may clear.
        const bool above = dmax >= 2; Clear deaths;
        // NUM: the row number (h1_classes.hpp) of an active edge, 0 for the others; by vertices, or by rank in sparse mode. Mostly
        // untouched, hence calloc
        struct Table { int32_t* p; explicit Table(size_t n) : p((int32_t*)std::calloc(std::max<size_t>(1, n), sizeof(int32_t))) { if (!p) throw std::bad_alloc(); } ~Table() { std::free(p); } Table(const Table&) = delete; Table& operator=(const Table&) = delete; };
        std::vector<W> G(SP ? 0 : (size_t)N * WORDS, 0), ACT(SP ? 0 : (size_t)N * WORDS, 0);
        const Table NUM(SP ? NE : (size_t)N * N); int32_t* const num = NUM.p; H1Classes<R> cls(ring, h1_limit);
        std::vector<int> par(N); for (int i = 0; i < N; ++i) par[i] = i;
        auto find = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
        // ACT: the active edges (nonzero classes) as bitsets, and AL: the same as neighbour lists, which are short when few classes
        // are alive, so triangles through an active edge are found from whichever is less work.
        std::vector<std::vector<int>> AL(SP ? 0 : N);
        auto activate = [&](int r) {
            const int32_t e = cls.born(r); if (SP) { num[r] = e; return; }
            const int a = EA[r], b = EB[r]; num[(size_t)a * N + b] = num[(size_t)b * N + a] = e;
            ACT[(size_t)a * WORDS + (b >> 6)] |= W(1) << (b & 63); ACT[(size_t)b * WORDS + (a >> 6)] |= W(1) << (a & 63); AL[a].push_back(b); AL[b].push_back(a);
        };
        auto deactivate = [&](int r) {
            if (SP) { num[r] = 0; return; }
            const int a = EA[r], b = EB[r]; num[(size_t)a * N + b] = num[(size_t)b * N + a] = 0;
            ACT[(size_t)a * WORDS + (b >> 6)] &= ~(W(1) << (b & 63)); ACT[(size_t)b * WORDS + (a >> 6)] &= ~(W(1) << (a & 63));
            auto drop = [](std::vector<int>& v, int x) { auto it = std::find(v.begin(), v.end(), x); *it = v.back(); v.pop_back(); };
            drop(AL[a], b); drop(AL[b], a);
        };
        SVec tmp;
        // the triangle abw, with the row numbers of its edges, in the level of the edge yr
        auto process = [&](int a, int b, int w, int32_t ab, int32_t aw, int32_t bw, int yr) {
            if (a > b) { std::swap(a, b); std::swap(aw, bw); }
            const bool kills = w < a ? cls.relation(ab, bw, aw) : w < b ? cls.relation(bw, ab, aw) : cls.relation(bw, aw, ab);
            if (!kills) return;
            const std::pair<int32_t, T> y = cls.youngest(); const int g = cls.rank_of_class(y.first); const T cg = y.second;
            if (above ? g != yr : pairs != nullptr) {
                int32_t tv[3] = {a, b, w}; std::sort(tv, tv + 3); const idx_t t = comb(tv, 3);
                if (above) deaths.push_back(t);
                if (pairs) pairs->finite[1][edge_index(EA[g], EB[g])] = t;
            }
            ++out.additions;
            if (ring.partly_zero(cg)) out.unlucky = true;
            if (!ring.is_pm1(cg)) {
                Pivot pv; pv.k = 1; pv.key = (uint64_t)g; pv.birth = EDIAM[g]; pv.death = EDIAM[yr]; ring.store(cg, pv); out.nonunit.push_back(std::move(pv));
            }
            if (EDIAM[g] < EDIAM[yr]) out.bars[1].push_back({EDIAM[g], EDIAM[yr]});
            if constexpr (SINK) if (EDIAM[g] < EDIAM[yr]) { cls.support(y.first, tmp); sink(g, yr, tmp); }
            cls.kill(y.first, cg, deactivate);
        };
        // For the new edge r = ab, with L the common earlier neighbours of a and b:
        //  * r becomes active iff it closes a cycle and every w in L has (a, w) or (b, w) active; otherwise a
        //    triangle abw with both other edges inactive kills its class at once (zero length, never stored);
        //  * the triangles processed are abw for w in C = {w in L : (a, w) or (b, w) active}, in increasing w,
        //    each checked again just before it is processed, since processing can deactivate edges.
        // C comes from the active lists of a and b; the scan for an inactive w stops at its first word.
        std::vector<int> C; std::vector<W> CB(WORDS);
        std::vector<std::array<int32_t, 3>> SC;                        // sparse mode: (w, rank of aw, rank of bw)
        for (size_t r = 0; r < NE && SP; ++r) {
            const int a = EA[r], b = EB[r], u = find(a), v = find(b);
            if (u != v) { par[std::max(u, v)] = std::min(u, v); continue; }        // no common earlier neighbour
            if (above && APEX[r] >= 0) {
                const int z = APEX[r]; const int32_t az = rk(a, z), bz = rk(b, z);
                if (num[az] || num[bz]) { activate((int)r); process(a, b, z, num[r], num[az], num[bz], (int)r); }
                continue;
            }
            int third = -1; SC.clear(); bool late = false;               // late: the first free w is not the first w
            for (size_t p = NOFF[a], q = NOFF[b], pe = NOFF[a + 1], qe = NOFF[b + 1]; p < pe && q < qe;) {
                if (NBV[p] < NBV[q]) ++p; else if (NBV[q] < NBV[p]) ++q;
                else {
                    if (NBR[p] < (int32_t)r && NBR[q] < (int32_t)r) {
                        if (num[NBR[p]] || num[NBR[q]]) SC.push_back({NBV[p], NBR[p], NBR[q]}); else if (third < 0) { third = NBV[p]; if (above && !SC.empty()) { late = true; SC.push_back({NBV[p], NBR[p], NBR[q]}); } }
                    }
                    ++p; ++q;
                }
            }
            if (third >= 0 && !late) { if (pairs && !above) pairs->h1_third[r] = third; }
            else activate((int)r);
            for (auto& c : SC) if (num[r] || num[c[1]] || num[c[2]]) process(a, b, c[0], num[r], num[c[1]], num[c[2]], (int)r);
        }
        for (size_t r = 0; r < NE && !SP; ++r) {
            int a = EA[r], b = EB[r];
            const W* Ga = &G[(size_t)a * WORDS]; const W* Gb = &G[(size_t)b * WORDS];
            const W* Aa = &ACT[(size_t)a * WORDS]; const W* Ab = &ACT[(size_t)b * WORDS];
            int u = find(a), v = find(b);
            bool born = (u == v);
            if (!born) par[std::max(u, v)] = std::min(u, v);
            const int32_t* const na = num + (size_t)a * N; const int32_t* const nb = num + (size_t)b * N;
            auto enter = [&]() { G[(size_t)a * WORDS + (b >> 6)] |= W(1) << (b & 63); G[(size_t)b * WORDS + (a >> 6)] |= W(1) << (a & 63); };
            if (above && APEX[r] >= 0) {
                const int z = APEX[r]; if (na[z] || nb[z]) { activate((int)r); process(a, b, z, na[b], na[z], nb[z], (int)r); }
                enter(); continue;
            }
            int late = -1;                                                 // the first free w, when it is not the first w
            if (born) {
                bool free_w = false, seen = false;
                for (int t = 0; t < WORDS; ++t) {
                    const W L = Ga[t] & Gb[t], fr = L & ~(Aa[t] | Ab[t]);
                    if (fr) {
                        const int w = t * 64 + __builtin_ctzll(fr); free_w = true;
                        if (above) { if (seen || (L & (fr & (0 - fr)) - 1)) late = w; } else if (pairs) pairs->h1_third[r] = w;    // abw comes first in its level
                        break;
                    }
                    seen |= L != 0;
                }
                if (!free_w || late >= 0) activate((int)r);
            }
            auto at = [&](int w) { const int32_t e = na[b], aw = na[w], bw = nb[w]; if (e || aw || bw) process(a, b, w, e, aw, bw, (int)r); };
            if (AL[a].size() + AL[b].size() > (size_t)WORDS / 4 + 4) {
                W any = 0; for (int t = 0; t < WORDS; ++t) any |= CB[t] = Ga[t] & Gb[t] & (Aa[t] | Ab[t]);      // all of C before the first triangle: processing changes ACT
                if (late >= 0) CB[late >> 6] |= W(1) << (late & 63);
                if (any) for (int t = 0; t < WORDS; ++t) for (W m = CB[t]; m; m &= m - 1) at(t * 64 + __builtin_ctzll(m));
            } else if (!AL[a].empty() || !AL[b].empty()) {
                C.clear();
                for (int w : AL[a]) if ((Gb[w >> 6] >> (w & 63)) & 1) C.push_back(w);
                for (int w : AL[b]) if (w != a && ((Ga[w >> 6] >> (w & 63)) & 1)) C.push_back(w);
                if (late >= 0) C.push_back(late);
                std::sort(C.begin(), C.end()); C.erase(std::unique(C.begin(), C.end()), C.end());
                for (int w : C) at(w);
            }
            enter();
        }
        const double INF = std::numeric_limits<double>::infinity();
        // d_2 has at most NE rows and columns with 3 entries +-1
        out.note_bound(1, (double)NE * 0.5 * std::log2(3.0), (double)NE);
        for (int32_t c : cls.alive()) {
            const int g = cls.rank_of_class(c); out.bars[1].push_back({EDIAM[g], INF});
            if (pairs) pairs->essential[1].push_back(edge_index(EA[g], EB[g]));
            if constexpr (SINK) { cls.support(c, tmp); sink(g, -1, tmp); }
        }
        std::sort(out.bars[1].begin(), out.bars[1].end());
        if (above) { std::sort(deaths.begin(), deaths.end()); out.clear_out[1] = std::move(deaths); }
    }
};

} // namespace perseus
