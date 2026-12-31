// The classes of edges in the H1 engine of rips_engine.hpp: a sparse matrix, active edges x live classes, whose row e is the class
// of the cycle that e closes, in the basis of the live classes. The engine needs three things: is the sum of three rows zero (asked
// for every triangle at an active edge, and nearly always answered by yes); add a multiple of a relation to every row with a
// given class; find these rows.
//
//  * An active edge has a row number (0 is the zero row), a live class a column number; both are reused. The engine keeps the
//    row numbers in a table by vertices, so that no hashing is involved.
//  * Over F_2 rows are bitsets over the classes, over other rings sorted lists.
//  * The edges with a given class are always a bitset, with a second bitset that marks its nonzero words, so that they are listed
//    and updated in time proportional to the nonzero words.
//  * When the bitsets would take more than LIMIT bytes (random metrics on thousands of points), columns become lists of row
//    numbers, which may hold stale entries, and over F_2 the rows become sorted lists.
#pragma once
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include "ring.hpp"

namespace perseus {

template <class R> class H1Classes {
public:
    typedef typename R::T T;
    typedef std::vector<std::pair<int32_t, T>> SVec;                   // (class number, coefficient), by class number
    typedef uint64_t W;
    static constexpr bool F2 = std::is_same<R, GF2>::value;

    explicit H1Classes(const R& r, size_t limit = (size_t)3 << 30) : ring(r), LIMIT(limit) { row_rank.assign(1, -1); if (!F2) rows.resize(1); grow_rows(); grow_classes(); }

    // a new class, born with the edge of that rank; returns the row of the edge
    int32_t born(int32_t rank) {
        int32_t e, c;
        if (!free_rows.empty()) { e = free_rows.back(); free_rows.pop_back(); } else { if (row_rank.size() == ecap) grow_rows(); e = (int32_t)row_rank.size(); row_rank.push_back(-1); if (lists()) rows.emplace_back(); }
        if (!free_classes.empty()) { c = free_classes.back(); free_classes.pop_back(); } else { if (class_rank.size() == ccap) grow_classes(); c = (int32_t)class_rank.size(); class_rank.push_back(-1); }
        row_rank[e] = rank; class_rank[c] = rank;
        if (lists()) rows[e].assign(1, {c, ring.one()}); else row(e)[c >> 6] = W(1) << (c & 63);
        if (long_cols) cols[c].assign(1, e); else { col(c)[e >> 6] |= W(1) << (e & 63); sum(c)[e >> 12] |= W(1) << (e >> 6 & 63); }
        return e;
    }

    // bar = r(e12) - r(e02) + r(e01), rows given by number; false if it is zero
    bool relation(int32_t e12, int32_t e02, int32_t e01) {
        if (!lists()) {
            const W* a = row(e12); const W* b = row(e02); const W* c = row(e01); W any = 0;
            for (size_t t = 0; t < CW; ++t) any |= bits[t] = a[t] ^ b[t] ^ c[t];
            if (!any) return false;
            bar.clear(); for (size_t t = 0; t < CW; ++t) for (W m = bits[t]; m; m &= m - 1) bar.push_back({(int32_t)(t * 64 + __builtin_ctzll(m)), ring.one()});
            return true;
        }
        if (!e12 && equal(rows[e02], rows[e01])) return false;                // two rows, nearly always equal
        if (!e01 && equal(rows[e12], rows[e02])) return false;
        bar = rows[e12]; if (e02) { axpy(bar, ring.neg(ring.one()), rows[e02], tmp); bar.swap(tmp); } if (e01) { axpy(bar, ring.one(), rows[e01], tmp); bar.swap(tmp); }
        return !bar.empty();
    }
    // the youngest class of the relation and its coefficient
    std::pair<int32_t, T> youngest() const { size_t j = 0; for (size_t i = 1; i < bar.size(); ++i) if (class_rank[bar[i].first] > class_rank[bar[j].first]) j = i; return bar[j]; }
    int32_t rank_of_class(int32_t c) const { return class_rank[c]; }

    // the edges with class c and its coefficient there, by rank
    void support(int32_t c, std::vector<std::pair<int, T>>& out) {
        out.clear(); list(c);
        for (int32_t e : hit) out.push_back({row_rank[e], coefficient(e, c)});
        std::sort(out.begin(), out.end(), [](const std::pair<int, T>& a, const std::pair<int, T>& b) { return a.first < b.first; });
    }
    // kills class g, of coefficient cg in the relation: every row with g gets the multiple of the relation that removes it.
    // gone(rank) is called for the edges whose row becomes zero
    template <class F> void kill(int32_t g, T cg, F&& gone) {
        list(g); const T f0 = ring.neg(ring.inv(cg));
        if (!lists()) {
            for (int32_t e : hit) { W* r = row(e); W any = 0; for (size_t t = 0; t < CW; ++t) any |= r[t] ^= bits[t]; if (!any) { gone(row_rank[e]); row_rank[e] = -1; free_rows.push_back(e); } }
            const W* cs = sum(g);
            for (auto& x : bar) if (x.first != g) { W* h = col(x.first); const W* s = col(g); W* hs = sum(x.first); for (size_t q = 0; q < SW; ++q) if (cs[q]) { hs[q] |= cs[q]; for (W m = cs[q]; m; m &= m - 1) { const size_t t = q * 64 + __builtin_ctzll(m); h[t] ^= s[t]; } } }
        } else for (int32_t e : hit) {
            SVec& r = rows[e]; const T f = ring.mul(f0, coefficient(e, g)); tmp.clear(); size_t i = 0, j = 0;
            while (i < r.size() || j < bar.size()) {
                if (j == bar.size() || (i < r.size() && r[i].first < bar[j].first)) { tmp.push_back(r[i++]); continue; }
                const int32_t h = bar[j].first;
                if (i == r.size() || h < r[i].first) { const T c = ring.mul(f, bar[j].second); if (!ring.is_zero(c)) { tmp.push_back({h, c}); if (h != g) enter(h, e); } ++j; continue; }
                const T c = ring.add(r[i].second, ring.mul(f, bar[j].second)); if (!ring.is_zero(c)) tmp.push_back({h, c}); else if (h != g) leave(h, e);
                ++i; ++j;
            }
            r.swap(tmp); if (r.empty()) { gone(row_rank[e]); row_rank[e] = -1; free_rows.push_back(e); }
        }
        if (long_cols) std::vector<int32_t>().swap(cols[g]); else { W* s = col(g); W* cs = sum(g); for (size_t q = 0; q < SW; ++q) { for (W m = cs[q]; m; m &= m - 1) s[q * 64 + __builtin_ctzll(m)] = 0; cs[q] = 0; } }
        class_rank[g] = -1; free_classes.push_back(g);
    }
    // the live classes, by birth
    std::vector<int32_t> alive() const { std::vector<int32_t> c; for (size_t i = 0; i < class_rank.size(); ++i) if (class_rank[i] >= 0) c.push_back((int32_t)i); std::sort(c.begin(), c.end(), [&](int32_t a, int32_t b) { return class_rank[a] < class_rank[b]; }); return c; }

private:
    const R& ring;                                                     // not a copy: exact rings record overflows in themselves
    const size_t LIMIT; bool long_cols = false, long_rows = !F2;
    size_t ecap = 0, ccap = 0, EW = 0, SW = 0, CW = 0;                 // capacities; words of a column, of its summary, of a row
    std::vector<int32_t> row_rank, class_rank, free_rows, free_classes, hit;   // rank of the edge of a row, of the birth edge of a class; -1: unused
    std::vector<W> RB, CB, CS, bits; std::vector<SVec> rows; std::vector<std::vector<int32_t>> cols; SVec bar, tmp;
    std::vector<uint32_t> seen; uint32_t stamp = 0;

    bool lists() const { if constexpr (F2) return long_rows; else return true; }
    W* row(int32_t e) { return RB.data() + (size_t)e * CW; }
    W* col(int32_t c) { return CB.data() + (size_t)c * EW; }
    W* sum(int32_t c) { return CS.data() + (size_t)c * SW; }
    void axpy(const SVec& x, T f, const SVec& y, SVec& o) const {
        o.clear(); size_t i = 0, j = 0;
        while (i < x.size() || j < y.size()) {
            if (j == y.size() || (i < x.size() && x[i].first < y[j].first)) { o.push_back(x[i++]); continue; }
            if (i == x.size() || y[j].first < x[i].first) { const T c = ring.mul(f, y[j].second); if (!ring.is_zero(c)) o.push_back({y[j].first, c}); ++j; continue; }
            const T c = ring.add(x[i].second, ring.mul(f, y[j].second)); if (!ring.is_zero(c)) o.push_back({x[i].first, c});
            ++i; ++j;
        }
    }
    bool equal(const SVec& x, const SVec& y) const {
        if (x.size() != y.size()) return false;
        for (size_t i = 0; i < x.size(); ++i) if (x[i].first != y[i].first || !ring.is_zero(ring.add(x[i].second, ring.neg(y[i].second)))) return false;
        return true;
    }
    // zero where there is none, which happens only after an overflow, when the ring calls everything zero and the run is void
    T coefficient(int32_t e, int32_t c) const {
        if (!lists()) return ring.one();
        const SVec& r = rows[e]; const auto it = std::lower_bound(r.begin(), r.end(), c, [](const std::pair<int32_t, T>& a, int32_t k) { return a.first < k; });
        return it != r.end() && it->first == c ? it->second : ring.zero();
    }
    void list(int32_t c) {                                             // hit = the rows with class c
        hit.clear();
        if (!long_cols) { const W* s = col(c); const W* cs = sum(c); for (size_t q = 0; q < SW; ++q) for (W m = cs[q]; m; m &= m - 1) { const size_t t = q * 64 + __builtin_ctzll(m); for (W b = s[t]; b; b &= b - 1) hit.push_back((int32_t)(t * 64 + __builtin_ctzll(b))); } return; }
        if (++stamp == 0) { std::fill(seen.begin(), seen.end(), 0); stamp = 1; }
        for (int32_t e : cols[c]) {
            if (seen[e] == stamp) continue;
            seen[e] = stamp; if (row_rank[e] < 0) continue;
            const SVec& r = rows[e]; const auto it = std::lower_bound(r.begin(), r.end(), c, [](const std::pair<int32_t, T>& a, int32_t k) { return a.first < k; });
            if (it != r.end() && it->first == c) hit.push_back(e);
        }
    }
    void enter(int32_t c, int32_t e) { if (long_cols) cols[c].push_back(e); else { col(c)[e >> 6] |= W(1) << (e & 63); sum(c)[e >> 12] |= W(1) << (e >> 6 & 63); } }
    void leave(int32_t c, int32_t e) { if (!long_cols) col(c)[e >> 6] &= ~(W(1) << (e & 63)); }

    bool too_big(size_t e, size_t c) const { return e / 8 * c * (F2 ? 2 : 1) > LIMIT; }
    void grow_rows() {
        const size_t e = ecap ? 2 * ecap : 4096;
        if (!long_cols && too_big(e, std::max<size_t>(ccap, 64))) to_lists();
        ecap = e; if (long_cols) { seen.resize(ecap, 0); return; }
        if (!lists()) RB.resize(ecap * CW, 0);
        const size_t w = ecap / 64, s = (w + 63) / 64; std::vector<W> B(ccap * w, 0), S(ccap * s, 0);
        for (size_t c = 0; c < ccap; ++c) { std::copy_n(CB.data() + c * EW, EW, B.data() + c * w); std::copy_n(CS.data() + c * SW, SW, S.data() + c * s); }
        CB.swap(B); CS.swap(S); EW = w; SW = s;
    }
    void grow_classes() {
        const size_t c = ccap ? 2 * ccap : 64;
        if (!long_cols && too_big(ecap, c)) to_lists();
        ccap = c; if (long_cols) { cols.resize(ccap); return; }
        CB.resize(ccap * EW, 0); CS.resize(ccap * SW, 0); if (lists()) return;
        const size_t w = ccap / 64; std::vector<W> B(ecap * w, 0); for (size_t e = 0; e < row_rank.size(); ++e) std::copy_n(RB.data() + e * CW, CW, B.data() + e * w);
        RB.swap(B); CW = w; bits.assign(CW, 0);
    }
    void to_lists() {
        cols.resize(ccap); for (size_t c = 0; c < class_rank.size(); ++c) if (class_rank[c] >= 0) { list((int32_t)c); cols[c] = hit; }
        if (!long_rows) { rows.assign(row_rank.size(), SVec()); for (size_t c = 0; c < class_rank.size(); ++c) for (int32_t e : cols[c]) rows[e].push_back({(int32_t)c, ring.one()}); long_rows = true; }
        std::vector<W>().swap(RB); std::vector<W>().swap(CB); std::vector<W>().swap(CS); long_cols = true; seen.assign(ecap, 0);
    }
};

}  // namespace perseus
