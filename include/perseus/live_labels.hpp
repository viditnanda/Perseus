// Combinations of live homology classes, each stored once. RipsBackend::live_degree keeps for every k-cell a label: the class of the
// cell in the basis of the live classes, so that a cycle has the class given by the sum of the labels of its cells. Many cells share a label.
// When a class dies, being a combination of older ones, only the labels that contain it are rewritten, and the cells notice nothing: two
// labels that have become equal are linked, and a cell finds its label by following the links. Label 0 is zero.
#pragma once
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>
#include "ring.hpp"

namespace perseus {

template <class R> class LiveLabels {
public:
    typedef typename R::T T;
    typedef std::vector<std::pair<int32_t, T>> SVec;                   // (class, coefficient), by class; classes are numbered by birth

    explicit LiveLabels(const R& r) : ring(r) { lab.emplace_back(); link.push_back(0); key.push_back(0); table.assign(1024, -1); }

    int32_t find(int32_t i) { while (link[i] != i) { link[i] = link[link[i]]; i = link[i]; } return i; }
    int32_t born() { const int32_t g = (int32_t)with.size(); with.emplace_back(); alive.push_back(1); sum.assign(1, {g, ring.one()}); return intern(); }

    // sum <- the sum of the labels in (label, is the sign minus); false if it is zero
    bool add(std::pair<int32_t, bool>* t, int n) {
        int m = 0;
        for (int i = 0; i < n; ++i) if (const int32_t x = find(t[i].first)) {
            int j = 0; while (j < m && !(t[j].first == x && (F2 || t[j].second != t[i].second))) ++j;
            if (j < m) t[j] = t[--m]; else t[m++] = {x, t[i].second};
        }
        sum.clear(); single = m == 1 && (F2 || !t[0].second) ? t[0].first : 0;
        if (!m) return false;
        sum = lab[t[0].first]; if (!F2 && t[0].second) for (auto& e : sum) e.second = ring.neg(e.second);
        for (int i = 1; i < m; ++i) { axpy(sum, t[i].second ? ring.neg(ring.one()) : ring.one(), lab[t[i].first], tmp); sum.swap(tmp); }
        return !sum.empty();
    }
    void negate() { if (!F2) { single = 0; for (auto& e : sum) e.second = ring.neg(e.second); } }
    int32_t label() { return sum.empty() ? 0 : single ? single : intern(); }
    const std::pair<int32_t, T>& youngest() const { return sum.back(); }
    // the class y with coefficient c in 'sum' dies: sum = 0 from now on
    void kill(int32_t y, const T& c) {
        const SVec rel = sum; const T inv = ring.neg(ring.inv(c)); std::vector<int32_t> L; L.swap(with[y]); alive[y] = 0;
        for (int32_t i : L) {
            if (link[i] != i) continue;
            const auto it = std::lower_bound(lab[i].begin(), lab[i].end(), y, [](const std::pair<int32_t, T>& a, int32_t k) { return a.first < k; });
            if (it == lab[i].end() || it->first != y) continue;
            erase(i); axpy(lab[i], ring.mul(inv, it->second), rel, sum);
            if (sum.empty()) { link[i] = 0; SVec().swap(lab[i]); continue; }
            const uint64_t q = hash(sum); const size_t h = slot(q); if (table[h] >= 0) { link[i] = table[h]; SVec().swap(lab[i]); continue; }
            size_t j = 0; for (auto& e : rel) { while (j < lab[i].size() && lab[i][j].first < e.first) ++j; if (j == lab[i].size() || lab[i][j].first != e.first) with[e.first].push_back(i); }
            lab[i].swap(sum); key[i] = q; if (table[h] == -1) ++used;
            table[h] = i;
        }
    }
    template <class F> void each_alive(F&& f) const { for (size_t g = 0; g < alive.size(); ++g) if (alive[g]) f((int32_t)g); }
    size_t size() const { return lab.size(); }

private:
    static constexpr bool F2 = std::is_same<R, GF2>::value;
    const R& ring; std::vector<SVec> lab; std::vector<int32_t> link; std::vector<uint64_t> key; std::vector<std::vector<int32_t>> with; std::vector<char> alive;
    std::vector<int32_t> table; size_t used = 0;                       // open addressing by classes: a label, -1 empty, -2 deleted
    SVec sum, tmp; int32_t single = 0;

    static uint64_t hash(const SVec& v) { uint64_t h = v.size(); for (auto& e : v) { uint64_t q = ((uint64_t)(uint32_t)e.first + 1) * 0x9e3779b97f4a7c15ull; h += q ^ q >> 32; } return h ^ h >> 29; }
    bool equal(const SVec& a, const SVec& b) const {
        if (a.size() != b.size()) return false;
        for (size_t i = 0; i < a.size(); ++i) if (a[i].first != b[i].first || (!F2 && !ring.is_zero(ring.add(a[i].second, ring.neg(b[i].second))))) return false;
        return true;
    }
    // where 'sum' is in the table, or belongs
    size_t slot(uint64_t q) {
        if (used * 2 >= table.size()) { size_t live = 0; for (int32_t i : table) live += i >= 0; std::vector<int32_t> old(live * 4 < table.size() ? table.size() : table.size() * 2, -1); old.swap(table); used = live; for (int32_t i : old) if (i >= 0) { size_t h = key[i] & (table.size() - 1); while (table[h] >= 0) h = (h + 1) & (table.size() - 1); table[h] = i; } }
        size_t h = q & (table.size() - 1), hole = (size_t)-1;
        for (;; h = (h + 1) & (table.size() - 1)) { if (table[h] == -1) return hole != (size_t)-1 ? hole : h; if (table[h] == -2) { if (hole == (size_t)-1) hole = h; } else if (key[table[h]] == q && equal(lab[table[h]], sum)) return h; }
    }
    void erase(int32_t i) { size_t h = key[i] & (table.size() - 1); while (table[h] != i) h = (h + 1) & (table.size() - 1); table[h] = -2; }
    int32_t intern() {
        const uint64_t q = hash(sum); const size_t h = slot(q); if (table[h] >= 0) return table[h];
        const int32_t i = (int32_t)lab.size(); lab.push_back(sum); link.push_back(i); key.push_back(q); if (table[h] == -1) ++used; table[h] = i; for (auto& e : sum) with[e.first].push_back(i);
        return i;
    }
    // o = a + c b
    void axpy(const SVec& a, const T& c, const SVec& b, SVec& o) const {
        o.clear(); size_t i = 0, j = 0;
        while (i < a.size() || j < b.size()) {
            if (j == b.size() || (i < a.size() && a[i].first < b[j].first)) o.push_back(a[i++]);
            else if (i == a.size() || b[j].first < a[i].first) { o.push_back({b[j].first, F2 ? b[j].second : ring.mul(c, b[j].second)}); ++j; }
            else { if (!F2) { const T s = ring.add(a[i].second, ring.mul(c, b[j].second)); if (!ring.is_zero(s)) o.push_back({a[i].first, s}); } ++i; ++j; }
        }
    }
};

}  // namespace perseus
