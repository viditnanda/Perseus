// Combinations of live homology classes, each stored once. RipsBackend::live_degree keeps for every k-cell a label: the class of the
// cell in the basis of the live classes, so that a cycle has the class given by the sum of the labels of its cells. Many cells share a label.
// When a class dies, being a combination of older ones, the combination is noted, and a label that contains the class is rewritten when it
// is next read. The cells notice nothing: two labels that have become equal are linked, and a cell finds its label by following the links.
// Label 0 is zero.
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

    explicit LiveLabels(const R& r) : ring(r) { lab.emplace_back(); link.push_back(0); key.push_back(0); stamp.push_back(0); table.assign(64, -1); }

    int32_t find(int32_t i) { while (link[i] != i) { link[i] = link[link[i]]; i = link[i]; } return i; }
    // the same after the deaths so far are worked into the label; 0 if nothing is left of it
    int32_t now(int32_t i) { i = find(i); if (i && stamp[i] != deaths) { renew(i); i = find(i); } return i; }
    int32_t born() {
        const int32_t g = (int32_t)alive.size(); alive.push_back(1); rep.emplace_back(); if ((size_t)g >= bits.size() * 64) bits.resize(bits.size() * 2 + 1, 0);
        if (!F2) val.resize((size_t)g + 1);
        sum.assign(1, {g, ring.one()}); return intern();
    }

    // sum <- the sum of the labels in (label, is the sign minus); false if it is zero
    bool add(std::pair<int32_t, bool>* t, int n) {
        int m = 0;
        for (int i = 0; i < n; ++i) if (t[i].first) t[i].first = now(t[i].first);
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
    // The class y with coefficient c in 'sum' dies: sum = 0 from now on, so y = rep[y], a sum of older classes. Labels with y in them
    // learn of it when they are read next (now). To rewrite all of them at once took most of the time where thousands of classes live.
    void kill(int32_t y, const T& c) {
        const T inv = ring.neg(ring.inv(c)); alive[y] = 0; ++deaths;
        SVec q; q.reserve(sum.size() - 1); for (auto& e : sum) if (e.first != y) q.push_back({e.first, F2 ? e.second : ring.mul(inv, e.second)});
        held += q.capacity(); rep[y] = std::move(q);
    }
    template <class F> void each_alive(F&& f) const { for (size_t g = 0; g < alive.size(); ++g) if (alive[g]) f((int32_t)g); }
    size_t size() const { return lab.size(); }
    size_t bytes() const { return held * sizeof(std::pair<int32_t, T>) + lab.size() * (sizeof(SVec) + 16) + alive.size() * (sizeof(SVec) + 1 + sizeof(T)) + table.size() * 4; }      // roughly

private:
    static constexpr bool F2 = std::is_same<R, GF2>::value;
    const R& ring; std::vector<SVec> lab; std::vector<int32_t> link; std::vector<uint64_t> key; std::vector<uint32_t> stamp; std::vector<char> alive;
    std::vector<SVec> rep; uint32_t deaths = 0;                        // what a dead class is equal to; stamp: the number of deaths a label knows of
    std::vector<uint64_t> bits; std::vector<T> val;                    // a label while it is renewed: the classes in it, their coefficients
    std::vector<int32_t> table; size_t used = 0;                       // open addressing by classes: a label, -1 empty, -2 deleted
    SVec sum, tmp; int32_t single = 0; size_t held = 0;                // entries of lab and rep

    // Replaces the dead classes in label i, youngest first: each brings in older ones only, so one pass downwards is enough.
    void renew(int32_t i) {
        stamp[i] = deaths; SVec& v = lab[i]; size_t d = v.size(); while (d > 0 && alive[v[d - 1].first]) --d;
        if (!d) return;
        for (auto& e : v) { bits[(size_t)e.first >> 6] |= uint64_t(1) << (e.first & 63); if (!F2) val[e.first] = e.second; }
        tmp.clear();
        for (int32_t w = v.back().first >> 6; w >= 0; --w) while (bits[w]) {
            const int b = 63 - __builtin_clzll(bits[w]); const int32_t g = w * 64 + b; bits[w] ^= uint64_t(1) << b; const T c = F2 ? ring.one() : val[g];
            if (alive[g]) { tmp.push_back({g, c}); continue; }
            for (auto& e : rep[g]) {
                uint64_t& x = bits[(size_t)e.first >> 6]; const uint64_t one = uint64_t(1) << (e.first & 63);
                if (F2) { x ^= one; continue; }
                const T a = ring.mul(c, e.second); if (!(x & one)) { x |= one; val[e.first] = a; continue; }
                if (ring.is_zero(val[e.first] = ring.add(val[e.first], a))) x ^= one;
            }
        }
        erase(i); if (tmp.empty()) { link[i] = 0; drop(i); return; }
        sum.assign(tmp.rbegin(), tmp.rend()); const uint64_t q = hash(sum); const size_t h = slot(q); if (table[h] >= 0) { link[i] = table[h]; drop(i); return; }
        if (sum.size() <= lab[i].capacity()) lab[i].assign(sum.begin(), sum.end()); else { drop(i); lab[i] = SVec(sum); held += lab[i].capacity(); }
        key[i] = q; if (table[h] == -1) ++used;
        table[h] = i;
    }
    void drop(int32_t i) { held -= lab[i].capacity(); SVec().swap(lab[i]); }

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
        const int32_t i = (int32_t)lab.size(); lab.push_back(SVec(sum)); held += lab.back().capacity(); link.push_back(i); stamp.push_back(deaths); key.push_back(q); if (table[h] == -1) ++used; table[h] = i;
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
