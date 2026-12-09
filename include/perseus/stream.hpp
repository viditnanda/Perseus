// stream.hpp -- algebraic Morse reduction of a based chain complex while it is generated.
//
// Cells arrive one at a time, faces before cofaces, together with one extra signal: finish(s)
// says that no further coface of s will arrive. Pairs (s, t) with [t : s] = +-1 and equal births
// are cancelled as soon as that is safe, so only the cells near the generation front, and the
// cells that survive, are ever held in memory.
//
// Cancelling (s, t) in the current complex C' (the standard reduction): every other coface r of s
// becomes r - [r : s][t : s] t, and t is deleted from the boundaries of its cofaces. Both steps need
// the cofaces of s, so s must be finished. The cofaces of t, present or future, only drop t: in the
// reduced complex a cell one dimension above t has its old boundary with t removed, and a future
// coface cannot contain s. So a cancelled t that is not yet finished is remembered, and dropped from
// the boundaries of cells that arrive later.
//
// Moves made while streaming, as in algebraic_morse:
//   collapse     s is finished and has exactly one live coface t (no fill-in);
//   coreduction  t has exactly one live face s, and s is finished (the other cofaces of s just lose s);
//   elimination  s is finished, t is a unit coface of least Markowitz cost, at most max_fill.
// What is left can go to algebraic_morse; the residual is a filtered chain homotopy equivalent of the
// input (pairs have equal births, so persistence and integral homology are unchanged; the cancelled
// pairs are the zero-length bars).
#pragma once
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <algorithm>
#include <limits>
#include "complex.hpp"

namespace perseus {

// Open addressing map int64 -> int32 with deletion (linear probing, backward-shift erase).
class IdMap {
 public:
    IdMap() { rehash(1024); }
    int32_t find(int64_t k) const {
        for (size_t h = slot(k);; h = (h + 1) & mask_) {
            if (keys_[h] == EMPTY) return -1;
            if (keys_[h] == k) return vals_[h];
        }
    }
    void insert(int64_t k, int32_t v) {
        if (2 * (n_ + 1) > keys_.size()) rehash(2 * keys_.size());
        size_t h = slot(k);
        while (keys_[h] != EMPTY && keys_[h] != k) h = (h + 1) & mask_;
        if (keys_[h] == EMPTY) ++n_;
        keys_[h] = k; vals_[h] = v;
    }
    void erase(int64_t k) {
        size_t i = slot(k);
        while (keys_[i] != k) { if (keys_[i] == EMPTY) return; i = (i + 1) & mask_; }
        for (size_t j = i;;) {
            j = (j + 1) & mask_;
            if (keys_[j] == EMPTY) break;
            const size_t home = slot(keys_[j]);
            // move j back to i unless its home lies cyclically in (i, j]
            const bool stay = (i <= j) ? (i < home && home <= j) : (i < home || home <= j);
            if (stay) continue;
            keys_[i] = keys_[j]; vals_[i] = vals_[j]; i = j;
        }
        keys_[i] = EMPTY; --n_;
    }
    size_t size() const { return n_; }

 private:
    static constexpr int64_t EMPTY = INT64_MIN;
    std::vector<int64_t> keys_;
    std::vector<int32_t> vals_;
    size_t n_ = 0, mask_ = 0;
    size_t slot(int64_t k) const {
        uint64_t x = (uint64_t)k + 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return (size_t)(x ^ (x >> 31)) & mask_;
    }
    void rehash(size_t m) {
        std::vector<int64_t> ok; std::vector<int32_t> ov;
        ok.swap(keys_); ov.swap(vals_);
        keys_.assign(m, EMPTY); vals_.assign(m, 0); mask_ = m - 1; n_ = 0;
        for (size_t i = 0; i < ok.size(); ++i) if (ok[i] != EMPTY) insert(ok[i], ov[i]);
    }
};

class StreamReducer {
 public:
    struct Stats { size_t added = 0, live = 0, peak_live = 0, pairs = 0, collapses = 0, coreductions = 0, eliminations = 0; };
    // Gaussian elimination of a finished s with a unit coface t is also allowed while streaming, when
    // its fill-in (Markowitz cost (live cofaces of s - 1)(faces of t - 1)) is at most max_fill
    int64_t max_fill = 8;

    // a cell of dimension d with boundary sum coef * face over earlier cells; returns its id
    int64_t add(int d, double birth, const std::vector<std::pair<int64_t, int64_t>>& boundary) {
        const int64_t id = next_++;
        const int32_t slot = alloc();
        Cell& c = pool_[slot];
        c.id = id; c.dim = d; c.birth = birth; c.finished = false; c.ncob = 0;
        c.bd.clear(); c.cob.clear();
        for (auto& e : boundary) {
            if (e.second == 0) continue;
            const int32_t fs = map_.find(e.first);
            if (fs < 0) {
                if (dead_tops_.find(e.first) >= 0) continue;    // a cancelled top cell: dropped
                free_slot(slot);
                throw std::invalid_argument("StreamReducer: face " + std::to_string(e.first) + " of a new cell is not live (never added, or finished and cancelled)");
            }
            const Cell& f = pool_[fs];
            if (f.dim != d - 1 || f.finished || f.birth > birth) {
                free_slot(slot);
                throw std::invalid_argument(f.dim != d - 1 ? "StreamReducer: face of wrong dimension"
                                            : f.finished ? "StreamReducer: new coface of a finished cell"
                                                         : "StreamReducer: a cell born before its face");
            }
            c.bd.push_back(e);
        }
        std::sort(c.bd.begin(), c.bd.end());
        merge(c.bd);
        for (auto& e : c.bd) { Cell& f = at(e.first); f.cob.push_back(id); ++f.ncob; }
        map_.insert(id, slot);
        ++st_.added; st_.live = map_.size(); st_.peak_live = std::max(st_.peak_live, st_.live);
        work_.push_back(id);
        drain();
        return id;
    }

    // no further coface of id will arrive
    void finish(int64_t id) {
        const int32_t s = map_.find(id);
        if (s < 0) { dead_tops_.erase(id); return; }
        pool_[s].finished = true;
        work_.push_back(id);
        for (int64_t r : pool_[s].cob) work_.push_back(r);
        drain();
    }

    // the live cells, renumbered by dimension and then order of arrival (fill-in can give a cell a
    // face that arrived after it, so arrival order alone is not faces-first)
    FilteredComplex residual(std::vector<int64_t>* orig = nullptr) const {
        std::vector<std::pair<int, int64_t>> ids;
        for (size_t s = 0; s < pool_.size(); ++s) if (pool_[s].id >= 0) ids.push_back({pool_[s].dim, pool_[s].id});
        std::sort(ids.begin(), ids.end());
        IdMap nid;
        FilteredComplex C;
        std::vector<std::pair<int32_t, int64_t>> b;
        if (orig) orig->clear();
        for (auto& di : ids) {
            const Cell& c = pool_[map_.find(di.second)];
            b.clear();
            for (auto& e : c.bd) b.push_back({nid.find(e.first), e.second});
            nid.insert(di.second, C.add_cell(c.dim, c.birth, b));
            if (orig) orig->push_back(di.second);
        }
        return C;
    }

    const std::vector<std::pair<int, double>>& zero() const { return zero_; }   // cancelled pairs: (degree, birth)
    const Stats& stats() const { return st_; }
    size_t unfinished_cancelled() const { return dead_tops_.size(); }

 private:
    struct Cell {
        int64_t id = -1;                                    // -1: a free slot
        int dim = 0; double birth = 0; bool finished = false;
        int32_t ncob = 0;                                   // live cofaces (exact)
        std::vector<std::pair<int64_t, int64_t>> bd;        // sorted by face id
        std::vector<int64_t> cob;                           // cofaces, possibly with dead entries
    };
    std::vector<Cell> pool_;                                // slots are reused, keeping their capacity
    std::vector<int32_t> free_;
    IdMap map_;                                             // live id -> slot
    IdMap dead_tops_;                                       // cancelled as the top of a pair, not yet finished
    std::vector<int64_t> work_;
    std::vector<std::pair<int, double>> zero_;
    int64_t next_ = 0;
    Stats st_;

    int32_t alloc() {
        if (!free_.empty()) { int32_t s = free_.back(); free_.pop_back(); return s; }
        if (pool_.size() >= (size_t)INT32_MAX) throw std::overflow_error("StreamReducer: more than 2^31 live cells");
        pool_.emplace_back();
        return (int32_t)(pool_.size() - 1);
    }
    void free_slot(int32_t s) {
        Cell& c = pool_[s];
        c.id = -1; c.bd.clear(); c.cob.clear();
        if (c.bd.capacity() > 64) std::vector<std::pair<int64_t, int64_t>>().swap(c.bd);
        if (c.cob.capacity() > 64) std::vector<int64_t>().swap(c.cob);
        free_.push_back(s);
    }
    bool alive(int64_t id) const { return map_.find(id) >= 0; }
    Cell& at(int64_t id) {
        const int32_t s = map_.find(id);
        if (s < 0) throw std::logic_error("StreamReducer: dead cell");
        return pool_[s];
    }
    void kill(int64_t id) { const int32_t s = map_.find(id); map_.erase(id); free_slot(s); }

    static void merge(std::vector<std::pair<int64_t, int64_t>>& v) {
        size_t w = 0;
        for (size_t i = 0; i < v.size(); ++i) {
            if (w && v[w - 1].first == v[i].first) v[w - 1].second += v[i].second; else v[w++] = v[i];
        }
        v.resize(w);
        v.erase(std::remove_if(v.begin(), v.end(), [](const std::pair<int64_t, int64_t>& e) { return e.second == 0; }), v.end());
    }
    static int64_t coef(const Cell& c, int64_t face) {
        auto it = std::lower_bound(c.bd.begin(), c.bd.end(), std::make_pair(face, INT64_MIN));
        return (it != c.bd.end() && it->first == face) ? it->second : 0;
    }
    static bool has_face(const Cell& c, int64_t face) { return coef(c, face) != 0; }
    void compact(Cell& c) {      // drop dead cofaces from the list
        size_t w = 0;
        for (int64_t r : c.cob) if (alive(r)) c.cob[w++] = r;
        c.cob.resize(w);
        std::sort(c.cob.begin(), c.cob.end()); c.cob.erase(std::unique(c.cob.begin(), c.cob.end()), c.cob.end());
    }

    // look for a move at cell x: a collapse with x as the face, a coreduction with x as the coface, or
    // an elimination of bounded fill-in with x as the face
    void try_cell(int64_t x) {
        const int32_t xs = map_.find(x);
        if (xs < 0) return;
        Cell& c = pool_[xs];
        if (c.finished && c.ncob == 1) {                    // collapse (x, t)
            compact(c);
            for (int64_t t : c.cob) {
                const Cell& T = at(t);
                int64_t e = coef(T, x);
                if ((e == 1 || e == -1) && T.birth == c.birth) { if (cancel(x, t, e)) ++st_.collapses; return; }
            }
        }
        if (c.bd.size() == 1) {                             // coreduction (s, x)
            const int64_t s = c.bd[0].first, e = c.bd[0].second;
            const Cell& S = at(s);
            if (S.finished && (e == 1 || e == -1) && S.birth == c.birth) { if (cancel(s, x, e)) ++st_.coreductions; return; }
        }
        if (c.finished && c.ncob > 1 && max_fill > 0) {     // elimination (x, t), least fill-in
            compact(c);
            int64_t best = -1, be = 0, cost = max_fill + 1;
            for (int64_t t : c.cob) {
                const Cell& T = at(t);
                int64_t e = coef(T, x);
                if (!((e == 1 || e == -1) && T.birth == c.birth)) continue;
                int64_t k = (int64_t)(c.ncob - 1) * (int64_t)(T.bd.size() - 1);
                if (k < cost) { cost = k; best = t; be = e; }
            }
            if (best >= 0 && cancel(x, best, be)) ++st_.eliminations;
        }
    }

    // cancel (s, t), [t : s] = e = +-1, s finished: the other cofaces r of s become r - [r : s] e t, and t
    // leaves the boundaries of its cofaces. Returns false (and changes nothing) if a coefficient would
    // overflow int64.
    bool cancel(int64_t s, int64_t t, int64_t e) {
        compact(at(s));
        const Cell& S = at(s);
        const Cell& T = at(t);
        std::vector<std::pair<int64_t, std::vector<std::pair<int64_t, int64_t>>>> upd;
        for (int64_t r : S.cob) {
            if (r == t) continue;
            const Cell& Rc = at(r);
            const int64_t c = coef(Rc, s);
            if (!c) continue;
            const int64_t f = c * e;                         // e = +-1
            std::vector<std::pair<int64_t, int64_t>> nb = Rc.bd;
            for (auto& y : T.bd) {
                int64_t v;
                if (__builtin_mul_overflow(f, y.second, &v) || v == INT64_MIN) return false;
                nb.push_back({y.first, -v});
            }
            std::sort(nb.begin(), nb.end());
            for (size_t i = 1; i < nb.size(); ++i)
                if (nb[i].first == nb[i - 1].first) {
                    int64_t w;
                    if (__builtin_add_overflow(nb[i - 1].second, nb[i].second, &w)) return false;
                }
            merge(nb);
            upd.push_back({r, std::move(nb)});
        }
        for (auto& u : upd) {
            const int64_t r = u.first;
            Cell& Rc = at(r);
            for (auto& y : Rc.bd) --at(y.first).ncob;
            for (auto& y : u.second) { Cell& Y = at(y.first); ++Y.ncob; if (!has_face(Rc, y.first)) Y.cob.push_back(r); }
            Rc.bd.swap(u.second);
            work_.push_back(r);
        }
        // t leaves the boundaries of its present cofaces; future ones drop it on arrival
        compact(at(t));
        for (int64_t r : at(t).cob) {
            Cell& Rc = at(r);
            Rc.bd.erase(std::remove_if(Rc.bd.begin(), Rc.bd.end(), [&](const std::pair<int64_t, int64_t>& y) { return y.first == t; }), Rc.bd.end());
            work_.push_back(r);
        }
        if (!at(t).finished) dead_tops_.insert(t, 0);
        for (auto& y : at(t).bd) if (y.first != s) { --at(y.first).ncob; work_.push_back(y.first); }
        for (auto& y : at(s).bd) { --at(y.first).ncob; work_.push_back(y.first); }
        zero_.push_back({at(s).dim, at(s).birth});
        kill(s); kill(t);
        ++st_.pairs; st_.live = map_.size();
        return true;
    }

    void drain() { while (!work_.empty()) { int64_t x = work_.back(); work_.pop_back(); try_cell(x); } }
};

// ---- a uniform cubical grid, streamed along its last (slowest) axis ---------------------------------
// Top cells are given slab by slab: slab(k, out) fills out with the births of the top cells whose
// last coordinate is k (axis 0 fastest, as in build_cubical; infinity = absent). Cells use doubled
// coordinates; along the last axis, layer 2k (the hyperplane between slabs k-1 and k) is emitted once
// slabs k-1 and k are known, and layer 2k-1 (the inside of slab k-1) right after it, so faces always
// come first. A layer's cells are finished once both neighbouring layers have been emitted. Births are
// the minimum over the top cells containing the cell, as in build_cubical. Periodic axes are not
// supported here.
template <class SlabFn>
void stream_cubical(const std::vector<int64_t>& ext, SlabFn slab, StreamReducer& R) {
    const int d = (int)ext.size();
    if (d < 1) throw std::invalid_argument("stream_cubical: empty grid");
    const double INF = std::numeric_limits<double>::infinity();
    const int m = d - 1;                                    // axes inside a layer
    std::vector<int64_t> L(m), stride(m);
    int64_t lsize = 1, nslab = 1;
    for (int i = 0; i < m; ++i) { L[i] = 2 * ext[i] + 1; stride[i] = lsize; lsize *= L[i]; nslab *= ext[i]; }
    const int64_t E = ext[m];
    // births of a layer's cells from the top values it sees (per slab cell), min-propagated in the layer
    auto layer_births = [&](const std::vector<double>& top, std::vector<double>& b) {
        b.assign(lsize, INF);
        std::vector<int64_t> a(m, 0);
        for (int64_t t = 0; t < nslab; ++t) {
            int64_t pos = 0; for (int i = 0; i < m; ++i) pos += (2 * a[i] + 1) * stride[i];
            b[pos] = top[t];
            for (int i = 0; i < m; ++i) { if (++a[i] < ext[i]) break; a[i] = 0; }
        }
        for (int ax = 0; ax < m; ++ax)
            for (int64_t pos = 0; pos < lsize; ++pos) {
                int64_t c = (pos / stride[ax]) % L[ax];
                if (c & 1) continue;
                double v = INF;
                if (c > 0) v = std::min(v, b[pos - stride[ax]]);
                if (c + 1 < L[ax]) v = std::min(v, b[pos + stride[ax]]);
                b[pos] = v;
            }
    };
    // in-layer positions by in-layer dimension
    std::vector<std::vector<int64_t>> bydim(m + 1);
    for (int64_t pos = 0; pos < lsize; ++pos) {
        int k = 0; for (int i = 0; i < m; ++i) k += ((pos / stride[i]) % L[i]) & 1;
        bydim[k].push_back(pos);
    }
    // emit one layer: odd = inside a slab (the last coordinate is an interval); its last-axis faces
    // are the layers below (lo) and above (hi)
    std::vector<std::pair<int64_t, int64_t>> bd;
    auto emit = [&](const std::vector<double>& b, bool odd, const std::vector<int64_t>* lo,
                    const std::vector<int64_t>* hi, std::vector<int64_t>& id) {
        id.assign(lsize, -1);
        for (int k = 0; k <= m; ++k)
            for (int64_t pos : bydim[k]) {
                if (b[pos] == INF) continue;
                bd.clear(); int j = 0;
                for (int i = 0; i < m; ++i) {
                    int64_t c = (pos / stride[i]) % L[i];
                    if (!(c & 1)) continue;
                    int64_t s = (j & 1) ? -1 : 1;
                    bd.push_back({id[pos + stride[i]], s}); bd.push_back({id[pos - stride[i]], -s});
                    ++j;
                }
                if (odd) {               // the last axis comes after all in-layer axes
                    int64_t s = (j & 1) ? -1 : 1;
                    bd.push_back({(*hi)[pos], s}); bd.push_back({(*lo)[pos], -s});
                }
                id[pos] = R.add(k + (odd ? 1 : 0), b[pos], bd);
            }
    };
    auto finish_layer = [&](const std::vector<int64_t>& id) { for (int64_t x : id) if (x >= 0) R.finish(x); };
    std::vector<double> prev(nslab, INF), cur(nslab), both(nslab), b;
    std::vector<int64_t> idEven, idPrevEven, idOdd;        // layer 2k, layer 2k-2, scratch
    for (int64_t k = 0; k <= E; ++k) {
        if (k < E) slab(k, cur); else std::fill(cur.begin(), cur.end(), INF);
        for (int64_t t = 0; t < nslab; ++t) both[t] = std::min(prev[t], cur[t]);
        idPrevEven.swap(idEven);
        layer_births(both, b);
        emit(b, false, nullptr, nullptr, idEven);          // layer 2k
        if (k > 0) {                                       // layer 2k-1, inside slab k-1
            layer_births(prev, b);
            emit(b, true, &idPrevEven, &idEven, idOdd);
            finish_layer(idOdd);
            finish_layer(idPrevEven);                      // layer 2k-2: both neighbours emitted
        }
        prev.swap(cur);
    }
    finish_layer(idEven);                                  // the top layer 2E
}

}  // namespace perseus
