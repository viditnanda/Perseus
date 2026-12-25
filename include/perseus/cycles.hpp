// cycles.hpp -- representative cycles for the bars of a filtered based chain complex.
//
// Input: the pairing (birth cell s, death cell t) of a persistence reduction, for ONE total order of the
// cells refining the filtration, and the boundary operator. The cycles are computed on demand, for the bars
// asked for, after the barcode:
//   * finite bar (s, t): start from d(t) and cancel its latest cell l against the column of l's own death
//     cell, until the latest cell is s. The result is the reduced column R_t = d(t + earlier cells): a
//     cycle whose latest cell is s, bounding as soon as t enters and not before;
//   * essential bar s: reduce d(s) to zero the same way, keeping track of the chain; that chain is a cycle
//     whose latest cell is s.
// Every column met on the way is a column of the standard reduction; it is reduced once and kept. Columns
// whose latest cell is already the right one (apparent pairs, most of a Rips complex) are read off the
// boundary and never stored. Nothing here knows about simplices: any complex over any field will do.
//
// Over Q the pairing comes from one run modulo a prime dividing no pivot value (docs/CERTIFICATE.md, Lemma 2:
// same pivots, same pairs), and the columns are computed over Q (int64, big rationals on overflow) and scaled
// to primitive integer cycles. For a prime p dividing no pivot value (p not in the certificate's candidates)
// the same cycles, read mod p, represent the F_p bars. See docs/CERTIFICATE.md, section 8, for the proofs.
//
// The method is the cohomology-then-homology ("involuted") scheme of Cufar and Virk, made lazy: only the
// columns needed by the requested bars are ever formed.
#pragma once
#include "certify.hpp"
#include "explicit_engine.hpp"
#include "rips_engine.hpp"
#include <queue>
#include <unordered_map>
#include <chrono>

namespace perseus {
namespace cycles {

struct Cycle {
    double birth, death;                  // death = +inf for an essential class
    std::vector<int32_t> cells;           // terms() blocks of `stride` integers: the vertices of a simplex, or a cell id
    std::vector<BigInt> coef;             // Q: a primitive integer cycle, latest cell positive; F_p: residues, latest cell 1
    size_t terms() const { return coef.size(); }
};
struct CycleSet {
    std::vector<std::vector<Cycle>> deg;  // per degree, sorted by (birth, death) like the barcode
    std::vector<int> stride;              // integers per cell, per degree
    bool simplicial = false;              // cells are named by their vertices, not by an id
    uint64_t pairing_prime = 0;           // the field the pairing was computed over
    std::string arithmetic;               // "F_p", "int64" or "int64, big rationals in degree ..."
    double seconds_pairing = 0, seconds_cycles = 0;
};

// --- the solver ---------------------------------------------------------------------------------------
// Model: typedef Cell (operator<: filtration order inside a degree, operator==, struct Hash);
//        boundary(k, cell, out): the (k-1)-cells of a k-cell with integer coefficients, k >= 1;
//        partner(k, cell, t): the death cell (dimension k+1) paired with a k-cell; false if there is none.
template <class Model, class R>
class Solver {
public:
    typedef typename Model::Cell Cell;
    typedef typename R::T T;
    typedef std::vector<std::pair<Cell, T>> Chain;      // latest cell first
    // columns are boundaries of (k+1)-cells, entries k-cells; track: also keep the chains they bound
    Solver(const Model& m, const R& r, int k_, bool track_) : X(m), ring(r), k(k_), track(track_) {}

    Chain finite(const Cell& s, const Cell& t) {
        auto it = memo.find(s); if (it != memo.end()) return it->second.red;
        run(t, &s);
        if (overflowed()) return Chain();
        auto j = memo.find(s); if (j == memo.end()) throw std::logic_error("cycles: a reduction missed its birth cell");
        return j->second.red;
    }
    // the cycle e - (chain of earlier cells) for a (k+1)-cell e whose boundary reduces to zero
    Chain essential(const Cell& e) { run(e, nullptr); return std::move(kernel); }
    bool overflowed() const { return flag(ring, 0); }
private:
    struct Later { bool operator()(const std::pair<Cell, T>& a, const std::pair<Cell, T>& b) const { return a.first < b.first; } };
    typedef std::priority_queue<std::pair<Cell, T>, std::vector<std::pair<Cell, T>>, Later> Heap;
    struct Column { Chain red, chain; };         // d(chain) = red
    struct Frame { Cell t; bool stop; Cell s; Heap h, v; };
    const Model& X; const R& ring; int k; bool track;
    std::unordered_map<Cell, Column, typename Cell::Hash> memo;    // by birth cell
    Chain kernel;
    std::vector<std::pair<Cell, int64_t>> bd;

    template <class Q> static auto flag(const Q& q, int) -> decltype(bool(q.overflow)) { return q.overflow; }
    template <class Q> static bool flag(const Q&, long) { return false; }
    bool pop(Heap& h, std::pair<Cell, T>& out) const {
        while (!h.empty()) {
            out = h.top(); h.pop();
            while (!h.empty() && h.top().first == out.first) { out.second = ring.add(out.second, h.top().second); h.pop(); }
            if (!ring.is_zero(out.second)) return true;
        }
        return false;
    }
    Chain drain(Heap& h) const { Chain c; std::pair<Cell, T> e; while (pop(h, e)) c.push_back(e); return c; }
    void open(std::vector<Frame>& st, const Cell& t, const Cell* s) {
        st.emplace_back(); Frame& f = st.back(); f.t = t; f.stop = s != nullptr; if (s) f.s = *s;
        X.boundary(k + 1, t, bd);
        for (auto& e : bd) { T c = ring.from_int(e.second); if (!ring.is_zero(c)) f.h.push({e.first, c}); }
        if (track) f.v.push({t, ring.one()});
    }
    void run(const Cell& t0, const Cell* s0) {
        std::vector<Frame> st; open(st, t0, s0);
        std::pair<Cell, T> low;
        while (!st.empty()) {
            Frame& f = st.back();
            const bool any = pop(f.h, low);
            if (overflowed()) return;
            if (!any) {
                if (f.stop) throw std::logic_error("cycles: a paired column reduced to zero");
                kernel = drain(f.v); st.pop_back(); continue;
            }
            if (f.stop && low.first == f.s) {
                Column c; c.red.push_back(low); { Chain r = drain(f.h); c.red.insert(c.red.end(), r.begin(), r.end()); }
                if (track) c.chain = drain(f.v);
                memo.emplace(f.s, std::move(c)); st.pop_back(); continue;
            }
            auto it = memo.find(low.first);
            if (it != memo.end()) {                          // cancel against a reduced column
                const Column& c = it->second;
                const T m = ring.neg(ring.mul(low.second, ring.inv(c.red[0].second)));
                for (size_t i = 1; i < c.red.size(); ++i) f.h.push({c.red[i].first, ring.mul(m, c.red[i].second)});
                if (track) for (auto& e : c.chain) f.v.push({e.first, ring.mul(m, e.second)});
                continue;
            }
            Cell t;
            if (!X.partner(k, low.first, t)) throw std::logic_error("cycles: the latest cell of a boundary has no partner");
            // the boundary of t may already be reduced: then use it without storing it
            X.boundary(k + 1, t, bd);
            Cell last{}; T lc = ring.zero(); bool found = false;
            {
                Heap g; for (auto& e : bd) { T c = ring.from_int(e.second); if (!ring.is_zero(c)) g.push({e.first, c}); }
                std::pair<Cell, T> e; if (pop(g, e)) { last = e.first; lc = e.second; found = true; }
            }
            if (found && last == low.first) {
                const T m = ring.neg(ring.mul(low.second, ring.inv(lc)));
                f.h.push(low);
                for (auto& e : bd) { T c = ring.from_int(e.second); if (!ring.is_zero(c)) f.h.push({e.first, ring.mul(m, c)}); }
                if (track) f.v.push({t, m});
                continue;
            }
            f.h.push(low);                                   // reduce t's column first, then come back
            const Cell s = low.first;
            open(st, t, &s);
        }
    }
};

// --- models -------------------------------------------------------------------------------------------
// any explicit complex. Cells of degree k are the local indices of Prepared, which are the filtration order.
struct ExplicitModel {
    struct Cell {
        int32_t i = -1;
        bool operator<(const Cell& o) const { return i < o.i; }
        bool operator==(const Cell& o) const { return i == o.i; }
        struct Hash { size_t operator()(const Cell& c) const { return std::hash<int32_t>()(c.i); } };
    };
    const Prepared& P; int dmax; ExplicitPairs pairs;
    std::vector<std::vector<int32_t>> verts;                 // simplicial complexes: sorted vertices of each cell, flat
    ExplicitModel(const Prepared& p, int maxdim) : P(p), dmax(std::min(maxdim, p.D)) { P.build_boundaries(); }

    // the complex is simplicial: name the cells by their vertices (labels[i] for the i-th 0-cell by global id)
    void name_by_vertices(const std::vector<int32_t>& labels = {}) {
        verts.assign(P.D + 1, {});
        if (P.D < 0) return;
        for (int32_t g : P.cells[0]) verts[0].push_back(labels.empty() ? g : labels.at(g));
        std::vector<int32_t> u;
        for (int k = 1; k <= P.D; ++k) for (size_t s = 0; s < P.count(k); ++s) {
            u.clear();
            for (int64_t e = P.bd_off[k][s]; e < P.bd_off[k][s + 1]; ++e)
                for (int q = 0; q < k; ++q) u.push_back(verts[k - 1][(size_t)P.bd_row[k][e] * k + q]);
            std::sort(u.begin(), u.end()); u.erase(std::unique(u.begin(), u.end()), u.end());
            if ((int)u.size() != k + 1) throw std::logic_error("cycles: a cell of a simplicial complex is not a simplex");
            verts[k].insert(verts[k].end(), u.begin(), u.end());
        }
    }
    int maxdim() const { return dmax; }
    Barcode pair(uint64_t p) {
        pairs.death.assign(std::max(0, dmax + 1), {});
        for (int k = 0; k <= dmax; ++k) pairs.death[k].assign(P.count(k), ExplicitPairs::NONE);
        ExplicitBackend be(P, dmax, ExplicitBackend::COHOMOLOGY); be.pairs = &pairs;
        return run_field(be, p, 0, dmax, nullptr).bars;
    }
    void boundary(int k, const Cell& c, std::vector<std::pair<Cell, int64_t>>& out) const {
        out.clear();
        for (int64_t e = P.bd_off[k][c.i]; e < P.bd_off[k][c.i + 1]; ++e) out.push_back({Cell{P.bd_row[k][e]}, P.bd_coef[k][e]});
    }
    bool partner(int k, const Cell& c, Cell& t) const {
        t.i = pairs.death[k][c.i]; return t.i >= 0;
    }
    // f(s, has_death, t, birth, death) for every bar of positive length
    template <class F> void for_each_bar(int k, F&& f) const {
        if (k > dmax) return;
        for (size_t s = 0; s < P.count(k); ++s) {
            int32_t t = pairs.death[k][s];
            if (t == ExplicitPairs::NONE) continue;
            double b = P.birth[k][s];
            if (t == ExplicitPairs::ESSENTIAL) f(Cell{(int32_t)s}, false, Cell{}, b, std::numeric_limits<double>::infinity());
            else if (P.birth[k + 1][t] > b) f(Cell{(int32_t)s}, true, Cell{t}, b, P.birth[k + 1][t]);
        }
    }
    bool simplicial() const { return !verts.empty(); }
    int stride(int k) const { return verts.empty() ? 1 : k + 1; }
    void name(int k, const Cell& c, std::vector<int32_t>& out) const {
        if (verts.empty()) out.push_back(P.cells[k][c.i]);
        else out.insert(out.end(), verts[k].begin() + (size_t)c.i * (k + 1), verts[k].begin() + (size_t)(c.i + 1) * (k + 1));
    }
};

// the implicit Rips engine: the boundary and the implicit pairs are generated on the fly
struct RipsModel {
    typedef RipsBackend::Cell Cell;
    RipsBackend& B; RipsPairs pairs;
    explicit RipsModel(RipsBackend& b) : B(b) {}
    int maxdim() const { return B.maxdim(); }
    Barcode pair(uint64_t p) {
        B.start_pairs(pairs); B.pairs = &pairs;
        Barcode bars;
        try { bars = run_field(B, p, 0, B.maxdim(), nullptr).bars; } catch (...) { B.pairs = nullptr; throw; }
        B.pairs = nullptr; return bars;
    }
    void boundary(int k, const Cell& c, std::vector<std::pair<Cell, int64_t>>& out) const { B.cell_boundary(k, c, out); }
    bool partner(int k, const Cell& c, Cell& t) const { return B.cell_partner(k, c, pairs, t); }
    template <class F> void for_each_bar(int k, F&& f) const {
        for (auto& st : pairs.finite_list(k)) {
            Cell s = B.cell_of(k, st.first), t = B.cell_of(k + 1, st.second);
            double b = B.cell_birth(k, s), d = B.cell_birth(k + 1, t);
            if (d > b) f(s, true, t, b, d);
        }
        for (auto i : pairs.essential[k]) { Cell s = B.cell_of(k, i); f(s, false, Cell{}, B.cell_birth(k, s), std::numeric_limits<double>::infinity()); }
    }
    bool simplicial() const { return true; }
    int stride(int k) const { return k + 1; }
    void name(int k, const Cell& c, std::vector<int32_t>& out) const { int32_t v[32]; B.cell_vertices(k, c, v); out.insert(out.end(), v, v + k + 1); }
};

// --- driver -------------------------------------------------------------------------------------------
// smallest prime dividing no pivot value: the pairing over it is the pairing over Q
inline uint64_t pairing_prime(const Certificate& cert) {
    if (cert.mode == "fast") throw std::invalid_argument("cycles over Q need the proved mode (the default), not mode 'fast'");
    if (!cert.barcode_ok) throw std::runtime_error("cycles: the Q barcode is not certified");
    for (uint64_t p = 2;; ++p) {
        if (!is_prime64(p)) continue;
        bool ok = true;
        for (auto& v : cert.values) {
            if (!v.ok) throw std::runtime_error("cycles: a pivot value is missing from the certificate");
            if (v.num.abs().mod_small(p) == 0 || v.den.abs().mod_small(p) == 0) { ok = false; break; }
        }
        if (ok) return p;
    }
}

namespace detail {
struct Job { bool finite; double b, d; };
// the cycles of degree k over one ring; false if int64 rationals overflowed
template <class Model, class R>
bool degree(const Model& X, const R& ring, int k, double min_length, bool rational, std::vector<Cycle>& out) {
    typedef typename Model::Cell Cell;
    typedef typename R::T T;
    typedef std::vector<std::pair<Cell, T>> Chain;
    Solver<Model, R> fin(X, ring, k, false), ess(X, ring, k - 1, true);
    out.clear();
    bool ok = true;
    X.for_each_bar(k, [&](const Cell& s, bool finite, const Cell& t, double b, double d) {
        if (!ok || !(d - b >= min_length)) return;
        Chain c = finite ? fin.finite(s, t) : (k == 0 ? Chain{{s, ring.one()}} : ess.essential(s));
        if (fin.overflowed()) { ok = false; return; }
        Cycle z; z.birth = b; z.death = d;
        std::vector<BigInt> num, den; BigInt L(1), G(0);
        const T unit = rational ? ring.one() : ring.inv(c.at(0).second);
        for (auto& e : c) {
            X.name(k, e.first, z.cells);
            Pivot pv; pv.k = k; ring.store(ring.mul(unit, e.second), pv);
            if (rational) {
                if (pv.den.neg) { pv.num = -pv.num; pv.den = -pv.den; }
                L = L / gcd(L, pv.den) * pv.den; num.push_back(pv.num); den.push_back(pv.den);
            } else z.coef.push_back(BigInt::from_u64(pv.res[0]));
        }
        if (fin.overflowed()) { ok = false; return; }
        if (rational) {
            for (size_t i = 0; i < num.size(); ++i) { num[i] = num[i] * (L / den[i]); G = G.is_zero() ? num[i].abs() : gcd(G, num[i].abs()); }
            const bool flip = num.at(0).neg;
            for (auto& x : num) { x = x / G; if (flip) x = -x; }
            z.coef = std::move(num);
        }
        out.push_back(std::move(z));
    });
    if (ok) std::stable_sort(out.begin(), out.end(), [](const Cycle& a, const Cycle& b) { return a.birth != b.birth ? a.birth < b.birth : a.death < b.death; });
    return ok;
}
}

// cert != nullptr: over Q, with the certificate of the barcode, which must come from the SAME boundary matrix and
// cell order as the model (a complex reduced first has other pivot values, hence another list of primes); otherwise over F_p. `bars` is the barcode
// already computed; the pairing run must reproduce it.
template <class Model>
CycleSet compute(Model& X, const Certificate* cert, uint64_t p, const Barcode& bars, double min_length = 0) {
    auto t0 = std::chrono::steady_clock::now();
    CycleSet S; S.simplicial = X.simplicial(); S.pairing_prime = cert ? pairing_prime(*cert) : p;
    Barcode again = X.pair(S.pairing_prime);
    auto t1 = std::chrono::steady_clock::now(); S.seconds_pairing = std::chrono::duration<double>(t1 - t0).count();
    for (int k = 0; k <= X.maxdim(); ++k) {
        std::vector<Bar> a = k < (int)bars.size() ? bars[k] : std::vector<Bar>(), b = k < (int)again.size() ? again[k] : std::vector<Bar>();
        for (auto* v : {&a, &b}) v->erase(std::remove_if(v->begin(), v->end(), [](const Bar& x) { return !(x.death > x.birth); }), v->end());
        if (a != b) throw std::logic_error("cycles: the pairing run does not reproduce the barcode in degree " + std::to_string(k));
    }
    S.deg.resize(std::max(0, X.maxdim() + 1)); S.arithmetic = cert ? "int64" : "F_" + std::to_string(p);
    std::string big;
    for (int k = 0; k <= X.maxdim(); ++k) {
        S.stride.push_back(X.stride(k));
        if (cert) {
            Q64 q;
            if (!detail::degree(X, q, k, min_length, true, S.deg[k])) {
                detail::degree(X, QHyb(), k, min_length, true, S.deg[k]);
                big += (big.empty() ? " " : ", ") + std::to_string(k);
            }
        } else if (p == 2) detail::degree(X, GF2(), k, min_length, false, S.deg[k]);
        else if (p < (1ULL << 31)) detail::degree(X, Mont<uint32_t, 1>({p}), k, min_length, false, S.deg[k]);
        else detail::degree(X, Mont<uint64_t, 1>({p}), k, min_length, false, S.deg[k]);
    }
    if (!big.empty()) S.arithmetic += ", big rationals in degree" + big;
    S.seconds_cycles = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    return S;
}

} // namespace cycles
} // namespace perseus
