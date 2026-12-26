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
//
// Cocycles are the same computation upside down. For a finite bar (s, t): start from the coboundary of s and cancel its
// EARLIEST cell l against the column of l's own birth cell, until the earliest cell is t. The chain
// c = s + (later k-cells) is then a cochain that vanishes on K_u for u < birth, is a cocycle on K_u for u < death, and
// is non-zero in H^k(K_u) for birth <= u < death; for an essential bar the coboundary is cancelled completely. The
// pairing is the one of the cycles (docs/CERTIFICATE.md, section 9). Only the cochains are stored: coboundaries are
// long and are generated again when needed, as in Ripser.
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
    // Q: a primitive integer cycle, latest cell positive; F_p: residues, latest cell 1. (Cocycles: earliest cell.)
    std::vector<int64_t> coef;            // or, if one of them has more than 62 bits:
    std::vector<BigInt> big;
    size_t terms() const { return big.empty() ? coef.size() : big.size(); }
    bool negative(size_t j) const { return big.empty() ? coef[j] < 0 : big[j].neg; }
    std::string str(size_t j) const { return big.empty() ? std::to_string(coef[j]) : big[j].str(); }
};
struct CycleSet {
    std::vector<std::vector<Cycle>> deg;  // per degree, sorted by (birth, death) like the barcode
    std::vector<int> stride;              // integers per cell, per degree
    bool simplicial = false;              // cells are named by their vertices, not by an id
    uint64_t pairing_prime = 0;           // the field the pairing was computed over
    std::string arithmetic;               // "F_p", "int64" or "int64, big rationals in degree ..."
    double seconds_pairing = 0, seconds_cycles = 0;
};

// what to compute: cycles or cocycles, in which degrees (empty: all), for bars of which length
struct Request {
    bool co = false; double min_length = 0; std::vector<int> degrees;
    bool wants(int k) const { return degrees.empty() || std::find(degrees.begin(), degrees.end(), k) != degrees.end(); }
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

// The dual solver, on k-cochains. Model, in addition: coboundary(k, cell, f) calls f(cell, coefficient) on the
// (k+1)-cells, except possibly on cells proved never to be pivots; birth_of(k, t, s): the k-cell s paired with t.
template <class Model, class R>
class CoSolver {
public:
    typedef typename Model::Cell Cell;
    typedef typename R::T T;
    typedef std::vector<std::pair<Cell, T>> Chain;      // earliest cell first
    CoSolver(const Model& m, const R& r, int k_) : X(m), ring(r), k(k_) {}
    // the cocycle of the bar born with s and killed by *t (nullptr: essential)
    Chain cocycle(const Cell& s, const Cell* t) {
        if (t) {
            Cell e; T c;
            if (earliest(s, e, c) && e == *t) return Chain{{s, ring.one()}};
            auto it = memo.find(*t); if (it != memo.end()) return it->second.chain;
        }
        run(s, t);
        if (overflowed()) return Chain();
        return t ? memo.at(*t).chain : std::move(kernel);
    }
    bool overflowed() const { return flag(ring, 0); }
private:
    typedef std::pair<Cell, T> Term;
    struct Earlier { bool operator()(const Term& a, const Term& b) const { return b.first < a.first; } };
    // the working coboundary: sorted runs, the ones already merged in `heap`
    typedef std::priority_queue<Term, std::vector<Term>, Earlier> Heap;
    struct Column { Chain chain; T low; };       // the coboundary of chain starts with low * (its death cell)
    struct Frame { Cell s; bool stop; Cell t; Heap h; Chain v; };
    const Model& X; const R& ring; int k;
    std::unordered_map<Cell, Column, typename Cell::Hash> memo;     // by death cell
    Chain kernel;

    template <class Q> static auto flag(const Q& q, int) -> decltype(bool(q.overflow)) { return q.overflow; }
    template <class Q> static bool flag(const Q&, long) { return false; }
    bool earliest(const Cell& s, Cell& e, T& c) const {
        bool any = false; e = Cell{}; c = ring.zero();
        X.coboundary(k, s, [&](const Cell& x, int64_t a) {
            if (any && !(x < e)) return;
            const T y = ring.from_int(a); if (ring.is_zero(y)) return;
            e = x; c = y; any = true;
        });
        return any;
    }
    // f.v += m * s, f.h += m * d(s)
    void add(Frame& f, const Cell& s, const T& m) const {
        f.v.push_back({s, m});
        X.coboundary(k, s, [&](const Cell& x, int64_t a) {
            if (a == 1) f.h.push({x, m}); else { const T y = ring.mul(m, ring.from_int(a)); if (!ring.is_zero(y)) f.h.push({x, y}); }
        });
    }
    bool pop(Heap& h, Term& out) const {
        while (!h.empty()) {
            out = h.top(); h.pop();
            while (!h.empty() && h.top().first == out.first) { out.second = ring.add(out.second, h.top().second); h.pop(); }
            if (!ring.is_zero(out.second)) return true;
        }
        return false;
    }
    Chain collect(Chain& v) const {
        std::sort(v.begin(), v.end(), [](const Term& a, const Term& b) { return a.first < b.first; });
        Chain c;
        for (size_t i = 0; i < v.size();) {
            Term e = v[i++]; while (i < v.size() && v[i].first == e.first) e.second = ring.add(e.second, v[i++].second);
            if (!ring.is_zero(e.second)) c.push_back(e);
        }
        return c;
    }
    void open(std::vector<Frame>& st, const Cell& s, const Cell* t) const {
        st.emplace_back(); Frame& f = st.back(); f.s = s; f.stop = t != nullptr; if (t) f.t = *t;
        add(f, s, ring.one());
    }
    void run(const Cell& s0, const Cell* t0) {
        std::vector<Frame> st; open(st, s0, t0);
        Term low;
        while (!st.empty()) {
            Frame& f = st.back();
            const bool any = pop(f.h, low);
            if (overflowed()) return;
            if (!any) {
                if (f.stop) throw std::logic_error("cocycles: a paired column reduced to zero");
                kernel = collect(f.v); st.pop_back(); continue;
            }
            if (f.stop && low.first == f.t) { memo.emplace(f.t, Column{collect(f.v), low.second}); st.pop_back(); continue; }
            auto it = memo.find(low.first);
            if (it != memo.end()) {
                const T m = ring.neg(ring.mul(low.second, ring.inv(it->second.low)));
                f.h.push(low); for (auto& e : it->second.chain) add(f, e.first, ring.mul(m, e.second));
                continue;
            }
            Cell s, e; T c;
            if (!X.birth_of(k, low.first, s)) throw std::logic_error("cocycles: the earliest cell of a coboundary has no partner");
            f.h.push(low);
            if (earliest(s, e, c) && e == low.first) { add(f, s, ring.neg(ring.mul(low.second, ring.inv(c)))); continue; }
            const Cell t = low.first;                        // reduce s's column first, then come back
            open(st, s, &t);
        }
    }
};

namespace detail {
template <class Q> auto overflow(const Q& q, int) -> decltype(bool(q.overflow)) { return q.overflow; }
template <class Q> bool overflow(const Q&, long) { return false; }
// one chain, latest or earliest cell first, as a Cycle: primitive integers over Q, leading coefficient 1 over F_p.
// name(cell, out) appends the name of a cell
template <class R, class Chain, class Name>
void append(const R& ring, bool rational, const Chain& c, Name&& name, double b, double d, std::vector<Cycle>& out) {
    typedef typename R::T T;
    Cycle z; z.birth = b; z.death = d;
    const T unit = rational ? ring.one() : ring.inv(c.at(0).second);
    Pivot pv{};
    if (!rational) {
        z.coef.reserve(c.size());
        for (auto& e : c) { name(e.first, z.cells); ring.store(ring.mul(unit, e.second), pv); z.coef.push_back((int64_t)pv.res[0]); }
        out.push_back(std::move(z)); return;
    }
    std::vector<BigInt> num, den; BigInt L(1), G(0);
    for (auto& e : c) {
        name(e.first, z.cells); ring.store(e.second, pv);
        if (pv.den.neg) { pv.num = -pv.num; pv.den = -pv.den; }
        L = L / gcd(L, pv.den) * pv.den; num.push_back(pv.num); den.push_back(pv.den);
    }
    for (size_t i = 0; i < num.size(); ++i) { num[i] = num[i] * (L / den[i]); G = G.is_zero() ? num[i].abs() : gcd(G, num[i].abs()); }
    const bool flip = num.at(0).neg; bool small = true;
    for (auto& x : num) { x = x / G; if (flip) x = -x; small = small && x.bits() <= 62; }
    if (small) for (auto& x : num) { const int64_t v = (int64_t)x.to_u64(); z.coef.push_back(x.neg ? -v : v); }
    else z.big = std::move(num);
    out.push_back(std::move(z));
}
inline void sort_bars(std::vector<Cycle>& out) {
    std::stable_sort(out.begin(), out.end(), [](const Cycle& a, const Cycle& b) { return a.birth != b.birth ? a.birth < b.birth : a.death < b.death; });
}
}

// --- models -------------------------------------------------------------------------------------------
// any explicit complex. Cells of degree k are the local indices of Prepared, which are the filtration order.
struct ExplicitModel {
    struct Cell {
        int32_t i = -1;
        bool operator<(const Cell& o) const { return i < o.i; }
        bool operator==(const Cell& o) const { return i == o.i; }
        struct Hash { size_t operator()(const Cell& c) const { return std::hash<int32_t>()(c.i); } };
    };
    const Prepared& P; int dmax; ExplicitPairs pairs; uint64_t paired = 0; Barcode bars;   // paired: the prime of `pairs`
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
        paired = 0; bars = run_field(be, p, 0, dmax, nullptr).bars; paired = p; return bars;
    }
    void boundary(int k, const Cell& c, std::vector<std::pair<Cell, int64_t>>& out) const {
        out.clear();
        for (int64_t e = P.bd_off[k][c.i]; e < P.bd_off[k][c.i + 1]; ++e) out.push_back({Cell{P.bd_row[k][e]}, P.bd_coef[k][e]});
    }
    bool partner(int k, const Cell& c, Cell& t) const {
        t.i = pairs.death[k][c.i]; return t.i >= 0;
    }
    template <class F> void coboundary(int k, const Cell& c, F&& f) const {
        if (k < P.D) for (int64_t e = P.cob_off[k][c.i]; e < P.cob_off[k][c.i + 1]; ++e) f(Cell{P.cob_row[k][e]}, P.cob_coef[k][e]);
    }
    mutable std::vector<std::vector<int32_t>> birth;          // the pairing read backwards, made when cocycles are asked for
    void invert(int k) const {
        birth.resize(dmax + 1); birth[k].assign(k < P.D ? P.count(k + 1) : 0, -1);
        for (size_t s = 0; s < P.count(k); ++s) if (pairs.death[k][s] >= 0) birth[k][pairs.death[k][s]] = (int32_t)s;
    }
    bool birth_of(int k, const Cell& t, Cell& s) const { s.i = birth[k][t.i]; return s.i >= 0; }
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
    bool direct(int, bool) const { return false; }                  // RipsModel only
    template <class R> void direct_degree(const R&, int, uint64_t, const Request&, std::vector<Cycle>&, Barcode&) {}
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
    RipsBackend& B; RipsPairs pairs; uint64_t paired = 0; Barcode bars;
    explicit RipsModel(RipsBackend& b) : B(b) {}
    // Cocycles mostly need no second pass. Degree 0 is a union-find. Over a field the run that gives the barcode also has the
    // cocycles of every degree in its hands: `hint` tells pair() that they will be asked for, and they wait in `ready`.
    Request hint; std::vector<std::vector<Cycle>> ready; std::vector<bool> taken; uint64_t ready_for = 0;
    // Over Q the H1 engine is run once more, over Q. For maxdim >= 2 the certificate comes from another order of the cells
    // inside a level than that engine's: its primes would not cover these cocycles, so they come from the pairing.
    bool direct(int k, bool rational) const { return k == 0 || !rational || (k == 1 && B.maxdim() == 1 && B.use_h1_engine); }
    template <class R> struct Sink {
        RipsModel& X; const R& ring; const Request& q; bool rational; std::vector<std::vector<Cycle>>& out;
        typedef typename R::T T;
        bool length(int k, double b, int r, double& d) const {
            d = r < 0 ? std::numeric_limits<double>::infinity() : X.B.level_birth(r); return q.wants(k) && d - b >= q.min_length;
        }
        void operator()(int g, int r, const std::vector<std::pair<int, T>>& c) {
            const double b = X.B.level_birth(g); double d; if (!length(1, b, r, d)) return;
            detail::append(ring, rational, c, [&](int e, std::vector<int32_t>& o) { int32_t v[2]; X.B.level_edge(e, v); o.insert(o.end(), v, v + 2); }, b, d, out[1]);
        }
        void chain(int k, uint64_t s, int r, const std::vector<std::pair<uint64_t, T>>& c, const std::vector<int32_t>& verts) {
            const int m = k + 1; double d;
            typedef std::pair<Cell, size_t> Named;                  // a cell and its place in c
            std::vector<std::pair<Named, T>> z;
            for (size_t i = 0; i < c.size(); ++i) {
                z.push_back({{X.B.named_cell(&verts[i * m], m, c[i].first), i}, c[i].second});
                if (c[i].first == s) std::swap(z.front(), z.back());
            }
            const double b = X.B.cell_birth(k, z[0].first.first); if (!length(k, b, r, d)) return;
            std::sort(z.begin() + 1, z.end(), [](const std::pair<Named, T>& x, const std::pair<Named, T>& y) { return x.first.first < y.first.first; });
            detail::append(ring, rational, z, [&](const Named& e, std::vector<int32_t>& o) { o.insert(o.end(), &verts[e.second * m], &verts[e.second * m] + m); }, b, d, out[k]);
        }
    };
    void degree0(const Request& q, std::vector<Cycle>& out) {
        out.clear();
        B.h0_components([&](int v, int r, const std::vector<int32_t>& m) {
            Cycle z; z.birth = B.vertex_birth(v); z.death = r < 0 ? std::numeric_limits<double>::infinity() : B.level_birth(r); if (!(z.death - z.birth >= q.min_length)) return;
            z.cells = m; z.coef.assign(m.size(), 1); out.push_back(std::move(z));
        });
        detail::sort_bars(out);
    }
    // degree k over `ring`, for the k with direct(k); p = 0 means over Q; `again`: the barcode of the run
    template <class R> void direct_degree(const R& ring, int k, uint64_t p, const Request& q, std::vector<Cycle>& out, Barcode& again) {
        if (k == 0) { degree0(q, out); return; }
        if (p) {
            if (ready_for != p || taken[k] || hint.min_length != q.min_length || hint.degrees != q.degrees) { hint = q; pair(p); }
            again = bars; out = std::move(ready[k]); taken[k] = true; return;
        }
        std::vector<std::vector<Cycle>> all(2); again = B.run_h1(ring, Sink<R>{*this, ring, q, true, all}); out = std::move(all[1]); detail::sort_bars(out);
    }
    int maxdim() const { return B.maxdim(); }
    template <class F> static void over_field(uint64_t p, F&& f) {
        if (p == 2) f(GF2()); else if (p < (1ULL << 31)) f(Mont<uint32_t, 1>({p})); else f(Mont<uint64_t, 1>({p}));
    }
    Barcode pair(uint64_t p) {
        B.start_pairs(pairs); B.pairs = &pairs; paired = 0;
        try {
            if (hint.co) {
                ready_for = 0; ready.assign(B.maxdim() + 1, {}); taken.assign(B.maxdim() + 1, false);
                over_field(p, [&](const auto& r) { typedef typename std::decay<decltype(r)>::type R; bars = B.run_all(r, Sink<R>{*this, r, hint, false, ready}); });
                for (auto& v : ready) detail::sort_bars(v);
                ready_for = p;
            }
            else bars = run_field(B, p, 0, B.maxdim(), nullptr).bars;
        } catch (...) { B.pairs = nullptr; throw; }
        B.pairs = nullptr; paired = p; return bars;
    }
    void boundary(int k, const Cell& c, std::vector<std::pair<Cell, int64_t>>& out) const { B.cell_boundary(k, c, out); }
    bool partner(int k, const Cell& c, Cell& t) const { return B.cell_partner(k, c, pairs, t); }
    template <class F> void coboundary(int k, const Cell& c, F&& f) const { B.cell_coboundary(k, c, f); }
    mutable std::unordered_map<uint64_t, uint64_t> birth;     // death cell -> birth cell, for one degree
    void invert(int k) const { birth.clear(); birth.reserve(pairs.finite[k].size()); for (auto& e : pairs.finite[k]) birth.emplace(e.second, e.first); }
    bool birth_of(int k, const Cell& t, Cell& s) const {
        auto it = birth.find(t.idx); if (it != birth.end()) { s = B.cell_of(k, it->second); return true; }
        return k > 0 && B.cell_birth_partner(k, t, pairs, s);
    }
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
// the cycles or cocycles of degree k over one ring; false if int64 rationals overflowed
template <class Model, class R>
bool degree(const Model& X, const R& ring, int k, const Request& q, bool rational, std::vector<Cycle>& out) {
    typedef typename Model::Cell Cell;
    typedef std::vector<std::pair<Cell, typename R::T>> Chain;
    out.clear();
    bool ok = true;
    auto name = [&](const Cell& c, std::vector<int32_t>& o) { X.name(k, c, o); };
    if (q.co) {
        X.invert(k);
        CoSolver<Model, R> co(X, ring, k);
        X.for_each_bar(k, [&](const Cell& s, bool finite, const Cell& t, double b, double d) {
            if (!ok || !(d - b >= q.min_length)) return;
            Chain c = co.cocycle(s, finite ? &t : nullptr);
            if (!co.overflowed()) append(ring, rational, c, name, b, d, out);
            ok = !co.overflowed();
        });
    } else {
        Solver<Model, R> fin(X, ring, k, false), ess(X, ring, k - 1, true);
        X.for_each_bar(k, [&](const Cell& s, bool finite, const Cell& t, double b, double d) {
            if (!ok || !(d - b >= q.min_length)) return;
            Chain c = finite ? fin.finite(s, t) : (k == 0 ? Chain{{s, ring.one()}} : ess.essential(s));
            if (!fin.overflowed()) append(ring, rational, c, name, b, d, out);
            ok = !fin.overflowed();
        });
    }
    if (ok) sort_bars(out);
    return ok;
}
}

// cert != nullptr: over Q, with the certificate of the barcode, which must come from the SAME boundary matrix and
// cell order as the model (a complex reduced first has other pivot values, hence another list of primes); otherwise over F_p. `bars` is the barcode
// already computed; the pairing run must reproduce it.
template <class Model>
CycleSet compute(Model& X, const Certificate* cert, uint64_t p, const Barcode& bars, const Request& q = Request()) {
    auto t0 = std::chrono::steady_clock::now();
    CycleSet S; S.simplicial = X.simplicial(); S.pairing_prime = cert ? pairing_prime(*cert) : p;
    const int top = X.maxdim();
    auto check = [&](const Barcode& again, int k) {
        std::vector<Bar> a = k < (int)bars.size() ? bars[k] : std::vector<Bar>(), b = k < (int)again.size() ? again[k] : std::vector<Bar>();
        for (auto* v : {&a, &b}) v->erase(std::remove_if(v->begin(), v->end(), [](const Bar& x) { return !(x.death > x.birth); }), v->end());
        if (a != b) throw std::logic_error("cycles: the pairing run does not reproduce the barcode in degree " + std::to_string(k));
    };
    bool pairing = false;                                       // some degree needs the pairing
    for (int k = 0; k <= top; ++k) pairing = pairing || (q.wants(k) && !(q.co && X.direct(k, cert != nullptr)));
    if (pairing) {
        const Barcode again = X.paired == S.pairing_prime ? X.bars : X.pair(S.pairing_prime);
        for (int k = 0; k <= top; ++k) check(again, k);
    }
    auto t1 = std::chrono::steady_clock::now(); S.seconds_pairing = std::chrono::duration<double>(t1 - t0).count();
    S.deg.resize(std::max(0, top + 1)); S.arithmetic = cert ? "int64" : "F_" + std::to_string(p);
    std::string big;
    for (int k = 0; k <= X.maxdim(); ++k) {
        S.stride.push_back(X.stride(k));
        if (!q.wants(k)) continue;
        auto one = [&](const auto& ring) {                      // false: int64 overflow
            if (!(q.co && X.direct(k, cert != nullptr))) return detail::degree(X, ring, k, q, cert != nullptr, S.deg[k]);
            Barcode again; X.direct_degree(ring, k, cert ? 0 : p, q, S.deg[k], again);
            if (detail::overflow(ring, 0)) return false;
            if (k > 0) check(again, k);
            return true;
        };
        if (cert) {
            Q64 z;
            if (!one(z)) {
                one(QHyb());
                big += (big.empty() ? " " : ", ") + std::to_string(k);
            }
        } else if (p == 2) one(GF2());
        else if (p < (1ULL << 31)) one(Mont<uint32_t, 1>({p}));
        else one(Mont<uint64_t, 1>({p}));
    }
    if (!big.empty()) S.arithmetic += ", big rationals in degree" + big;
    S.seconds_cycles = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    return S;
}

} // namespace cycles
} // namespace perseus
