// collapse.hpp -- iterated edge collapse of a Vietoris-Rips (flag) filtration.
//
// Boissonnat-Pritam (SoCG 2020) edge collapse in the backward "shift and trim" form of Glisse-Pritam
// (SoCG 2022). Edges are processed from the last to the first; every step is a valid operation on the
// current filtration, so the result has persistence modules isomorphic (over Z) to the input's:
//   * an edge e = uv is dominated at time tau if some w in the common neighbourhood C_tau(u, v) is
//     adjacent at time tau to every other vertex of C_tau(u, v);
//   * a dominated edge may be shifted to the next time at which it stops being dominated, and an edge
//     dominated until the end of the filtration may be removed.
//
// Implementation. During the backward sweep the graph at the current time is kept as bitsets B(v), and
// the final graph as bitsets F(v). For the edge e = uv at time t:
//   C = B(u) & B(v);  a dominator is w in C with C - w contained in B(w)            (word-parallel)
//   future common neighbours X = F(u) & F(v) - C;  if X is contained in B(w) as well, w dominates e at
//   every later time (its neighbourhood only grows), so e is removed at once           (word-parallel)
// Only otherwise are the future common neighbours visited in time order: domination can be lost only
// when a new common neighbour x arrives, and the current dominator survives iff wx is already present.
#pragma once
#include "io.hpp"
#include <vector>
#include <algorithm>
#include <cstdint>
#include <chrono>
#include <limits>
#include <cstdio>
#include <cstdlib>

namespace perseus {

struct CollapseStats { size_t edges_before = 0, edges_after = 0, shifted = 0; int passes = 0; double seconds = 0; bool used = true; };

// Returns a RipsInput whose lower triangle has collapsed edges removed (+inf) and shifted edges moved to
// later filtration values. Only edges <= R.threshold are considered (others are absent). Passes stop when
// one removes fewer than min_gain * (remaining edges).
// If worth_it > 0: give up (st.used = false, nothing returned) when the first pass removes less than
// worth_it of the edges -- shifting without removing destroys the cone levels the Rips engine exploits.
// The first pass is abandoned early if, after its first third, the removal rate is below worth_it / 4.
//
// The sweep can be interrupted: run(budget) works until `work` reaches the budget and goes on from there when called
// again. `work` counts operations, scaled to roughly a nanosecond, so that nothing depends on the clock.
class EdgeCollapse {
    typedef uint64_t W;
    struct E { double d; int a, b; };
    static constexpr int32_t NONE = std::numeric_limits<int32_t>::max();
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    const int n, WD, maxdim; const double threshold;
    const int max_passes; const double min_gain, worth_it; std::string* trace;
    std::vector<E> edges; size_t m = 0;
    std::vector<double> val; std::vector<int32_t> T, cur, order;    // T, cur: the current insertion ranks
    std::vector<W> B, F, Cb, X;
    std::vector<std::pair<int32_t, int>> ev; std::vector<int> Clist;
    size_t alive_before = 0, changed = 0, oi = 0; int hint = -1, pass = 0; bool in_pass = false, over = false;
    int32_t& Tm(int x, int y) { return T[(size_t)x * n + y]; }
    void setb(std::vector<W>& S, int x, int y, bool on) {
        W mx = W(1) << (y & 63), my = W(1) << (x & 63);
        if (on) { S[(size_t)x * WD + (y >> 6)] |= mx; S[(size_t)y * WD + (x >> 6)] |= my; }
        else { S[(size_t)x * WD + (y >> 6)] &= ~mx; S[(size_t)y * WD + (x >> 6)] &= ~my; }
    }
    // does w dominate the set S at the current time (S - w contained in B(w))?
    bool dominates(int w, const std::vector<W>& S) {
        const W* bw = &B[(size_t)w * WD];
        for (int k = 0; k < WD; ++k) {
            W rest = S[k] & ~bw[k];
            if (k == (w >> 6)) rest &= ~(W(1) << (w & 63));
            if (rest) { ops += k + 3; return false; }
        }
        ops += WD + 3; return true;
    }
public:
    double ops = 0; CollapseStats st;
    double work() const { return ops; }
    EdgeCollapse(const RipsInput& R, int max_passes_, double min_gain_, double worth_it_, std::string* trace_ = nullptr)
        : n(R.n), WD(std::max(1, (R.n + 63) / 64)), maxdim(R.maxdim), threshold(R.threshold), max_passes(max_passes_), min_gain(min_gain_), worth_it(worth_it_), trace(trace_) {
        for (int a = 1; a < n; ++a) for (int b = 0; b < a; ++b) {
            double d = R.dist(a, b);
            if (std::isfinite(d) && d <= R.threshold) edges.push_back({d, a, b});
        }
        std::sort(edges.begin(), edges.end(), [](const E& x, const E& y) { return x.d != y.d ? x.d < y.d : (x.a != y.a ? x.a < y.a : x.b < y.b); });
        m = alive_before = edges.size(); st.edges_before = m;
        val.resize(m); for (size_t r = 0; r < m; ++r) val[r] = edges[r].d;
        T.assign((size_t)n * n, NONE); cur.resize(m);
        for (size_t r = 0; r < m; ++r) { Tm(edges[r].a, edges[r].b) = Tm(edges[r].b, edges[r].a) = (int32_t)r; cur[r] = (int32_t)r; }
        B.resize((size_t)n * WD); F.resize((size_t)n * WD); Cb.resize(WD); X.resize(WD);
        ops = 0.5 * n * n + 100.0 * m;
    }
    // false: the budget is spent
    bool run(double budget) {
        while (!over) {
            if (!in_pass) {
                if (pass >= max_passes) { over = true; break; }
                changed = 0; oi = 0; in_pass = true; order.clear();
                for (size_t r = 0; r < m; ++r) if (cur[r] != NONE) order.push_back((int32_t)r);
                std::sort(order.begin(), order.end(), [&](int32_t x, int32_t y) { return cur[x] != cur[y] ? cur[x] > cur[y] : x > y; });
                std::fill(B.begin(), B.end(), 0); std::fill(F.begin(), F.end(), 0);
                for (int32_t r : order) { setb(B, edges[r].a, edges[r].b, true); setb(F, edges[r].a, edges[r].b, true); }
                ops += 60.0 * order.size() + (double)B.size();
            }
            for (; oi < order.size(); ++oi) {
                if (ops >= budget) return false;
                int32_t r = order[oi];
                int u = edges[r].a, v = edges[r].b;
                int32_t t = cur[r];
                const W* bu = &B[(size_t)u * WD]; const W* bv = &B[(size_t)v * WD];
                bool any = false; ops += 2.0 * WD + 20;
                for (int k = 0; k < WD; ++k) { Cb[k] = bu[k] & bv[k]; any |= Cb[k] != 0; }
                int w = -1;
                if (any) {
                    if (hint >= 0 && ((Cb[hint >> 6] >> (hint & 63)) & 1) && dominates(hint, Cb)) w = hint;
                    for (int k = WD; k-- > 0 && w < 0;) {
                        W bits = Cb[k];
                        while (bits && w < 0) { int x = k * 64 + 63 - __builtin_clzll(bits); bits &= ~(W(1) << (x & 63)); if (dominates(x, Cb)) w = x; }
                    }
                }
                if (w >= 0) {
                    hint = w;
                    const W* fu = &F[(size_t)u * WD]; const W* fv = &F[(size_t)v * WD]; const W* bw = &B[(size_t)w * WD];
                    bool covered = true;
                    for (int k = 0; k < WD; ++k) {
                        X[k] = fu[k] & fv[k] & ~Cb[k];
                        if (X[k] & ~bw[k]) covered = false;
                    }
                    int32_t newt = NONE;
                    if (!covered) {
                        ev.clear();
                        for (int k = 0; k < WD; ++k) { W bits = X[k]; while (bits) { int x = k * 64 + __builtin_ctzll(bits); bits &= bits - 1; ev.push_back({std::max(Tm(u, x), Tm(v, x)), x}); } }
                        std::sort(ev.begin(), ev.end()); ops += 30.0 * ev.size();
                        Clist.clear();
                        for (int k = 0; k < WD; ++k) { W bits = Cb[k]; while (bits) { Clist.push_back(k * 64 + __builtin_ctzll(bits)); bits &= bits - 1; } }
                        auto ok = [&](int c, int32_t tau) { for (size_t q = 0; q < Clist.size(); ++q) { const int y = Clist[q]; if (y != c && Tm(c, y) > tau) { ops += 2.0 * q + 4; return false; } } ops += 2.0 * Clist.size() + 4; return true; };
                        for (size_t i = 0; i < ev.size();) {
                            int32_t tau = ev[i].first; bool broke = false; size_t j = i;
                            for (; j < ev.size() && ev[j].first == tau; ++j) { Clist.push_back(ev[j].second); if (Tm(w, ev[j].second) > tau) broke = true; }
                            if (broke) {
                                int w2 = -1;
                                if (ok(ev[j - 1].second, tau)) w2 = ev[j - 1].second;
                                for (size_t q = Clist.size(); q-- > 0 && w2 < 0;) if (ok(Clist[q], tau)) w2 = Clist[q];
                                if (w2 < 0) { newt = tau; break; }
                                w = w2;
                            }
                            i = j;
                        }
                    }
                    if (newt == NONE) { Tm(u, v) = Tm(v, u) = NONE; cur[r] = NONE; setb(F, u, v, false); ++changed; }
                    else if (newt != t) { Tm(u, v) = Tm(v, u) = newt; cur[r] = newt; ++changed; }
                }
                setb(B, u, v, false);           // the sweep moves below time t
                if (pass == 0 && worth_it > 0 && (oi + 1 == order.size() / 10 || oi + 1 == order.size() / 3)) {
                    size_t removed = 0; for (size_t q = 0; q <= oi; ++q) removed += cur[order[q]] == NONE;
                    if ((double)removed < 0.25 * worth_it * (double)(oi + 1)) { st.used = false; st.passes = 1; over = true; return true; }
                }
            }
            st.passes = pass + 1;
            size_t alive_now = 0; for (size_t r = 0; r < m; ++r) alive_now += cur[r] != NONE;
            if (getenv("PERSEUS_COLLAPSE_TRACE")) {
                char line[192];
                snprintf(line, sizeof(line), "    pass %d: %zu changed, %zu edges left, %.3f s\n", pass + 1, changed, alive_now,
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
                if (trace) trace->append(line);
                else fputs(line, stderr);
            }
            const size_t removed_pass = alive_before - alive_now; alive_before = alive_now;
            if (pass == 0 && worth_it > 0 && (double)removed_pass < worth_it * (double)m) { st.used = false; over = true; break; }
            if (!changed || (double)removed_pass < min_gain * (double)alive_now) over = true;
            ++pass; in_pass = false;
        }
        return true;
    }
    RipsInput result() {
        if (!st.used) { st.edges_after = m; st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); return RipsInput(); }
        RipsInput out; out.n = n; out.maxdim = maxdim; out.threshold = threshold;
        out.lower.assign((size_t)n * (n - 1) / 2, std::numeric_limits<double>::infinity());
        size_t kept = 0; st.shifted = 0;
        for (size_t r = 0; r < m; ++r) if (cur[r] != NONE) {
            int a = edges[r].a, b = edges[r].b;
            out.lower[(size_t)a * (a - 1) / 2 + b] = val[cur[r]];
            ++kept; if (cur[r] != (int32_t)r) ++st.shifted;
        }
        st.edges_after = kept;
        st.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return out;
    }
};

inline RipsInput edge_collapse(const RipsInput& R, int max_passes, CollapseStats& st, double min_gain = 0.0, double worth_it = 0.0, std::string* trace = nullptr) {
    EdgeCollapse c(R, max_passes, min_gain, worth_it, trace);
    c.run(std::numeric_limits<double>::infinity());
    RipsInput out = c.result(); st = c.st; return out;
}

} // namespace perseus
