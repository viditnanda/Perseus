// Tests for the streaming reducer (stream.hpp): on random cubical grids in dimensions 1..4, with absent
// top cells and tied births, the residual complex of stream_cubical is filtered chain homotopy
// equivalent to build_cubical: the integral homology of every sublevel complex agrees. Also checks
// that the residual is a valid chain complex and that memory stays near the front.
//   g++ -std=c++17 -O2 -pthread -Iinclude tests/t_stream.cpp -o t_stream && ./t_stream
#include "perseus/stream.hpp"
#include "perseus/chain.hpp"
#include <cstdio>
#include <random>
#include <set>
#include <map>
#include <algorithm>
#include <string>

using namespace perseus;
static int fails = 0, checks = 0;
static void check(bool ok, const std::string& what) { ++checks; if (!ok) { ++fails; printf("FAIL %s\n", what.c_str()); } }

static std::string show(const IntegralHomology& H) {
    std::string s;
    for (size_t k = 0; k < H.free.size(); ++k) {
        s += " H" + std::to_string(k) + "=Z^" + std::to_string(H.free[k]);
        for (auto& t : H.torsion[k]) s += "+Z/" + t.str();
    }
    return s;
}

static FilteredComplex sublevel(const FilteredComplex& C, double t) {
    FilteredComplex S;
    std::vector<int32_t> nid(C.size(), -1);
    std::vector<std::pair<int32_t, int64_t>> b;
    for (size_t c = 0; c < C.size(); ++c) {
        if (C.birth[c] > t) continue;
        b.clear();
        for (int64_t e = C.off[c]; e < C.off[c + 1]; ++e) b.push_back({nid[C.face[e]], C.coef[e]});
        nid[c] = S.add_cell(C.dim[c], C.birth[c], b);
    }
    return S;
}

static IntegralHomology hom(const FilteredComplex& C, int d) {
    ReducedComplex R = algebraic_morse(C);
    return integral_homology(R.C, d);
}

int main() {
    std::mt19937_64 rng(7);
    const double INF = std::numeric_limits<double>::infinity();
    int cases = 0;
    for (int d = 1; d <= 4; ++d) {
        for (int rep = 0; rep < (d <= 2 ? 60 : d == 3 ? 30 : 12); ++rep) {
            std::vector<int64_t> ext(d);
            int64_t tot = 1;
            for (int i = 0; i < d; ++i) { ext[i] = 1 + rng() % (d <= 2 ? 7 : d == 3 ? 5 : 3); tot *= ext[i]; }
            const int levels = 1 + rng() % 4;           // few levels: many ties
            const double hole = (rng() % 3) * 0.15;     // fraction of absent top cells
            std::vector<double> top(tot);
            for (auto& v : top) v = (std::uniform_real_distribution<double>(0, 1)(rng) < hole) ? INF : (double)(rng() % levels);
            FilteredComplex full = build_cubical(ext, std::vector<bool>(d, false), top);
            StreamReducer R;
            const int64_t slab = tot / ext[d - 1];
            stream_cubical(ext, [&](int64_t k, std::vector<double>& out) {
                for (int64_t t = 0; t < slab; ++t) out[t] = top[k * slab + t];
            }, R);
            FilteredComplex res = R.residual();
            std::string tag = "d=" + std::to_string(d) + " rep " + std::to_string(rep);
            check(validate_chain_complex(res).empty(), tag + ": residual is a chain complex");
            check(R.stats().added == full.size(), tag + ": every cell streamed (" + std::to_string(R.stats().added) + " vs " + std::to_string(full.size()) + ")");
            check(R.stats().added == res.size() + 2 * R.stats().pairs, tag + ": cells = residual + 2 pairs");
            check(R.unfinished_cancelled() == 0, tag + ": no cancelled cell left unfinished");
            std::set<double> ts(top.begin(), top.end());
            for (double t : ts) {
                if (t == INF) continue;
                IntegralHomology a = hom(sublevel(full, t), d), b = hom(sublevel(res, t), d);
                bool same = a.free == b.free && a.torsion.size() == b.torsion.size();
                for (size_t k = 0; same && k < a.torsion.size(); ++k) {
                    same = a.torsion[k].size() == b.torsion[k].size();
                    for (size_t j = 0; same && j < a.torsion[k].size(); ++j) same = a.torsion[k][j].str() == b.torsion[k][j].str();
                }
                check(same, tag + " at t=" + std::to_string(t) + ":" + show(a) + " vs" + show(b));
            }
            ++cases;
        }
    }
    // generic API: random simplicial complexes (closures of random simplices on 7 vertices, births
    // monotone), cells in a random faces-first order, each finished right after its last coface
    for (int rep = 0; rep < 150; ++rep) {
        std::map<std::vector<int>, double> cells;
        const int top = 1 + rng() % 12;
        for (int i = 0; i < top; ++i) {
            std::vector<int> s;
            for (int v = 0; v < 7; ++v) if (rng() % 2) s.push_back(v);
            if (s.empty() || s.size() > 5) continue;
            const double b = (double)(rng() % 3);
            for (int mask = 1; mask < (1 << s.size()); ++mask) {
                std::vector<int> f;
                for (size_t j = 0; j < s.size(); ++j) if (mask >> j & 1) f.push_back(s[j]);
                auto it = cells.find(f);
                if (it == cells.end() || it->second > b) cells[f] = b;
            }
        }
        if (cells.empty()) continue;
        // a random faces-first order (Kahn's algorithm with random choices), so dimensions interleave
        std::vector<std::vector<int>> order, ready;
        std::map<std::vector<int>, int> missing;
        std::map<std::vector<int>, std::vector<std::vector<int>>> cof;
        for (auto& kv : cells) {
            const auto& c = kv.first;
            missing[c] = c.size() > 1 ? (int)c.size() : 0;
            for (size_t j = 0; j < c.size() && c.size() > 1; ++j) { std::vector<int> f = c; f.erase(f.begin() + j); cof[f].push_back(c); }
            if (!missing[c]) ready.push_back(c);
        }
        while (!ready.empty()) {
            size_t k = rng() % ready.size();
            std::vector<int> c = ready[k]; ready[k] = ready.back(); ready.pop_back();
            order.push_back(c);
            for (auto& r : cof[c]) if (--missing[r] == 0) ready.push_back(r);
        }
        std::map<std::vector<int>, int> pos;
        for (size_t i = 0; i < order.size(); ++i) pos[order[i]] = (int)i;
        std::map<std::vector<int>, int> lastcof;            // position of the last coface
        for (auto& c : order)
            for (size_t j = 0; j < c.size() && c.size() > 1; ++j) {
                std::vector<int> f = c; f.erase(f.begin() + j);
                lastcof[f] = std::max(lastcof.count(f) ? lastcof[f] : -1, pos[c]);
            }
        FilteredComplex full;
        std::map<std::vector<int>, int32_t> fid;
        std::map<std::vector<int>, int64_t> sid;
        std::vector<std::vector<std::vector<int>>> finish_after(order.size());
        for (auto& c : order) {
            int at = lastcof.count(c) ? lastcof[c] : pos[c];
            finish_after[at].push_back(c);
        }
        StreamReducer R;
        std::vector<std::pair<int32_t, int64_t>> b32;
        std::vector<std::pair<int64_t, int64_t>> b64;
        for (size_t i = 0; i < order.size(); ++i) {
            auto& c = order[i];
            b32.clear(); b64.clear();
            for (size_t j = 0; j < c.size() && c.size() > 1; ++j) {
                std::vector<int> f = c; f.erase(f.begin() + j);
                int64_t sg = (j & 1) ? -1 : 1;
                b32.push_back({fid.at(f), sg}); b64.push_back({sid.at(f), sg});
            }
            fid[c] = full.add_cell((int)c.size() - 1, cells[c], b32);
            sid[c] = R.add((int)c.size() - 1, cells[c], b64);
            for (auto& f : finish_after[i]) R.finish(sid.at(f));
        }
        FilteredComplex res = R.residual();
        std::string tag = "simplicial rep " + std::to_string(rep);
        check(validate_chain_complex(res).empty(), tag + ": residual is a chain complex");
        for (double t : {0.0, 1.0, 2.0}) {
            IntegralHomology a = hom(sublevel(full, t), 5), b = hom(sublevel(res, t), 5);
            check(a.free == b.free, tag + " at t=" + std::to_string(t) + ":" + show(a) + " vs" + show(b));
        }
    }
    // memory: a long 3D bar streamed slab by slab keeps a bounded front
    {
        std::vector<int64_t> ext{12, 12, 400};
        StreamReducer R;
        stream_cubical(ext, [&](int64_t, std::vector<double>& out) { std::fill(out.begin(), out.end(), 0.0); }, R);
        IntegralHomology H = hom(R.residual(), 3);
        check(H.free.size() >= 1 && H.free[0] == 1 && (H.free.size() < 2 || H.free[1] == 0), "bar is contractible");
        const double per_slab = (2.0 * 12 + 1) * (2.0 * 12 + 1) * 2;
        check(R.stats().peak_live < 6 * per_slab, "front stays bounded: peak " + std::to_string(R.stats().peak_live) + " live cells, " + std::to_string(R.stats().added) + " streamed");
        printf("bar 12x12x400: %zu cells streamed, peak %zu live, residual %zu\n", R.stats().added, R.stats().peak_live, R.residual().size());
    }
    printf("%d grids, %d checks, %d failures\n", cases, checks, fails);
    return fails ? 1 : 0;
}
