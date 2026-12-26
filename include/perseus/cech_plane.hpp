// cech_plane.hpp -- Čech (= alpha) persistence of points in the plane by one union-find.
//
// f(σ) is the squared diameter of the smallest enclosing circle of σ. Let T be a Delaunay triangulation of the
// points. The sublevel complexes of f on T have the barcode of the Čech filtration (Bauer-Edelsbrunner). When
// four or more points lie on an empty circle any triangulation of their polygon will do: a triangle of the
// polygon whose interior does not contain the centre is not acute, so it enters with its longest edge and
// cancels with it, and what is left does not depend on the choice. No perturbation is needed.
//
// Duality. K_s, the subcomplex of T up to s, is a plane graph with some of its bounded faces filled. By
// Alexander duality H_1(K_s) is dual to the reduced H_0 of the complement, whose components are those of the graph
// D_s: the faces not yet filled and the outside, joined across the edges not yet present. Sweep s downwards. A
// face appears at its value; an edge joins the faces on its two sides. If they are in different components, the
// component whose highest face is lower ends: a bar [f(edge), f(that face)) of H_1. If not, the edge closes a
// cycle of the dual graph, that is, it cuts the plane: it belongs to the minimum spanning tree of the points, and
// is a bar [0, f(edge)) of H_0. So one pass over the edges gives both degrees.
//
// A right or obtuse triangle has the value of its longest edge, and that edge joins it at once to the face on the
// other side; it gets its pointer without being sorted.
//
// All pairs come from incidence matrices of graphs, which are totally unimodular: every pivot is ±1, the
// barcode is the same over Q and every F_p and there is no torsion (docs/CERTIFICATE.md 5).
//
// The triangulation is Guibas and Stolfi's divide and conquer, ACM TOG 4 (1985), on edge rings, with exact
// predicates: a floating-point filter, then 128-bit integers for dyadic inputs, or double-double and Shewchuk's
// expansions. Collinear points and cocircular points need no special case. Values are exact and correctly
// rounded (cech_h1.hpp), so equal values are equal and none is out of order.
#pragma once
#include "cech3.hpp"
#include "cech_h1.hpp"
#include "cech_cycles.hpp"
#include "complex.hpp"
#include "ring.hpp"
#include "types.hpp"
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>

namespace perseus {
namespace cech_plane {

struct Stats { size_t points = 0, duplicates = 0, triangles = 0, critical[3] = {0, 0, 0}; long long exact = 0; double t_triangulate = 0, t_values = 0, t_sweep = 0; };

class Delaunay2 {
    typedef cech_h1::detail::DD DD;
public:
    struct Pt { double x, y; };
    std::vector<Pt> P;                      // distinct, sorted by x, then y
    std::vector<int32_t> org, on, op;       // half-edges e, e ^ 1: origin, next and previous around the origin (counterclockwise)
    long long exact = 0;
    int32_t dest(int32_t e) const { return org[e ^ 1]; }
    int32_t lnext(int32_t e) const { return op[e ^ 1]; }
    bool alive(int32_t e) const { return org[e] >= 0; }

    void build() {
        const size_t n = P.size(); org.clear(); on.clear(); op.clear();
        org.reserve(6 * n + 64); on.reserve(6 * n + 64); op.reserve(6 * n + 64);
        if (n < 2) return;
        dyadic(); rec(0, (int32_t)n);
    }
    // > 0: a, b, c counterclockwise
    int orient(int32_t a, int32_t b, int32_t c) {
        if (a == b || b == c || a == c) return 0;
        const double ax = P[a].x - P[c].x, ay = P[a].y - P[c].y, bx = P[b].x - P[c].x, by = P[b].y - P[c].y, l = ax * by, r = ay * bx, det = l - r;
        const double err = 4e-16 * (std::fabs(l) + std::fabs(r));
        if (det > err) return 1;
        if (det < -err) return -1;
        return orient_slow(a, b, c);
    }
private:
    std::vector<int32_t> spare; bool integral = false; std::vector<int64_t> IX, IY;

    void dyadic() {                         // all coordinates k 2^-s with |k| < 2^29: predicates in 128-bit integers
        integral = false; int smax = 0; double mx = 0;
        for (const Pt& p : P) for (double v : {p.x, p.y}) {
            if (v == 0) continue;
            int e; const double m = std::frexp(v, &e); const int64_t k = (int64_t)std::ldexp(m, 53); const int low = __builtin_ctzll((uint64_t)std::llabs(k)) + e - 53;
            smax = std::max(smax, -low); mx = std::max(mx, std::fabs(v)); if (smax > 60) return;
        }
        if (!(std::ldexp(mx, smax) < 536870912.0)) return;
        IX.resize(P.size()); IY.resize(P.size()); for (size_t i = 0; i < P.size(); ++i) { IX[i] = (int64_t)std::ldexp(P[i].x, smax); IY[i] = (int64_t)std::ldexp(P[i].y, smax); }
        integral = true;
    }
    int orient_slow(int32_t a, int32_t b, int32_t c) {
        if (integral) { const __int128 d = (__int128)(IX[a] - IX[c]) * (IY[b] - IY[c]) - (__int128)(IY[a] - IY[c]) * (IX[b] - IX[c]); return d > 0 ? 1 : d < 0 ? -1 : 0; }
        namespace X = cech3::detail; X::Scope s; ++exact;
        const X::EX ax = X::mkd<X::EX>(P[a].x, P[c].x), ay = X::mkd<X::EX>(P[a].y, P[c].y), bx = X::mkd<X::EX>(P[b].x, P[c].x), by = X::mkd<X::EX>(P[b].y, P[c].y);
        return X::sgn_n(ax * by - ay * bx);
    }
    // d strictly inside the circle of the counterclockwise triangle a, b, c
    bool incircle(int32_t a, int32_t b, int32_t c, int32_t d) {
        if (d == a || d == b || d == c) return false;
        const double ax = P[a].x - P[d].x, ay = P[a].y - P[d].y, bx = P[b].x - P[d].x, by = P[b].y - P[d].y, cx = P[c].x - P[d].x, cy = P[c].y - P[d].y;
        const double al = ax * ax + ay * ay, bl = bx * bx + by * by, cl = cx * cx + cy * cy;
        const double p0 = bx * cy, p1 = by * cx, p2 = cx * ay, p3 = cy * ax, p4 = ax * by, p5 = ay * bx;
        const double det = al * (p0 - p1) + bl * (p2 - p3) + cl * (p4 - p5);
        const double err = 1.2e-15 * (al * (std::fabs(p0) + std::fabs(p1)) + bl * (std::fabs(p2) + std::fabs(p3)) + cl * (std::fabs(p4) + std::fabs(p5)));
        if (det > err) return true;
        if (det < -err) return false;
        return incircle_slow(a, b, c, d);
    }
    bool incircle_slow(int32_t a, int32_t b, int32_t c, int32_t d) {
        if (integral) {
            const int64_t ax = IX[a] - IX[d], ay = IY[a] - IY[d], bx = IX[b] - IX[d], by = IY[b] - IY[d], cx = IX[c] - IX[d], cy = IY[c] - IY[d];
            const __int128 al = (__int128)ax * ax + (__int128)ay * ay, bl = (__int128)bx * bx + (__int128)by * by, cl = (__int128)cx * cx + (__int128)cy * cy;
            return al * ((__int128)bx * cy - (__int128)by * cx) + bl * ((__int128)cx * ay - (__int128)cy * ax) + cl * ((__int128)ax * by - (__int128)ay * bx) > 0;
        }
        {   // double-double
            namespace H = cech_h1::detail; auto D = [](double u, double v) { double x, y; cech3::detail::two_sum(u, -v, x, y); return DD{x, y}; };
            const DD ax = D(P[a].x, P[d].x), ay = D(P[a].y, P[d].y), bx = D(P[b].x, P[d].x), by = D(P[b].y, P[d].y), cx = D(P[c].x, P[d].x), cy = D(P[c].y, P[d].y);
            const DD al = H::add(H::mul(ax, ax), H::mul(ay, ay)), bl = H::add(H::mul(bx, bx), H::mul(by, by)), cl = H::add(H::mul(cx, cx), H::mul(cy, cy));
            auto X2 = [](DD u, DD v, DD w, DD z) { return H::add(H::mul(u, v), H::neg(H::mul(w, z))); };
            const DD m0 = X2(bx, cy, by, cx), m1 = X2(cx, ay, cy, ax), m2 = X2(ax, by, ay, bx), v = H::add(H::add(H::mul(al, m0), H::mul(bl, m1)), H::mul(cl, m2));
            const double perm = al.h * (std::fabs(bx.h * cy.h) + std::fabs(by.h * cx.h)) + bl.h * (std::fabs(cx.h * ay.h) + std::fabs(cy.h * ax.h)) + cl.h * (std::fabs(ax.h * by.h) + std::fabs(ay.h * bx.h));
            if (std::fabs(v.h) > 1e-29 * perm) return v.h > 0;
        }
        namespace X = cech3::detail; X::Scope s; ++exact;
        const X::EX ax = X::mkd<X::EX>(P[a].x, P[d].x), ay = X::mkd<X::EX>(P[a].y, P[d].y), bx = X::mkd<X::EX>(P[b].x, P[d].x), by = X::mkd<X::EX>(P[b].y, P[d].y), cx = X::mkd<X::EX>(P[c].x, P[d].x), cy = X::mkd<X::EX>(P[c].y, P[d].y);
        return X::sgn_n((ax * ax + ay * ay) * (bx * cy - by * cx) + (bx * bx + by * by) * (cx * ay - cy * ax) + (cx * cx + cy * cy) * (ax * by - ay * bx)) > 0;
    }

    // ---------------------------------------------------------------- edge rings
    int32_t make(int32_t a, int32_t b) {
        int32_t e; if (!spare.empty()) { e = spare.back(); spare.pop_back(); } else { e = (int32_t)org.size(); org.resize(e + 2); on.resize(e + 2); op.resize(e + 2); }
        org[e] = a; org[e + 1] = b; on[e] = op[e] = e; on[e + 1] = op[e + 1] = e + 1; return e;
    }
    void splice(int32_t a, int32_t b) { const int32_t x = on[a], y = on[b]; on[a] = y; on[b] = x; op[y] = a; op[x] = b; }
    int32_t connect(int32_t a, int32_t b) { const int32_t e = make(dest(a), org[b]); splice(e, lnext(a)); splice(e ^ 1, b); return e; }     // closes the left face of a and b
    void remove(int32_t e) { splice(e, op[e]); splice(e ^ 1, op[e ^ 1]); org[e] = org[e ^ 1] = -1; spare.push_back(e & ~1); }
    bool left_of(int32_t p, int32_t e) { return orient(p, org[e], dest(e)) > 0; }
    bool right_of(int32_t p, int32_t e) { return orient(p, dest(e), org[e]) > 0; }

    struct Hull { int32_t l, r; };          // counterclockwise hull edge out of the leftmost point, clockwise one out of the rightmost
    Hull rec(int32_t lo, int32_t hi) {
        if (hi - lo == 2) { const int32_t a = make(lo, lo + 1); return {a, a ^ 1}; }
        if (hi - lo == 3) {
            const int32_t a = make(lo, lo + 1), b = make(lo + 1, lo + 2); splice(a ^ 1, b);
            const int o = orient(lo, lo + 1, lo + 2); if (o == 0) return {a, b ^ 1};
            const int32_t c = connect(b, a); return o > 0 ? Hull{a, b ^ 1} : Hull{c ^ 1, c};
        }
        const int32_t mid = lo + (hi - lo) / 2; const Hull L = rec(lo, mid), Rr = rec(mid, hi);
        int32_t ldo = L.l, ldi = L.r, rdi = Rr.l, rdo = Rr.r;
        for (;;) {                          // the lower common tangent
            if (left_of(org[rdi], ldi)) ldi = lnext(ldi);
            else if (right_of(org[ldi], rdi)) rdi = on[rdi ^ 1];
            else break;
        }
        int32_t base = connect(rdi ^ 1, ldi);
        if (org[ldi] == org[ldo]) ldo = base ^ 1;
        if (org[rdi] == org[rdo]) rdo = base;
        for (;;) {                          // rise: the next edge between the two halves
            int32_t lc = on[base ^ 1], rc = op[base];
            const bool lv = right_of(dest(lc), base), rv = right_of(dest(rc), base);
            if (!lv && !rv) break;
            if (lv) while (incircle(dest(base), org[base], dest(lc), dest(on[lc]))) { const int32_t t = on[lc]; remove(lc); lc = t; }
            if (rv) while (incircle(dest(base), org[base], dest(rc), dest(op[rc]))) { const int32_t t = op[rc]; remove(rc); rc = t; }
            if (!lv || (rv && incircle(dest(lc), org[lc], org[rc], dest(rc)))) base = connect(rc, base ^ 1);
            else base = connect(base ^ 1, lc ^ 1);
        }
        return {ldo, rdo};
    }
};

// The barcode, as a certification backend (certify.hpp).
class Backend {
    static constexpr double INF = std::numeric_limits<double>::infinity();
public:
    typedef std::vector<int32_t> Clear;
    bool keep_zero_length = false;
    Stats st;
    // pts: n pairs of coordinates; value(r^2) is the filtration value to report
    // keep: what expander() needs is kept
    template <class Val> Backend(const std::vector<double>& pts, int maxdim, Val value, bool keep = false) : dmax(std::max(0, std::min(maxdim, 1))) {
        cech3::detail::Arena arena; cech3::detail::Arena* saved = cech3::detail::arena(); cech3::detail::arena() = &arena;
        struct Restore { cech3::detail::Arena* a; ~Restore() { cech3::detail::arena() = a; } } restore{saved};
        const auto t0 = now(); Delaunay2 D; load(pts, D); D.build(); const auto t1 = now(); st.t_triangulate = secs(t0, t1);
        const size_t n = D.P.size(), H = D.org.size(); st.points = pts.size() / 2; st.duplicates = st.points - n; st.critical[0] = n;
        // values of the edges, faces, values of the faces; face 0 is the outside
        std::vector<double> fe(H / 2, -1), ff(1, INF); std::vector<int32_t> face(H, 0), up(1, -1);
        auto P = [&](int32_t v) { return &D.P[v].x; };
        for (size_t e = 0; e < H; e += 2) if (D.alive((int32_t)e)) fe[e / 2] = cech_h1::detail::rounded_edge(P(D.org[e]), P(D.org[e + 1]), 2);
        std::vector<int32_t> of(1, -1), into; std::vector<Region> regions;           // a half-edge of every face; keep: the face it was joined to
        std::vector<uint8_t> quick(H / 2, 0);                                     // the edge has joined its two faces already
        std::vector<std::pair<int32_t, int32_t>> flat;                            // (face, its longest edge): right and obtuse triangles
        for (int32_t e = 0; e < (int32_t)H; ++e) {
            if (!D.alive(e) || face[e]) continue;
            const int32_t e1 = D.lnext(e), e2 = D.lnext(e1);
            if (D.lnext(e2) != e || e1 == e || e2 == e || D.orient(D.org[e], D.org[e1], D.org[e2]) <= 0) continue;
            const int32_t id = (int32_t)ff.size(); face[e] = face[e1] = face[e2] = id; up.push_back(-1); of.push_back(e);
            const double x = fe[e / 2], y = fe[e1 / 2], z = fe[e2 / 2]; int32_t le = e; double m = x; if (y > m) { m = y; le = e1; } if (z > m) { m = z; le = e2; }
            const double v = x + y + z - 2 * m < -1e-14 * m ? m : cech_h1::detail::rounded_triangle(P(D.org[e]), P(D.org[e1]), P(D.org[e2]), 2);
            ff.push_back(v); if (v == m) flat.push_back({id, le});
        }
        st.triangles = ff.size() - 1; const auto t2 = now(); st.t_values = secs(t1, t2);
        // A flat triangle dies as it is born, into the face across its longest edge (whose value is at least as large).
        // Two flat triangles can share their longest edge; the first takes it.
        for (const auto& t : flat) if (!quick[t.second / 2]) { quick[t.second / 2] = 1; up[t.first] = face[t.second ^ 1]; }
        if (keep) into = up;
        std::vector<std::pair<double, int32_t>> order; order.reserve(2 * n + 16);
        for (size_t i = 0; i < H / 2; ++i) if (fe[i] >= 0 && !quick[i]) order.push_back({fe[i], (int32_t)i});
        std::sort(order.begin(), order.end());
        auto find = [&](int32_t x) { while (up[x] >= 0) { const int32_t y = up[x]; if (up[y] >= 0) up[x] = up[y]; x = y; } return x; };
        const double unit = scale_back; auto val = [&](double f) { return value(f * unit / 4); };
        bars.assign(2, {}); tree.reserve(n); st.critical[1] = order.size();
        for (size_t i = order.size(); i-- > 0;) {
            const int32_t e = 2 * order[i].second; int32_t a = find(face[e]), b = find(face[e + 1]);
            if (a == b) { tree.push_back({order[i].first, D.org[e], D.org[e + 1]}); continue; }
            if (ff[a] < ff[b] || (ff[a] == ff[b] && a > b)) std::swap(a, b);       // b ends; the outside never does
            up[b] = a; if (keep) into[b] = a;
            if (ff[b] > order[i].first) { if (keep) regions.push_back({{val(order[i].first), val(ff[b])}, b, e}); bars[1].push_back({val(order[i].first), val(ff[b])}); st.critical[2]++; }
        }
        std::reverse(tree.begin(), tree.end()); std::sort(bars[1].begin(), bars[1].end());
        for (Tree& t : tree) { t.f = val(t.f); bars[0].push_back({0.0, t.f}); }
        if (n) bars[0].push_back({0.0, INF});
        if (keep) {
            std::stable_sort(regions.begin(), regions.end(), [](const Region& a, const Region& b) { return a.bar < b.bar; });
            auto F = std::make_shared<Faces>(); std::vector<double> Y(2 * n); for (size_t i = 0; i < n; ++i) { Y[2 * i] = D.P[i].x; Y[2 * i + 1] = D.P[i].y; }
            F->index = cycles::input_index(Y.data(), n, pts, 2); F->base = n + tree.size(); F->regions = std::move(regions); F->org = std::move(D.org); F->op = std::move(D.op); F->face = std::move(face); F->of = std::move(of);
            F->first.assign(into.size() + 1, 0); for (int32_t p : into) if (p >= 0) F->first[p + 1]++;
            for (size_t i = 1; i < F->first.size(); ++i) F->first[i] += F->first[i - 1];
            F->child.resize(F->first.back()); std::vector<int32_t> at(F->first.begin(), F->first.end() - 1); for (size_t i = 0; i < into.size(); ++i) if (into[i] >= 0) F->child[at[into[i]]++] = (int32_t)i;
            F->in.assign(into.size(), 0); faces = F;
        }
        st.exact = D.exact; st.t_sweep = secs(t2, now());
        npts = n;
    }
    int maxdim() const { return dmax; }
    bool unimodular() const { return true; }
    template <class R> BRun<Clear> run(const R& ring, int kmin, int kmax, const Clear*) const {
        BRun<Clear> out; out.kmin = kmin; kmax = std::min(kmax, dmax);
        out.bars.assign(std::max(0, kmax + 1), {}); out.clear_out.assign(std::max(0, kmax + 1), {});
        for (int l = 0; l < R::lanes; ++l) out.moduli.push_back(ring.modulus(l));
        for (int k = std::max(kmin, 0); k <= kmax; ++k) out.bars[k] = bars[k];
        return out;
    }
    // a filtered complex over Z with this persistent homology: the points, the spanning tree, a cycle for each bar
    // of H_1 and a disc that fills it (for integral homology, images and torsion)
    FilteredComplex complex() const {
        FilteredComplex C; for (size_t i = 0; i < npts; ++i) C.add_cell(0, 0.0, {});
        for (const Tree& t : tree) C.add_cell(1, t.f, {{t.a, -1}, {t.b, 1}});
        if (dmax >= 1) for (const Bar& b : bars[1]) { const int32_t c = C.add_cell(1, b.birth, {}); C.add_cell(2, b.death, {{c, 1}}); }
        return C;
    }
    // cycles of complex() as chains of edges (after construction with keep)
    std::shared_ptr<cycles::Expander> expander() const { return faces; }
private:
    typedef std::chrono::steady_clock::time_point TP;
    static TP now() { return std::chrono::steady_clock::now(); }
    static double secs(TP a, TP b) { return std::chrono::duration<double>(b - a).count(); }
    struct Region { Bar bar; int32_t face, edge; };                 // the component of this face ended at this edge
    // When a component ends at an edge of value s, every edge around it has value <= s (the larger ones have been
    // swept), and its faces have values up to that of its highest face: the boundary of their union is a cycle of
    // K_s that bounds when the highest face enters. A face stays below the one it was joined to, so the component
    // is the subtree under its highest face. (It can contain faces below s, joined early; they are boundaries in K_s.)
    struct Faces : cycles::ExpanderOf<Faces> {
        size_t base = 0; std::vector<Region> regions; std::vector<int32_t> index, org, op, face, of, first, child; std::vector<uint8_t> in;
        template <class A> void apply(int k, const Terms<A>& z, A& ar, cycles::Simplices<A>& out) {
            if (k == 0) { for (const auto& e : z) { out.v.push_back(index[e.first]); out.c.push_back(e.second); } return; }
            if (z.size() != 1 || z[0].first < (int64_t)base) throw std::logic_error("cycles: not a cell of a bar");      // the complex is a sum of intervals
            const Region& R = regions[(z[0].first - base) / 2];
            std::vector<int32_t> s{R.face}; in[R.face] = 1;
            for (size_t h = 0; h < s.size(); ++h) for (int32_t i = first[s[h]]; i < first[s[h] + 1]; ++i) { in[child[i]] = 1; s.push_back(child[i]); }
            auto put = [&](int32_t e) { typename A::T c{}; ar.axpy(c, z[0].second, 1); out.v.push_back(index[org[e]]); out.v.push_back(index[org[e ^ 1]]); out.c.push_back(c); };
            put(in[face[R.edge]] ? R.edge : R.edge ^ 1);
            for (int32_t f : s) { int32_t e = of[f]; for (int j = 0; j < 3; ++j, e = op[e ^ 1]) if (!in[face[e ^ 1]] && e / 2 != R.edge / 2) put(e); }
            for (int32_t f : s) in[f] = 0;
        }
    };
    std::shared_ptr<Faces> faces;
    struct Tree { double f; int32_t a, b; };
    int dmax; size_t npts = 0; double scale_back = 1; Barcode bars; std::vector<Tree> tree;

    void load(const std::vector<double>& pts, Delaunay2& D) {
        const size_t n = pts.size() / 2; double big = 0; for (double v : pts) { if (!std::isfinite(v)) throw std::invalid_argument("cech: non-finite coordinate"); big = std::max(big, std::fabs(v)); }
        if (n >= (size_t)1 << 28) throw std::invalid_argument("cech: too many points");
        int e = 0; if (big > 0) std::frexp(big, &e);
        const double s = std::ldexp(1.0, -e); scale_back = std::ldexp(1.0, 2 * e);         // exact, short of underflow
        D.P.resize(n); for (size_t i = 0; i < n; ++i) D.P[i] = {pts[2 * i] * s, pts[2 * i + 1] * s};
        std::sort(D.P.begin(), D.P.end(), [](const Delaunay2::Pt& a, const Delaunay2::Pt& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
        D.P.erase(std::unique(D.P.begin(), D.P.end(), [](const Delaunay2::Pt& a, const Delaunay2::Pt& b) { return a.x == b.x && a.y == b.y; }), D.P.end());
    }
};

}  // namespace cech_plane
}  // namespace perseus
