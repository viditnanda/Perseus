// The Čech engines on awkward inputs, against a brute-force Čech complex that shares no code with them: every set of at most
// maxdim + 2 points, its smallest enclosing ball as the smallest circumball of a subset that contains it, in double-double
// arithmetic, and the textbook column reduction. Lattices and other degenerate sets, exact and up to rounding errors; repeated,
// nearly coincident, flat and nearly flat points; extents from 1e-140 to 1e140; one and two threads.
// usage: t_cech_robust [inputs] [seed]
#include "perseus/cech3.hpp"
#include "perseus/cech_any.hpp"
#include "perseus/certify.hpp"
#include "perseus/explicit_engine.hpp"
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include <set>
using namespace perseus;
typedef std::vector<double> Vec; typedef std::vector<std::pair<double, double>> Dgm;

namespace oracle {
struct D2 { double h = 0, l = 0; D2(double a = 0, double b = 0) : h(a), l(b) {} };
static D2 norm(double a, double b) { volatile double s = a + b, z = s - a, e = (a - (s - z)) + (b - z); return {s, e}; }
static D2 operator+(D2 a, D2 b) { D2 s = norm(a.h, b.h), t = norm(a.l, b.l); D2 r = norm(s.h, s.l + t.h); return norm(r.h, r.l + t.l); }
static D2 operator-(D2 a) { return {-a.h, -a.l}; }
static D2 operator-(D2 a, D2 b) { return a + -b; }
static D2 operator*(D2 a, D2 b) { const double p = a.h * b.h; return norm(p, std::fma(a.h, b.h, -p) + (a.h * b.l + a.l * b.h)); }
static D2 operator/(D2 a, D2 b) { const double q = a.h / b.h; D2 r = a - b * D2(q); const double s = r.h / b.h; r = r - b * D2(s); return norm(q, s) + D2(r.h / b.h); }
static bool operator<(D2 a, D2 b) { return a.h < b.h || (a.h == b.h && a.l < b.l); }

struct Ball { std::vector<D2> c; D2 r2; bool ok = true; };
static std::vector<Dgm> cech(const Vec& X, int d, int maxdim, long p) {
    const int n = (int)(X.size() / d); auto x = [&](int i, int q) { return D2(X[(size_t)i * d + q]); };
    auto dist = [&](int i, const std::vector<D2>& c) { D2 s; for (int q = 0; q < d; ++q) { const D2 t = x(i, q) - c[q]; s = s + t * t; } return s; };
    double diam = 0; for (int i = 0; i < n; ++i) { std::vector<D2> c; for (int q = 0; q < d; ++q) c.push_back(x(i, q)); for (int j = 0; j < i; ++j) diam = std::max(diam, dist(j, c).h); }
    std::map<std::vector<int>, Ball> memo;
    auto ball = [&](const std::vector<int>& S) -> const Ball& {
        const auto it = memo.find(S); if (it != memo.end()) return it->second;
        Ball B; const int k = (int)S.size() - 1; for (int q = 0; q < d; ++q) B.c.push_back(x(S[0], q));
        if (k > d) B.ok = false;
        else if (k) {
            std::vector<std::vector<D2>> A(k, std::vector<D2>(k + 1)); auto e = [&](int i, int q) { return x(S[i + 1], q) - x(S[0], q); }; double big = 0;
            for (int i = 0; i < k; ++i) { for (int j = 0; j < k; ++j) { D2 s; for (int q = 0; q < d; ++q) s = s + e(i, q) * e(j, q); A[i][j] = s + s; big = std::max(big, std::fabs(s.h)); } A[i][k] = A[i][i] * D2(0.5); }
            for (int c = 0; c < k && B.ok; ++c) {
                int b = c; for (int i = c; i < k; ++i) if (std::fabs(A[i][c].h) > std::fabs(A[b][c].h)) b = i;
                if (!(std::fabs(A[b][c].h) > 1e-28 * big)) { B.ok = false; break; }
                std::swap(A[b], A[c]); for (int i = 0; i < k; ++i) if (i != c) { const D2 f = A[i][c] / A[c][c]; for (int j = c; j <= k; ++j) A[i][j] = A[i][j] - f * A[c][j]; }
            }
            if (B.ok) for (int i = 0; i < k; ++i) { const D2 l = A[i][k] / A[i][i]; for (int q = 0; q < d; ++q) B.c[q] = B.c[q] + l * e(i, q); }
        }
        if (B.ok) B.r2 = dist(S[0], B.c);
        return memo[S] = B;
    };
    struct Cell { D2 r; std::vector<int> v; }; std::vector<Cell> C; std::vector<int> T;
    std::function<void(int)> grow = [&](int s) {
        if (!T.empty()) {
            const int t = (int)T.size(); bool found = false; D2 best;
            for (int m = 1; m < 1 << t; ++m) {
                std::vector<int> S; for (int i = 0; i < t; ++i) if (m >> i & 1) S.push_back(T[i]);
                const Ball& B = ball(S); if (!B.ok || (found && !(B.r2 < best))) continue;
                bool in = true; for (int i = 0; i < t && in; ++i) if (!(m >> i & 1)) in = !(B.r2 + D2(1e-22 * diam) < dist(T[i], B.c));
                if (in) { best = B.r2; found = true; }
            }
            C.push_back({best, T});
        }
        if ((int)T.size() == maxdim + 2) return;
        for (int i = s; i < n; ++i) { T.push_back(i); grow(i + 1); T.pop_back(); }
    };
    grow(0);
    auto face = [](std::vector<int> v, size_t i) { v.erase(v.begin() + (long)i); return v; };
    std::stable_sort(C.begin(), C.end(), [](const Cell& a, const Cell& b) { return a.v.size() < b.v.size(); });
    std::map<std::vector<int>, D2> val; for (Cell& c : C) { if (c.v.size() > 1) for (size_t i = 0; i < c.v.size(); ++i) { const D2 f = val[face(c.v, i)]; if (c.r < f) c.r = f; } val[c.v] = c.r; }
    std::stable_sort(C.begin(), C.end(), [](const Cell& a, const Cell& b) { return a.r < b.r; });
    std::map<std::vector<int>, int> id; for (size_t i = 0; i < C.size(); ++i) id[C[i].v] = (int)i;
    auto inv = [&](long a) { long r = 1; for (long e = p - 2; e; e >>= 1, a = a * a % p) if (e & 1) r = r * a % p; return r; };
    std::vector<std::map<int, long>> R(C.size()); std::vector<int> low(C.size(), -1); std::vector<char> dead(C.size(), 0); std::vector<Dgm> out(maxdim + 1);
    for (size_t i = 0; i < C.size(); ++i) {
        std::map<int, long>& c = R[i]; if (C[i].v.size() > 1) for (size_t a = 0; a < C[i].v.size(); ++a) c[id[face(C[i].v, a)]] = a % 2 ? p - 1 : 1;
        while (!c.empty() && low[c.rbegin()->first] >= 0) { const auto& w = R[low[c.rbegin()->first]]; const long f = c.rbegin()->second * inv(w.rbegin()->second) % p; for (const auto& z : w) { long& y = c[z.first]; y = ((y - f * z.second) % p + p) % p; if (!y) c.erase(z.first); } }
        if (!c.empty()) { const int j = c.rbegin()->first; low[j] = (int)i; dead[i] = 1; const int q = (int)C[j].v.size() - 1; if (q <= maxdim) out[q].push_back({std::sqrt(std::max(0.0, C[j].r.h)), std::sqrt(std::max(0.0, C[i].r.h))}); }
    }
    for (size_t i = 0; i < C.size(); ++i) if (!dead[i] && low[i] < 0 && (int)C[i].v.size() - 1 <= maxdim) out[C[i].v.size() - 1].push_back({std::sqrt(std::max(0.0, C[i].r.h)), INFINITY});
    return out;
}
}  // namespace oracle

static std::vector<Dgm> dgms(const Barcode& b, int maxdim) { std::vector<Dgm> r(maxdim + 1); for (int k = 0; k <= maxdim && k < (int)b.size(); ++k) for (auto& x : b[k]) r[k].push_back({x.birth, x.death}); return r; }
static std::vector<Dgm> of_complex(FilteredComplex C, int maxdim, uint64_t p) { Prepared P(C); const int m = std::min(maxdim, std::max(0, P.D)); ExplicitBackend be(P, m); return dgms(run_field(be, p, 0, m, nullptr).bars, maxdim); }
// the program's own route from an engine name to a barcode ("auto" in R^3: cech3.hpp)
static std::vector<Dgm> engine(Vec x, int d, int maxdim, uint64_t p, const std::string& e, int threads) {
    cechd::Scale sc; const int md = cechd::relevant_degree(maxdim, d, x.size() / d);
    if (d == 3 && e == "auto") return of_complex(cech3::morse_complex(x, md, sc), maxdim, p);
    cech3::normalise(x, d, sc); cechd::ChooseOptions co; co.engine = e; co.coeff = std::to_string(p); co.threads = threads; co.cert.threads = threads;
    cechd::Choice ch = cechd::choose(x, d, md, sc, co);
    if (ch.plane) return dgms(run_field(*ch.plane, p, 0, ch.plane->maxdim(), nullptr).bars, maxdim);
    if (ch.lazy) {
        try { return dgms(run_field(*ch.lazy, p, 0, ch.lazy->maxdim(), nullptr).bars, maxdim); }
        catch (const cechd::BudgetExceeded&) { ch = cechd::after_long_column(x, d, md, sc, co, std::sqrt(ch.lazy->max_critical_r2())); }
    }
    return of_complex(std::move(ch.complex), maxdim, p);
}
// "" if the diagrams agree up to eps once bars of length at most 4 eps are dropped (they are stable up to rounding)
static std::string differ(const std::vector<Dgm>& A, const std::vector<Dgm>& B, double eps) {
    for (size_t k = 0; k < A.size(); ++k) {
        Dgm a, b; for (auto& x : A[k]) if (!(x.second - x.first <= 4 * eps)) a.push_back(x);
        for (auto& x : B[k]) { if (!(x.second > x.first)) return "a bar of length <= 0"; if (!(x.second - x.first <= 4 * eps)) b.push_back(x); }
        if (a.size() != b.size()) return "H" + std::to_string(k) + ": " + std::to_string(a.size()) + " bars expected, " + std::to_string(b.size()) + " found";
        for (auto& x : a) {
            size_t best = 0; double m = INFINITY;
            for (size_t i = 0; i < b.size(); ++i) { const double e = std::isinf(x.second) && std::isinf(b[i].second) ? 0 : std::fabs(x.second - b[i].second), q = std::max(e, std::fabs(x.first - b[i].first)); if (q < m) { m = q; best = i; } }
            if (!(m <= 2 * eps)) return "H" + std::to_string(k) + ": a bar without a partner";
            b.erase(b.begin() + (long)best);
        }
    }
    return "";
}

int main(int argc, char** argv) {
    const int T = argc > 1 ? atoi(argv[1]) : 1500; std::mt19937_64 g(argc > 2 ? strtoull(argv[2], nullptr, 10) : 20261227);
    auto U = [&]() { return (double)(g() >> 11) * 0x1p-53; }; auto I = [&](int a, int b) { return a + (int)(g() % (uint64_t)(b - a + 1)); }; auto N = [&]() { double s = -6; for (int i = 0; i < 12; ++i) s += U(); return s; };
    long checks = 0, fails = 0; std::map<std::string, std::pair<long, long>> by;
    auto check = [&](const std::string& what, const std::string& w, const Vec& X, int d, int q) {
        ++checks; ++by[what].first; if (w.empty()) return; ++fails; ++by[what].second;
        if (fails <= 12) { fprintf(stderr, "FAIL %s: %s (%zu points in R^%d, H<=%d)\n", what.c_str(), w.c_str(), X.size() / d, d, q); if (X.size() <= 24) for (size_t i = 0; i < X.size(); ++i) fprintf(stderr, "%.17g%c", X[i], (i + 1) % d ? ' ' : '\n'); }
    };
    static const char* names[] = {"uniform", "integer", "lattice/k", "rotated lattice", "jitter", "cospherical", "sphere", "repeats", "nearly coincident", "line", "flat", "nearly flat", "far", "multiscale", "simplex", "circle", "tiny coordinates"};
    for (int t = 0; t < T; ++t) {
        const int kind = t % 17, d = I(1, 9), q = I(0, std::min(d, 4)); static const int most[] = {26, 16, 12, 10, 9}; const int n = I(q ? 3 : 1, most[q]);
        Vec X((size_t)n * d); auto at = [&](int i, int c) -> double& { return X[(size_t)i * d + c]; };
        Vec rot((size_t)d * d); for (double& v : rot) v = N();                         // Gram-Schmidt: a rotation, up to rounding
        for (int i = 0; i < d; ++i) {
            for (int j = 0; j < i; ++j) { double s = 0; for (int c = 0; c < d; ++c) s += rot[i * d + c] * rot[j * d + c]; for (int c = 0; c < d; ++c) rot[i * d + c] -= s * rot[j * d + c]; }
            double s = 0; for (int c = 0; c < d; ++c) s += rot[i * d + c] * rot[i * d + c]; s = std::sqrt(s);
            for (int c = 0; c < d; ++c) rot[i * d + c] /= s;
        }
        static const double jit[] = {1e-15, 1e-12, 1e-10}, div[] = {3, 7, 10, 13}, sh[] = {0, 0.1, 0.3}; const double J = jit[I(0, 2)], K = div[I(0, 3)], S = sh[I(0, 2)]; const int side = d <= 3 ? 3 : 2, r = I(1, d);
        Vec a((size_t)n * r), b((size_t)r * d); for (double& v : a) v = I(0, 5); for (double& v : b) v = I(-2, 2); std::vector<int> perm(d); std::iota(perm.begin(), perm.end(), 0); Vec abs(d), aniso(d), off(d); for (int c = 0; c < d; ++c) { abs[c] = I(0, 3); aniso[c] = std::ldexp(1.0, I(-16, 0)); off[c] = I(-3, 3) * 1e6; }
        for (int i = 0; i < n; ++i) {
            Vec z(d); for (double& v : z) v = I(0, side - 1); const double ms = std::ldexp(1.0, -I(0, 40)); std::shuffle(perm.begin(), perm.end(), g); double nn = 0; Vec nv(d); for (double& v : nv) { v = N(); nn += v * v; } nn = std::sqrt(nn); const int src = I(0, std::max(0, i - 1));
            for (int c = 0; c < d; ++c) {
                double rz = 0, fl = 0; for (int j = 0; j < d; ++j) rz += z[j] * rot[j * d + c]; for (int j = 0; j < r; ++j) fl += a[(size_t)i * r + j] * b[(size_t)j * d + c];
                at(i, c) = kind == 0 ? U() * (t % 2 ? 1 : aniso[c]) : kind == 1 ? z[c] : kind == 2 ? z[c] / K + S : kind == 3 ? rz + S : kind == 4 ? z[c] + J * N() : kind == 5 ? abs[perm[c]] * (g() % 2 ? 1 : -1) : kind == 6 ? nv[c] / nn
                    : kind == 7 ? (i && t % 2 ? at(src, c) : U()) : kind == 8 ? (i && src % 2 ? at(src, c) + J * N() : U()) : kind == 9 ? I(0, 9) * b[c] : kind == 10 ? fl : kind == 11 ? fl + 1e-13 * N() : kind == 12 ? U() + off[c] : kind == 13 ? U() * ms
                    : kind == 14 ? (c == i % d ? 1 + i / d : 0) : kind == 15 ? (c == 0 ? std::cos(6.283185307179586 * i / n) : c == 1 ? std::sin(6.283185307179586 * i / n) : 0) : (g() % 3 ? U() : std::ldexp(U(), -I(100, 900)));
            }
        }
        double ext = 0; for (int c = 0; c < d; ++c) for (int i = 0; i < n; ++i) ext = std::max(ext, std::fabs(at(i, c) - at(0, c))); if (!(ext > 0)) ext = 1;
        const uint64_t p = t % 3 ? 2 : 3; const double eps = 1e-8 * ext; const std::vector<Dgm> want = oracle::cech(X, d, q, (long)p);
        const bool flatIn = kind == 9 || kind == 10 || kind == 11 || kind == 15 || kind == 14;
        std::vector<std::string> E = {"auto", "explicit"}; if (q <= 1) E.push_back("edges"); if (q <= 3) E.push_back("lazy"); if (d == 2) E.push_back("plane"); if (d <= 6 && !flatIn) E.push_back("delaunay");
        const int ex = t % 5 == 0 ? (g() % 2 ? 1 : -1) * I(5, 460) : 0;      // a power of two times the points
        Vec Y = X; if (ex) for (double& v : Y) v = std::ldexp(v, ex);
        for (const std::string& e : E) for (int th = 1; th <= (e == "auto" || e == "explicit" ? 2 : 1); ++th) {
            std::string w;
            try {
                std::vector<Dgm> got = engine(Y, d, q, p, e, th); if (ex) for (Dgm& D : got) for (auto& x : D) { x.first = std::ldexp(x.first, -ex); x.second = std::ldexp(x.second, -ex); }
                w = differ(want, got, eps);
            } catch (const std::exception& z) {
                w = z.what(); const bool may = (e == "delaunay" && w.find("affinely span") != std::string::npos) || (e == "edges" && w.find("nearly coincident") != std::string::npos); if (may) continue;
            }
            if (!w.empty() && ex) w += " [times 2^" + std::to_string(ex) + "]";
            check(e + ", " + names[kind], w, X, d, q);
        }
    }
    // inputs that failed once
    struct Case { const char* name; int d, q; Vec X; };
    const std::vector<Case> cases = {
        {"five points of the lattice Z^3 / 7 + 0.1", 3, 2, {0 / 7. + .1, 1 / 7. + .1, 2 / 7. + .1, 1 / 7. + .1, 1 / 7. + .1, 0 / 7. + .1, 1 / 7. + .1, 2 / 7. + .1, 1 / 7. + .1, 2 / 7. + .1, 2 / 7. + .1, 0 / 7. + .1, 0 / 7. + .1, 0 / 7. + .1, 1 / 7. + .1}},
        {"a unit cube up to rounding", 3, 1, {1.0, 1.9999999999999987, 1.0000000000000007, 3.143103649445919e-16, 1.0, 4.795063810214121e-16, 0.9999999999999993, 1.0000000000000018, 0.9999999999999993, 1.9999999999999984, 1.0000000000000009, -3.6463905399382317e-16, 0.9999999999999977, 0.9999999999999994, 2.0, 1.0000000000000013, 0.9999999999999996, 1.0000000000000007, 1.9999999999999993, 1.9999999999999998, 2.0, 0.9999999999999992, 1.0000000000000004, 1.000000000000001}},
        {"clusters of diameter 1e-15", 2, 1, {0.09634005073553109, 0.44290860159599266, 0.9130889079953636, 0.3003635037427692, 0.9130889079953628, 0.30036350374276877, 0.23383022527651376, 0.34743864494902954, 0.9130889079953636, 0.3003635037427704, 0.19530819073491756, 0.7302932762666474, 0.9130889079953621, 0.30036350374276927, 0.233830225276514, 0.3474386449490295, 0.23383022527651348, 0.3474386449490287, 0.19691659764399394, 0.12358722009252066, 0.23383022527651443, 0.347438644949029, 0.1452426056193019, 0.1596834332783218, 0.14524260561930116, 0.15968343327832268, 0.670028363027107, 0.7130276203660302, 0.14524260561930288, 0.1596834332783246, 0.670028363027107, 0.7130276203660291}},
        {"a line up to 1e-13", 3, 2, {4.000000000000117, -2.000000000000071, 3.999999999999844, 10.000000000000055, -4.9999999999999805, 10.000000000000005, 4.000000000000051, -2.000000000000154, 3.9999999999999623, 9.999999999999947, -4.999999999999923, 10.000000000000043, 10.00000000000007, -5.000000000000182, 9.999999999999952, 10.00000000000005, -5.000000000000092, 9.999999999999957, 3.510566436769155e-14, 4.427356004396519e-14, 2.1062269183673977e-14, 10.000000000000028, -5.0000000000000835, 9.999999999999968, 10.00000000000005, -4.999999999999953, 9.99999999999993, 4.000000000000054, -1.99999999999998, 3.9999999999999685, 9.99999999999993, -5.000000000000007, 9.999999999999876, 8.299532479836798e-14, 8.03163089783546e-14, 8.015076101805133e-14}},
        {"distances down to 1e-36", 2, 1, {0.0, 0.0, 3.657105760506329e-36, 0.0, 0.8802201500577189, 0.0, 0.6401515325590776, 0.0, 0.6754352196488868, 0.0, 0.34978952782179373, 0.0, 0.4035964033639623, 0.0, 1.6636184934532824e-35, 0.0, 0.3, 0.4, 3e-20, 2e-20}},
    };
    for (const Case& c : cases) {
        const std::vector<Dgm> want = oracle::cech(c.X, c.d, c.q, 2);
        for (const char* e : {"auto", "explicit", "lazy", "delaunay"}) for (int th = 1; th <= 2; ++th) { std::string w; try { w = differ(want, engine(c.X, c.d, c.q, 2, e, th), 1e-8); } catch (const std::exception& z) { w = z.what(); if (w.find("affinely span") != std::string::npos) continue; } check(std::string(e) + ", " + c.name, w, c.X, c.d, c.q); }
    }
    // lattices in R^3 with steps that are not dyadic: the default engine against the general Delaunay engine
    for (int t = 0; t < T / 30; ++t) {
        const int m = I(3, 5); static const double div[] = {3, 7, 10, 13}, sh[] = {0, 0.1, 0.3}; const double K = div[t % 4], S = sh[I(0, 2)]; Vec X;
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) for (int k = 0; k < m; ++k) if (t % 2 || g() % 5) { X.push_back(i / K + S); X.push_back(t % 3 ? j / K + S : 0.7 * j); X.push_back(k / K + S); }
        std::string w; try { w = differ(engine(X, 3, 2, 2, "delaunay", 1), engine(X, 3, 2, 2, "auto", 1), 1e-8); } catch (const std::exception& z) { w = z.what(); } check("auto, lattice in R^3", w, X, 3, 2);
    }
    for (auto& x : by) if (x.second.second) fprintf(stderr, "%s: %ld of %ld wrong\n", x.first.c_str(), x.second.second, x.second.first);
    printf("t_cech_robust: %ld checks, %ld failures\n", checks, fails); return fails != 0;
}
