// Vietoris-Rips and flag complexes.
#include "common.hpp"
#include "perseus/rips_engine.hpp"
#include "perseus/rips_components.hpp"
#include "perseus/collapse.hpp"

// the same route choice as the command line: the implicit Rips engine, on neighbour lists when prefer_lists says so, else on
// tables, edge-collapsed for maxdim >= 2 when that pays; the explicit flag complex for engine="sparse", or when colex indices would overflow
static py::dict solve_rips(RipsInput& R, int maxdim, const std::string& engine, const std::string& collapse, const SolveOpts& o) {
    if (engine != "auto" && engine != "implicit" && engine != "lists" && engine != "sparse") throw std::invalid_argument("engine must be 'auto', 'implicit', 'lists' or 'sparse'");
    if (!std::isfinite(R.threshold)) R.threshold = enclosing_radius_any(R);
    std::vector<WEdge> E;
    auto explicit_flag = [&]() {
        E = radius_edges(R, R.threshold);
        FilteredComplex C = flag_complex(R.n, E, R.vertex_birth, maxdim + 1);
        Prepared P(C); C = FilteredComplex();
        ExplicitBackend be(P, maxdim, auto_direction(P, maxdim));
        if (!o.any_cycles()) return solve(be, o);
        cycles::ExplicitModel X(P, maxdim); X.name_by_vertices();
        Solved sol; py::dict res = solve(be, o, &sol, [&](uint64_t p) { return X.pair(p); }); add_cycles(res, X, sol, o);
        return res;
    };
    if (engine == "sparse") return explicit_flag();
    const bool fits = RipsBackend::fits(R.n, maxdim), lists = engine == "lists" || (engine == "auto" && prefer_lists(R, E, fits));
    if (lists) { if (E.empty()) E = radius_edges(R, R.threshold); as_graph(R, E); }
    if (!lists && R.vertex_birth.empty() && !o.any_cycles() && use_rips_components(E, o.coeff, o.mode, maxdim, o.fp, false, o.torsion)) {
        std::optional<RipsComponents> parts;
        {
            py::gil_scoped_release nogil;
            parts = split_rips(R, E, maxdim, o.threads, collapse == "full" ? "off" : collapse);
        }
        if (parts) {
            auto options = o;
            options.threads = parts->candidate_threads;
            return solve(*parts, options);
        }
    }
    if (!fits && engine == "auto") return explicit_flag();
    if (!lists) R.densify();
    // a cycle on the collapsed complex is one on the complex itself; a cocycle is not, so then there is no collapse
    // "auto": the engine decides, before its first run
    if (!lists && collapse != "auto" && collapse_implicit_input(R, maxdim, collapse == "full" || o.cocycles ? "off" : collapse) && engine == "auto") lists_if_sparse(R);
    RipsBackend be(R, maxdim); if (collapse == "auto" && !o.cocycles) be.collapse_if_worthwhile(false, engine == "auto");
    if (!o.any_cycles()) return solve(be, o);
    cycles::RipsModel X(be); if (o.cocycles && o.coeff != "Q" && o.coeff != "q" && o.coeff != "0") X.hint = o.coc;
    Solved sol; py::dict res = solve(be, o, &sol, [&](uint64_t p) { return X.pair(p); }); add_cycles(res, X, sol, o);
    return res;
}

static RipsInput rips_from_numpy(py::object points, py::object distances) {
    RipsInput R;
    if (!points.is_none()) {
        auto P = py::array_t<double, py::array::c_style | py::array::forcecast>(points);
        if (P.ndim() != 2) throw std::invalid_argument("points must be a 2d array (n, d)");
        R.n = (int)P.shape(0); R.pdim = (int)P.shape(1);
        R.pts.assign(P.data(), P.data() + P.size());
        if (R.pdim == 0) throw std::invalid_argument("points must have at least one coordinate");
    } else if (!distances.is_none()) {
        auto D = py::array_t<double, py::array::c_style | py::array::forcecast>(distances);
        if (D.ndim() == 2) {
            auto a = D.unchecked<2>(); int n = (int)D.shape(0);
            if (D.shape(1) != n) throw std::invalid_argument("distance matrix must be square");
            R.n = n; R.lower.resize((size_t)n * (n - 1) / 2);
            for (int i = 1; i < n; ++i) for (int j = 0; j < i; ++j) R.lower[(size_t)i * (i - 1) / 2 + j] = a(i, j);
        } else if (D.ndim() == 1) {      // condensed lower triangle, row by row (Ripser order)
            auto a = D.unchecked<1>(); size_t m = (size_t)D.shape(0);
            R.n = (int)std::llround((1 + std::sqrt(1 + 8.0 * m)) / 2);
            if ((size_t)R.n * (R.n - 1) / 2 != m) throw std::invalid_argument("condensed distances: length is not triangular");
            R.lower.resize(m); for (size_t i = 0; i < m; ++i) R.lower[i] = a(i);
        } else throw std::invalid_argument("distances must be 1d (lower triangle) or 2d");
    } else throw std::invalid_argument("give points or distances");
    return R;
}

void bind_rips(py::module_& m) {
    m.def("rips", [](py::object points, py::object distances, int maxdim, py::object threshold, std::string engine, std::string collapse,
                     bool explicit_engine, py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target, py::object cycles, py::object cocycles, double cycle_min_length) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target); set_cycles(o, cycles, cocycles, cycle_min_length);
        RipsInput R = rips_from_numpy(points, distances);
        R.threshold = threshold.is_none() ? std::numeric_limits<double>::infinity() : threshold.cast<double>();
        return solve_rips(R, maxdim, explicit_engine ? "sparse" : engine, collapse, o);
    }, py::arg("points") = py::none(), py::arg("distances") = py::none(), py::arg("maxdim") = 1, py::arg("threshold") = py::none(),
       py::arg("engine") = "auto", py::arg("collapse") = "auto", py::arg("explicit_engine") = false, COMMON_ARGS, CYCLE_ARGS,
       "Vietoris-Rips persistence of a point cloud (n, d) or a distance matrix (square or condensed)." CYCLE_DOC "\n'cells' is an (m, k + 1) array of vertices; the boundary of a simplex is the alternating sum over its sorted vertices.");

    m.def("flag", [](std::vector<std::tuple<int, int, double>> edges, std::vector<double> vertex_births, int maxdim, std::string engine,
                     std::string collapse, py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target, py::object cycles, py::object cocycles, double cycle_min_length) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target); set_cycles(o, cycles, cocycles, cycle_min_length);
        int n = (int)vertex_births.size();
        for (auto& e : edges) n = std::max(n, std::max(std::get<0>(e), std::get<1>(e)) + 1);
        std::vector<double> vb(n, 0.0); for (size_t i = 0; i < vertex_births.size(); ++i) vb[i] = vertex_births[i];
        RipsInput R; R.n = n; R.from_edges = true; R.threshold = std::numeric_limits<double>::infinity();
        for (auto& e : edges) {
            int a = std::get<0>(e), b = std::get<1>(e); double w = std::get<2>(e);
            if (a == b || a < 0 || b < 0) throw std::invalid_argument("flag: bad edge");
            if (w < std::max(vb[a], vb[b])) throw std::invalid_argument("flag: an edge is born before one of its endpoints");
        }
        R.edges = std::move(edges);
        bool any = false; for (double x : vb) if (x != 0) any = true;
        if (any) R.vertex_birth = vb;
        return solve_rips(R, maxdim, engine, collapse, o);
    }, py::arg("edges"), py::arg("vertex_births") = std::vector<double>(), py::arg("maxdim") = 1, py::arg("engine") = "auto",
       py::arg("collapse") = "auto", COMMON_ARGS, CYCLE_ARGS,
       "Clique (flag) filtration of a weighted graph: edges as (u, v, birth); optional vertex births." CYCLE_DOC);

    // for perseus/compat.py only. The upper triangle of a square float matrix; adds num_edges, counted before any collapse
    m.def("_rips_f32", [](py::array_t<float, py::array::forcecast> D, int maxdim, double threshold, py::object coeff, py::object cocycles, std::string collapse) {
        SolveOpts o = make_opts(coeff, false, 0, {}, "proved", py::none(), 64); set_cycles(o, py::bool_(false), cocycles, 0);
        if (D.ndim() != 2 || D.shape(0) != D.shape(1)) throw std::invalid_argument("distance matrix must be square");
        RipsInput R; R.n = (int)D.shape(0); const size_t n = R.n;
        auto a = D.unchecked<2>(); bool nan = false; size_t edges = 0; const bool cut = std::isfinite(threshold);
        for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n; ++j) { const float x = a(i, j); nan |= x != x; edges += x <= threshold; }
        if (nan) throw std::invalid_argument("the distances contain NaN");
        R.threshold = threshold;
        if (cut && n > 1 && (n > 30000 || (double)edges * 200 <= (double)n * n)) {        // see prefer_lists
            R.from_edges = true; R.edges.reserve(edges);
            for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n; ++j) { const float x = a(i, j); if (x <= threshold) R.edges.emplace_back((int)j, (int)i, x); }
        } else {
            R.lower.resize(n ? n * (n - 1) / 2 : 0);
            for (size_t j0 = 0; j0 < n; j0 += 64) for (size_t i = 0; i < n; ++i)                  // by blocks: D is read by rows, lower is written by columns
                for (size_t j = std::max(j0, i + 1); j < std::min(j0 + 64, n); ++j) R.lower[j * (j - 1) / 2 + i] = a(i, j);
            if (!cut) { R.threshold = enclosing_radius(R); edges = 0; for (double x : R.lower) edges += x <= R.threshold; }
        }
        py::dict res = solve_rips(R, maxdim, "auto", collapse, o); res["num_edges"] = edges; return res;
    });

    // edges i[e] < j[e] born at w[e], and the births of the vertices. In degree 0 a union-find, for graphs of any size
    m.def("_flag_f32", [](py::array_t<int64_t, py::array::c_style | py::array::forcecast> i, py::array_t<int64_t, py::array::c_style | py::array::forcecast> j,
                          py::array_t<double, py::array::c_style | py::array::forcecast> w, py::array_t<double, py::array::c_style | py::array::forcecast> births,
                          int maxdim, py::object coeff, py::object cocycles) {
        SolveOpts o = make_opts(coeff, false, 0, {}, "proved", py::none(), 64); set_cycles(o, py::bool_(false), cocycles, 0);
        const size_t m = i.size(); const int n = (int)births.size(); const double* vb = births.data();
        if ((size_t)j.size() != m || (size_t)w.size() != m) throw std::invalid_argument("i, j and w must have the same length");
        for (size_t e = 0; e < m; ++e) {
            const int64_t a = i.data()[e], b = j.data()[e];
            if (a < 0 || b <= a || b >= n) throw std::invalid_argument("bad edge");
            if (!(w.data()[e] >= std::max(vb[a], vb[b]))) throw std::invalid_argument("an edge is born before one of its endpoints");
        }
        if (maxdim == 0) {
            Barcode bars(1);
            {
                py::gil_scoped_release nogil;
                std::vector<uint32_t> ord(m); for (size_t e = 0; e < m; ++e) ord[e] = (uint32_t)e;
                const double* ww = w.data(); std::sort(ord.begin(), ord.end(), [&](uint32_t x, uint32_t y) { return ww[x] < ww[y]; });
                std::vector<int> par(n); for (int v = 0; v < n; ++v) par[v] = v;            // roots: the oldest vertex
                auto find = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
                for (uint32_t e : ord) {
                    int a = find((int)i.data()[e]), b = find((int)j.data()[e]); if (a == b) continue;
                    if (vb[b] < vb[a]) std::swap(a, b);
                    par[b] = a; if (ww[e] > vb[b]) bars[0].push_back({vb[b], ww[e]});
                }
                for (int v = 0; v < n; ++v) if (par[v] == v) bars[0].push_back({vb[v], std::numeric_limits<double>::infinity()});
            }
            py::dict res; res["barcode"] = bars_to_py(bars); return res;
        }
        RipsInput R; R.n = n; R.from_edges = true; R.threshold = std::numeric_limits<double>::infinity(); R.edges.reserve(m);
        for (size_t e = 0; e < m; ++e) R.edges.emplace_back((int)i.data()[e], (int)j.data()[e], w.data()[e]);
        bool any = false; for (int v = 0; v < n; ++v) any |= vb[v] != 0;
        if (any) R.vertex_birth.assign(vb, vb + n);
        return solve_rips(R, maxdim, "auto", "auto", o);
    });
}
