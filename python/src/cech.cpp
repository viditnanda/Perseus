// Cech and alpha filtrations of points.
#include "common.hpp"
#include "perseus/cech3.hpp"
#include "perseus/cech_any.hpp"

// Cech / alpha filtration of points in R^3: the Morse complex over Z (valid by construction, see
// tests/t_cech3.cpp), solved like any explicit complex; integral/image/torsion go through the reduction.
// Points in R^d, d != 3 (or an engine asked for): cech_any.hpp chooses the route
static py::dict solve_cech_any(py::array_t<double, py::array::c_style | py::array::forcecast> points, int maxdim, const std::string& scale,
                               const std::string& engine, bool integral, py::object image, const SolveOpts& o) {
    const int D = (int)points.shape(1);
    std::vector<double> X(points.data(), points.data() + points.size());
    int md = cechd::relevant_degree(maxdim, D, (size_t)points.shape(0));
    cechd::Scale sc = cech3::parse_scale(scale); cech3::normalise(X, D, sc);
    cechd::ChooseOptions co; co.engine = engine; co.coeff = o.coeff; co.fp = o.fp;
    co.cert.mode = o.mode; co.cert.seed = o.seed; co.cert.target_log2 = -o.target; co.cert.threads = o.threads > 0 ? o.threads : (int)std::max(1u, std::thread::hardware_concurrency()); co.threads = o.threads; co.cycles = o.any_cycles();
    cechd::Choice ch; bool gave_up = false;
    { py::gil_scoped_release nogil; ch = cechd::choose(X, D, md, sc, co); if (ch.lazy && (integral || !image.is_none() || o.torsion)) ch = cechd::explicit_certified(X, D, md, sc, co, std::sqrt(ch.lazy->max_critical_r2())); }
    auto info_of = [&](const cechd::Choice& c) {
        const cechd::Stats& s = c.lazy ? c.lazy->stats() : c.stats;
        py::dict info;
        info["dimension"] = D; info["points"] = s.input_points; info["duplicates"] = s.duplicates;
        info["engine"] = c.engine; info["reason"] = c.reason; info["lazy_gave_up"] = gave_up;
        if (c.engine == "explicit") { info["threshold"] = c.threshold * sc.unit; info["rounds"] = c.rounds; }
        if (c.engine == "delaunay" || c.engine == "plane") info["delaunay_simplices"] = s.delaunay_simplices;
        py::list cc; for (int k = 0; k <= std::min(cechd::MAXV - 1, md + 1); ++k) cc.append(s.critical[k]); info["critical_cells"] = py::tuple(cc);
        return info;
    };
    py::dict res;
    if (ch.lazy) {
        try { res = solve(*ch.lazy, o); res["cech"] = info_of(ch); return res; }
        catch (const cechd::Builder::BudgetExceeded&) { gave_up = true; py::gil_scoped_release nogil; ch = cechd::after_long_column(X, D, md, sc, co, std::sqrt(ch.lazy->max_critical_r2())); }
    }
    py::dict info = info_of(ch);
    if (o.any_cycles()) {
        FilteredComplex C = ch.plane ? ch.plane->complex() : std::move(ch.complex); SolveOpts o2 = o; o2.cycles = o2.cocycles = false;
        {
            Prepared P(C); ExplicitBackend be(P, md, auto_direction(P, std::min(md, std::max(P.D, 0)))); cycles::ExplicitModel M(P, md);
            Solved sol; res = solve(be, o, &sol, [&](uint64_t p) { return M.pair(p); }); add_chains(res, M, sol, o.cyc, ch.expander.get());
        }
        if (integral || !image.is_none()) { o2.torsion = false; res["integral"] = solve_chain(std::move(C), md, false, "auto", true, integral, image, o2)["integral"]; }
        res["cech"] = info; return res;
    }
    if (ch.plane && !integral && image.is_none() && !o.torsion) { res = solve(*ch.plane, o); res["cech"] = info; return res; }
    FilteredComplex C = ch.plane ? ch.plane->complex() : std::move(ch.complex);
    if (integral || !image.is_none() || o.torsion) res = solve_chain(std::move(C), md, false, "auto", true, integral, image, o);
    else {
        Prepared P(C); FilteredComplex().dim.swap(C.dim);
        ExplicitBackend be(P, md, auto_direction(P, std::min(md, std::max(P.D, 0))));
        res = solve(be, o);
    }
    res["cech"] = info;
    return res;
}

static py::dict solve_cech(py::array_t<double, py::array::c_style | py::array::forcecast> points, int maxdim, const std::string& scale,
                           bool integral, py::object image, const SolveOpts& o, const std::string& engine = "auto") {
    if (points.ndim() != 2 || points.shape(1) < 1) throw std::invalid_argument("cech: points must be an (n, d) array");
    if (engine != "auto" && engine != "plane" && engine != "edges" && engine != "delaunay" && engine != "lazy" && engine != "explicit") throw std::invalid_argument("cech: engine must be 'auto', 'plane', 'edges', 'delaunay', 'lazy' or 'explicit'");
    if (o.cocycles) throw std::invalid_argument("cech: cocycles are not available (cycles are)");
    if (o.any_cycles() || points.shape(1) != 3 || (engine != "auto" && engine != "delaunay")) return solve_cech_any(points, maxdim, scale, engine, integral, image, o);
    std::vector<double> xyz(points.data(), points.data() + points.size());
    int md = std::max(0, std::min(maxdim, 2));
    cech3::Stats cs; FilteredComplex C; cech3::Scale sc = cech3::parse_scale(scale);
    { py::gil_scoped_release nogil; C = cech3::morse_complex(xyz, md, sc, &cs); }
    py::dict info;
    info["points"] = cs.input_points; info["duplicates"] = cs.duplicates; info["affine_dimension"] = cs.affine_dim;
    info["delaunay_tetrahedra"] = cs.delaunay_tets; info["integral_coordinates"] = cs.integral;
    info["critical_cells"] = py::make_tuple(cs.critical[0], cs.critical[1], cs.critical[2], cs.critical[3]);
    info["exact_fallbacks"] = cs.exact_fallbacks; info["symbolic_decisions"] = cs.symbolic_decisions;
    py::dict secs; secs["triangulate"] = cs.t_triangulate; secs["critical_cells"] = cs.t_extract; secs["exact_order"] = cs.t_order; secs["morse_complex"] = cs.t_morse;
    info["seconds"] = secs;
    py::dict res;
    if (integral || !image.is_none() || o.torsion) res = solve_chain(std::move(C), md, false, "auto", true, integral, image, o);
    else {
        Prepared P(C); FilteredComplex().dim.swap(C.dim);
        ExplicitBackend be(P, md, auto_direction(P, std::min(md, std::max(P.D, 0))));
        res = solve(be, o);
    }
    res["cech"] = info;
    return res;
}

void bind_cech(py::module_& m) {
    m.def("cech", [](py::array_t<double, py::array::c_style | py::array::forcecast> points, int maxdim, std::string scale, bool integral, py::object image,
                     py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target,
                     bool torsion, std::string classify_by, py::object cycles, py::object cocycles, double cycle_min_length, std::string engine) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target); o.torsion = torsion; o.classify_by = classify_by; set_cycles(o, cycles, cocycles, cycle_min_length);
        return solve_cech(points, maxdim, scale, integral, image, o, engine);
    }, py::arg("points"), py::arg("maxdim") = 2, py::arg("scale") = "radius", py::arg("integral") = false, py::arg("image") = py::none(),
       COMMON_ARGS, TORSION_ARGS, CYCLE_ARGS, py::arg("engine") = "auto",
       "Cech persistence of a point cloud in R^d (an (n, d) array). The Cech, Delaunay-Cech and alpha filtrations have\n"
       "the same barcode, so this is also alpha persistence (perseus.alpha is the same function).\n"
       "scale: 'radius' (default), 'squared' (r^2, GUDHI's alpha convention) or 'diameter'. maxdim: any degree\n"
       "up to d - 1 (there is no homology above), at most 10.\n"
       "Computed on the discrete gradient of the Cech radius function over Z (exact predicates; no general position\n"
       "assumed), so coeff, mode, integral, image and torsion work as for any explicit complex.\n"
       "engine: 'auto' (default), 'plane' (R^2: union-find and duality), 'edges' (H0 and H1 only; under auto for d >= 5, and d = 4 up to 6000 points), 'delaunay'\n"
       "(critical faces of the Delaunay triangulation; under auto for d <= 5, d = 6 for maxdim >= 2, and maxdim > 3), 'lazy' (lazy cohomology, for high dimension) or 'explicit' (the Morse\n"
       "complex below a certified threshold).\n"
       "cycles: True or a list of degrees, for representative cycles as chains of simplices on the points (r['cycles']).\n"
       "r['cech'] reports the engine, the critical cells and the timings.");
}
