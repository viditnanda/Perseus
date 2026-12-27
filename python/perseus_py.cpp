// Python bindings for Perseus 6 (pybind11).
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include "perseus/io.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/rips_engine.hpp"
#include "perseus/rips_components.hpp"
#include "perseus/cubical_engine.hpp"
#include "perseus/certify.hpp"
#include "perseus/collapse.hpp"
#include "perseus/chain.hpp"
#include "perseus/simplicial_set.hpp"
#include "perseus/magnitude.hpp"
#include "perseus/pc_group.hpp"
#include "perseus/sylow.hpp"
#include "perseus/pc_maps.hpp"
#include "perseus/laurent.hpp"
#include "perseus/torsion.hpp"
#include "perseus/cech3.hpp"
#include "perseus/cech_any.hpp"
#include "perseus/cycles.hpp"
#include <thread>
#include <cmath>

namespace py = pybind11;
using namespace perseus;

static py::list bars_to_py(const Barcode& bc) {
    py::list out;
    for (auto& v : bc) {
        py::array_t<double> a({(py::ssize_t)v.size(), (py::ssize_t)2});
        auto m = a.mutable_unchecked<2>();
        for (size_t i = 0; i < v.size(); ++i) { m(i, 0) = v[i].birth; m(i, 1) = v[i].death; }
        out.append(a);
    }
    return out;
}
static py::object bigint_to_py(const BigInt& x) { return py::int_(py::str(x.str())); }

struct SolveOpts {
    std::string coeff = "Q", mode = "proved";
    bool classify = true;
    int threads = 0;
    std::vector<uint64_t> fp;
    std::string seed;
    double target = 64;
    std::string classify_by = "auto";
    bool torsion = false;
    bool cycles = false, cocycles = false; cycles::Request cyc, coc;      // which of the two, and in which degrees
    bool any_cycles() const { return cycles || cocycles; }
};
static SolveOpts make_opts(py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target) {
    SolveOpts o; o.coeff = py::str(coeff).cast<std::string>(); o.classify = classify; o.threads = threads; o.fp = std::move(fp);
    if (mode != "auto" && mode != "fast" && mode != "proved") throw std::invalid_argument("mode must be 'auto', 'fast' or 'proved'");
    o.mode = mode; if (seed.is_none()) o.seed.clear();
    else if (py::isinstance<py::int_>(seed)) o.seed = py::str(py::module_::import("builtins").attr("format")(seed, "x")).cast<std::string>();
    else o.seed = seed.cast<std::string>();
    if (!o.seed.empty()) parse_seed(o.seed); o.target = target;
    return o;
}

// what the cycle stage needs from a solved barcode
struct Solved { Certificate cert; Barcode bars; bool rational = true; uint64_t p = 0; };
// cycles=, cocycles=: False, True (every degree) or a list of degrees
static bool degrees_from_py(py::handle h, std::vector<int>& out) {
    if (h.is_none()) return false;
    if (!py::isinstance<py::sequence>(h) || py::isinstance<py::str>(h)) return py::bool_(py::reinterpret_borrow<py::object>(h));
    out = h.cast<std::vector<int>>(); return !out.empty();
}
static void set_cycles(SolveOpts& o, py::handle cycles, py::handle cocycles, double min_length) {
    if (!(min_length >= 0)) throw std::invalid_argument("cycle_min_length must be >= 0");
    o.cycles = degrees_from_py(cycles, o.cyc.degrees); o.cocycles = degrees_from_py(cocycles, o.coc.degrees); o.coc.co = true;
    o.cyc.min_length = o.coc.min_length = min_length;
    if (o.any_cycles() && (o.coeff == "Q" || o.coeff == "q" || o.coeff == "0") && o.mode == "fast") throw std::invalid_argument("cycles and cocycles over Q need mode='proved' (the default)");
}
// res["cycles"][k] and res["cocycles"][k]: one dict per bar of degree k, in the order of the barcode
template <class Model>
static void add_chains(py::dict& res, Model& X, const Solved& r, const cycles::Request& q, cycles::Expander* E = nullptr) {
    const std::string name = q.co ? "cocycles" : "cycles";
    cycles::CycleSet S;
    { py::gil_scoped_release nogil; S = cycles::compute(X, r.rational ? &r.cert : nullptr, r.p, r.bars, q); if (E) cycles::expand_all(S, *E, r.p); }
    py::list out;
    for (size_t k = 0; k < S.deg.size(); ++k) {
        py::list L;
        for (auto& z : S.deg[k]) {
            const py::ssize_t n = (py::ssize_t)z.terms(), w = S.stride[k];
            py::array_t<int32_t> cells = S.simplicial ? py::array_t<int32_t>({n, w}) : py::array_t<int32_t>(n);
            std::copy(z.cells.begin(), z.cells.end(), cells.mutable_data());
            py::object coef;
            if (z.big.empty()) { py::array_t<int64_t> a(n); std::copy(z.coef.begin(), z.coef.end(), a.mutable_data()); coef = a; }
            else { py::list a; for (auto& c : z.big) a.append(bigint_to_py(c)); coef = a; }
            py::dict d; d["birth"] = z.birth; d["death"] = z.death; d["cells"] = cells; d["coefficients"] = coef;
            L.append(d);
        }
        out.append(L);
    }
    res[name.c_str()] = out;
    py::dict info; info["pairing_prime"] = S.pairing_prime; info["arithmetic"] = S.arithmetic; py::dict secs; secs["pairing"] = S.seconds_pairing; secs[name.c_str()] = S.seconds_cycles; info["seconds"] = secs;
    res[(name + "_info").c_str()] = info;
}
template <class Model>
static void add_cycles(py::dict& res, Model& X, const Solved& r, const SolveOpts& o) {
    if (o.cycles) add_chains(res, X, r, o.cyc);
    if (o.cocycles) add_chains(res, X, r, o.coc);
}

template <class B>
static py::dict solve(const B& be, const SolveOpts& o, Solved* keep = nullptr, const std::function<Barcode(uint64_t)>& pair = nullptr) {
    py::dict res;
    int threads = o.threads > 0 ? o.threads : (int)std::max(1u, std::thread::hardware_concurrency());
    bool qmode = (o.coeff == "Q" || o.coeff == "q" || o.coeff == "0");
    if (qmode) {
        CertifyOptions co; co.threads = threads; co.classify = o.classify; co.mode = o.mode; co.seed = o.seed; co.target_log2 = -o.target;
        const Prepared* prep = prepared_of(be);
        torsion::Cache tcache;
        if (o.classify_by != "auto" && o.classify_by != "sweep" && o.classify_by != "rerun") throw std::invalid_argument("classify_by must be 'auto', 'sweep' or 'rerun'");
        if (prep && o.classify_by != "rerun") {
            co.sweep_policy = o.classify_by == "sweep" ? "sweep" : "auto";
            co.sweep = [&](const Certificate& c, const Barcode& qb, int kmax, double budget, const std::set<uint64_t>& skip, std::vector<BadPrime>& bad, std::string& diag) {
                return torsion::classify(*prep, c, qb, kmax, threads, be.keep_zero_length, bad, tcache, &diag, budget, skip); };
        }
        std::pair<BRun<typename B::Clear>, Certificate> r;
        { py::gil_scoped_release nogil; r = certify(be, co); }
        const Certificate& c = r.second;
        if (keep) { keep->cert = c; keep->bars = r.first.bars; keep->rational = true; }
        res["coefficients"] = "Q";
        res["barcode"] = bars_to_py(r.first.bars);
        py::dict cert;
        cert["mode"] = c.mode;
        cert["proof"] = c.mode != "fast" && c.certified();
        cert["barcode_certified"] = c.certified();
        if (c.mode == "fast") {
            cert["warning"] = "mode='fast': probabilistic, not a proof";
            py::module_::import("warnings").attr("warn")("perseus: mode='fast' gives a probabilistic certificate, not a proof; "
                                                          "the default (mode='proved') proves the barcode and the bad primes");
        }
        if (!c.note.empty()) cert["note"] = c.note;
        if (c.mode == "fast") {
            cert["log2_error_bound"] = std::isinf(c.log2_error) ? py::object(py::none()) : py::object(py::float_(c.log2_error));
            cert["seed"] = c.seed; cert["seed_supplied"] = c.seed_user; cert["lanes"] = c.lanes; cert["retries"] = c.retries;
            py::list mods; for (auto m : c.moduli) mods.append(py::int_(m)); cert["moduli"] = mods;
        }
        if (c.mode == "proved" || c.mode == "unimodular") cert["arithmetic"] = c.arithmetic;
        cert["bad_primes_status"] = c.seed_user && c.barcode_ok ? "conditional on the supplied seed" : !c.candidates_complete() ? "incomplete" : (c.classified ? "complete" : "candidates only");
        cert["complete"] = c.complete();
        py::list vals;
        py::object Fraction = py::module_::import("fractions").attr("Fraction");
        for (auto& v : c.values) {
            py::dict d; d["degree"] = v.k; d["birth"] = v.birth; d["death"] = v.death;
            d["value"] = v.ok ? Fraction(bigint_to_py(v.num), bigint_to_py(v.den)) : py::none();
            vals.append(d);
        }
        cert["nonunit_pivots"] = vals;
        py::list cand; for (auto& kv : c.candidates) cand.append(py::int_(kv.first));
        for (auto& kv : c.big_candidates) cand.append(bigint_to_py(kv.first));
        cert["candidates"] = cand;
        py::dict bad;
        for (auto& b : c.bad) {
            py::dict d; d["first_degree"] = b.k0; d["only_over_Fp"] = bars_to_py(b.only_p); d["only_over_Q"] = bars_to_py(b.only_q);
            d["every_prime_factor_of"] = b.group;
            d["probable_prime"] = b.is_big && !b.group && b.big.bits() > 64;
            bad[b.is_big ? bigint_to_py(b.big) : py::object(py::int_(b.p))] = d;
        }
        cert["bad_primes"] = bad;
        py::list unres; for (auto& u : c.unresolved) unres.append(bigint_to_py(u));
        cert["unresolved_factors"] = unres;
        cert["unreconstructed_pivots"] = c.unreconstructed;
        py::dict secs; secs["Q"] = c.t_q; secs["factoring"] = c.t_recon; secs["classification"] = c.t_classify;
        cert["seconds"] = secs;
        res["certificate"] = cert;
        if (o.torsion) {
            if (!prep) throw std::invalid_argument("torsion=True: explicit complexes only");
            if (!c.barcode_ok || !c.candidates_complete()) throw std::runtime_error("torsion=True: the candidate primes are not completely known");
            torsion::TorsionResult T;
            { py::gil_scoped_release nogil; T = torsion::trajectory(*prep, c, std::min(be.maxdim(), prep->D), threads, tcache, torsion::primes_to_follow(c)); }
            py::dict D;
            for (auto& tr : T.degrees) {
                py::list steps;
                for (auto& st : tr.steps) {
                    py::dict sd; sd["value"] = st.value;
                    py::list inv; for (auto& x : torsion::invariant_factors(T, st)) inv.append(bigint_to_py(x));
                    sd["invariant_factors"] = inv;
                    py::dict prim; for (auto& pe : st.primary) prim[bigint_to_py(T.factors[pe.first].p)] = py::cast(pe.second);
                    sd["primary"] = prim;
                    steps.append(sd);
                }
                D[py::int_(tr.degree)] = steps;
            }
            py::dict tor; tor["degrees"] = D;
            py::list grp; for (auto& F : T.factors) if (F.group) grp.append(bigint_to_py(F.p));
            tor["groups"] = grp; tor["complete"] = T.complete; tor["proof"] = c.mode != "fast" && c.certified(); tor["seconds"] = T.seconds; tor["sweeps"] = T.sweeps;
            if (!T.note.empty()) tor["note"] = T.note;
            res["torsion"] = tor;
        }
    } else {
        uint64_t p = std::stoull(o.coeff);
        if (!is_prime64(p)) throw std::invalid_argument("coeff must be 'Q' or a prime");
        // a run for cycles or cocycles records the pairing as it goes
        Barcode b; { py::gil_scoped_release nogil; b = pair ? pair(p) : run_field(be, p, 0, be.maxdim(), nullptr).bars; }
        res["coefficients"] = py::int_(p);
        res["barcode"] = bars_to_py(b);
        if (keep) { keep->bars = b; keep->rational = false; keep->p = p; }
    }
    if (!o.fp.empty()) {
        py::dict fb;
        for (uint64_t p : o.fp) {
            if (!is_prime64(p)) throw std::invalid_argument("fp entries must be primes");
            Barcode b; { py::gil_scoped_release nogil; b = run_field(be, p, 0, be.maxdim(), nullptr).bars; }
            fb[py::int_(p)] = bars_to_py(b);
        }
        res["fields"] = fb;
    }
    return res;
}


static py::list integral_to_py(const IntegralHomology& H) {
    py::list out;
    for (size_t k = 0; k < H.free.size(); ++k) {
        py::dict d; d["degree"] = k; d["free"] = H.free[k];
        py::list t; for (auto& x : H.torsion[k]) t.append(bigint_to_py(x));
        d["torsion"] = t; out.append(d);
    }
    return out;
}

// a filtered based chain complex over Z (cells, simplicial sets, nerves): exact validation (including
// d o d = 0 over Z), the algebraic Morse reduction of unit pairs with equal births, the certified
// reduction, and on request the integral outputs
static py::dict solve_chain(FilteredComplex C, int maxdim, bool zero_length, const std::string& direction, bool reduce,
                            bool integral, py::object image, const SolveOpts& o) {
    std::string err = validate_chain_complex(C); if (!err.empty()) throw std::invalid_argument(err);
    int md_ = maxdim < 0 ? std::max(0, C.max_dim()) : maxdim;
    // Cycles live on the complex as given, and need the pivots and the pairing of ITS boundary matrix: cancelling
    // unit pairs changes the pivot values (not the barcode), so the certificate is then computed without it.
    if (o.any_cycles()) {
        Prepared P0(C);
        ExplicitBackend be(P0, md_, direction == "cohomology" ? 0 : direction == "homology" ? 1 : direction == "forward" ? 2 : auto_direction(P0, std::min(md_, std::max(P0.D, 0))));
        be.keep_zero_length = zero_length;
        cycles::ExplicitModel X(P0, md_); std::function<Barcode(uint64_t)> pair; if (!zero_length) pair = [&](uint64_t p) { return X.pair(p); };
        Solved sol; py::dict res = solve(be, o, &sol, pair); add_cycles(res, X, sol, o);
        if (integral || !image.is_none()) {
            SolveOpts o2 = o; o2.cycles = o2.cocycles = o2.torsion = false;
            res["integral"] = solve_chain(std::move(C), maxdim, zero_length, direction, reduce, integral, image, o2)["integral"];
        }
        return res;
    }
    ReducedComplex R;
    if (reduce) { py::gil_scoped_release nogil; R = algebraic_morse(C); }
    else { R.C = C; for (size_t i = 0; i < C.size(); ++i) R.orig.push_back((int32_t)i); }
    Prepared P(R.C);
    int dir = direction == "cohomology" ? 0 : direction == "homology" ? 1 : direction == "forward" ? 2 : auto_direction(P, std::min(md_, std::max(P.D, 0)));
    ReducedBackend be(R, P, md_, dir); be.keep_zero_length = zero_length;
    py::dict res = solve(be, o);
    py::dict red; red["cells"] = C.size(); red["after"] = R.C.size(); red["pairs"] = R.pairs; red["skipped_overflow"] = R.skipped_overflow;
    res["reduction"] = red;
    if (integral || !image.is_none()) {
        py::dict I;
        if (integral) {
            IntegralHomology H; { py::gil_scoped_release nogil; H = integral_homology(R.C, md_); }
            I["homology"] = integral_to_py(H);
            bool qmode = (o.coeff == "Q" || o.coeff == "q" || o.coeff == "0");
            if (qmode && res.contains("certificate")) {
                py::dict fb;
                for (auto item : res["certificate"]["bad_primes"].cast<py::dict>()) {
                    if (!py::isinstance<py::int_>(item.first)) continue;
                    py::int_ pi = item.first.cast<py::int_>();
                    if (pi.attr("bit_length")().cast<int>() > 63) continue;
                    uint64_t p = pi.cast<uint64_t>();
                    if (!is_prime64(p)) continue;
                    Barcode b; { py::gil_scoped_release nogil; b = run_field(be, p, 0, be.maxdim(), nullptr).bars; }
                    fb[py::int_(p)] = bars_to_py(b);
                }
                I["bad_prime_barcodes"] = fb;
            }
        }
        if (!image.is_none()) {
            auto st = image.cast<std::pair<double, double>>();
            IntegralHomology H; { py::gil_scoped_release nogil; H = integral_image(R.C, st.first, st.second, md_); }
            py::dict d; d["s"] = st.first; d["t"] = st.second; d["groups"] = integral_to_py(H);
            I["image"] = d;
        }
        res["integral"] = I;
    }
    return res;
}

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

// faces of a simplicial set from Python: an int y, or (y, [k1, k2, ...]) meaning s_{k1} s_{k2} ... y
static SSimp face_from_py(py::handle f) {
    if (py::isinstance<py::int_>(f)) return make_degenerate(f.cast<int32_t>(), {});
    auto t = f.cast<py::tuple>();
    if (t.size() != 2) throw std::invalid_argument("a face is y or (y, [k1, k2, ...])");
    return make_degenerate(t[0].cast<int32_t>(), t[1].cast<std::vector<int>>());
}
static SimplicialSet sset_from_py(py::list simplices) {
    SimplicialSet S;
    for (auto item : simplices) {
        auto t = item.cast<py::tuple>();
        if (t.size() < 2) throw std::invalid_argument("a simplex is (dim, birth, faces)");
        int d = t[0].cast<int>(); double b = t[1].cast<double>();
        std::vector<SSimp> f;
        if (t.size() > 2) for (auto x : t[2].cast<py::list>()) {
            SSimp y = face_from_py(x);
            if (y.nd < 0 || (size_t)y.nd >= S.size()) throw std::invalid_argument("a face must be an earlier simplex");
            f.push_back(y);
        }
        S.add(d, b, f);
    }
    std::string e = S.validate(); if (!e.empty()) throw std::invalid_argument("invalid simplicial set: " + e);
    return S;
}
static py::dict sset_to_py(const SimplicialSet& S) {
    py::list out;
    for (size_t x = 0; x < S.size(); ++x) {
        py::list f;
        for (auto& y : S.faces[x]) { if (y.J.empty()) f.append(y.nd); else f.append(py::make_tuple(y.nd, y.J)); }
        out.append(py::make_tuple(S.dim[x], S.birth[x], f));
    }
    py::dict d; d["simplices"] = out; return d;
}

// ---- Laurent coefficients ----
static laurent::LPoly lpoly_from_py(py::handle h) {
    if (py::isinstance<py::str>(h)) return laurent::parse_lpoly(h.cast<std::string>());
    if (py::isinstance<py::int_>(h)) return laurent::parse_lpoly(py::str(h).cast<std::string>());
    if (py::isinstance<py::dict>(h)) {
        laurent::LPoly r;
        for (auto kv : h.cast<py::dict>()) {
            int e = kv.first.cast<int>(); laurent::LPoly m = lpoly_from_py(kv.second);
            m.v += e; r = laurent::ladd(r, m);
        }
        return r;
    }
    throw std::invalid_argument("a Laurent coefficient is an int, a string such as '1 - t^-1', or a dict {exponent: coefficient}");
}
static py::list lbars_to_py(const laurent::LBarcode& B) {
    py::list out;
    for (auto& v : B) {
        py::array_t<double> a({(py::ssize_t)v.size(), (py::ssize_t)2});
        auto m = a.mutable_unchecked<2>();
        for (size_t i = 0; i < v.size(); ++i) { m(i, 0) = v[i].first; m(i, 1) = v[i].second; }
        out.append(a);
    }
    return out;
}
static py::list lhom_to_py(const laurent::LHomology& H) {
    py::list out;
    for (size_t k = 0; k < H.free.size(); ++k) {
        py::dict d; d["degree"] = k; d["free"] = H.free[k];
        py::list t; for (auto& f : H.torsion[k]) t.append(laurent::to_string(f));
        d["torsion"] = t; out.append(d);
    }
    return out;
}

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
    // "auto": the engine decides during its first run
    if (!lists && collapse != "auto") collapse_implicit_input(R, maxdim, collapse == "full" || o.cocycles ? "off" : collapse);
    RipsBackend be(R, maxdim); if (collapse == "auto" && !o.cocycles) be.collapse_on_demand();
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

#define CYCLE_ARGS py::arg("cycles") = false, py::arg("cocycles") = false, py::arg("cycle_min_length") = 0.0
#define CYCLE_DOC "\ncycles=True adds r['cycles'][k]: a representative cycle for every bar of degree k, in the order of the barcode (only\n" \
    "bars of length >= cycle_min_length), as {'birth', 'death', 'cells', 'coefficients'}. Over Q the coefficients are coprime\n" \
    "integers, and for every prime p not in the certificate's 'candidates' the cycles mod p represent the F_p bars.\n" \
    "cocycles=True adds r['cocycles'][k] in the same format: a cochain that is a cocycle before the death of its bar and vanishes\n" \
    "before the birth. Both also take a list of degrees, such as cocycles=[1]."
#define TORSION_ARGS py::arg("torsion") = false, py::arg("classify_by") = "auto"
#define COMMON_ARGS py::arg("coeff") = "Q", py::arg("classify") = true, py::arg("threads") = 0, \
    py::arg("fp") = std::vector<uint64_t>(), py::arg("mode") = "proved", py::arg("seed") = py::none(), py::arg("target") = 64.0

PYBIND11_MODULE(_perseus, m) {
    m.doc() = "Perseus 6: persistent homology over Q with certified bad primes, or over any F_p.";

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

    m.def("cells", [](std::vector<std::tuple<int, double, std::vector<std::pair<int32_t, int64_t>>>> cells, int maxdim, bool zero_length,
                      std::string direction, bool reduce, bool integral, py::object image, py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target,
                      bool torsion, std::string classify_by, py::object cycles, py::object cocycles, double cycle_min_length) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target); o.torsion = torsion; o.classify_by = classify_by; set_cycles(o, cycles, cocycles, cycle_min_length);
        FilteredComplex C;
        for (auto& t : cells) {
            for (auto& fc : std::get<2>(t)) if (fc.first < 0 || (size_t)fc.first >= C.size()) throw std::invalid_argument("cells: a face must be an earlier cell");
            C.add_cell(std::get<0>(t), std::get<1>(t), std::get<2>(t));
        }
        return solve_chain(std::move(C), maxdim, zero_length, direction, reduce, integral, image, o);
    }, py::arg("cells"), py::arg("maxdim") = -1, py::arg("zero_length") = false, py::arg("direction") = "auto",
       py::arg("reduce") = true, py::arg("integral") = false, py::arg("image") = py::none(), COMMON_ARGS, TORSION_ARGS, CYCLE_ARGS,
       "Filtered based chain complex over Z: list of (dim, birth, [(face index, integer coefficient), ...]).\n"
       "d o d = 0 is checked exactly; unit pairs with equal births are cancelled first (reduce=False to skip).\n"
       "integral=True adds the integral homology of the whole complex and the F_p barcode of each bad prime;\n"
       "image=(s, t) adds the image of H_*(K_s; Z) -> H_*(K_t; Z).\n"
       "torsion=True adds the torsion of H_q(K_t; Z) at every t where it changes (invariant factors and p-primary\n"
       "exponents); classify_by='sweep' | 'rerun' | 'auto' chooses how candidate primes are classified." CYCLE_DOC "\n'cells' lists indices into the input.");

    m.def("simplicial_set", [](py::list simplices, int maxdim, bool zero_length, bool reduce, bool integral, py::object image,
                               py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target,
                               bool torsion, std::string classify_by, py::object cycles, py::object cocycles, double cycle_min_length) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target); o.torsion = torsion; o.classify_by = classify_by; set_cycles(o, cycles, cocycles, cycle_min_length);
        SimplicialSet S = sset_from_py(simplices);
        return solve_chain(S.chains(), maxdim, zero_length, "auto", reduce, integral, image, o);
    }, py::arg("simplices"), py::arg("maxdim") = -1, py::arg("zero_length") = false, py::arg("reduce") = true,
       py::arg("integral") = false, py::arg("image") = py::none(), COMMON_ARGS, TORSION_ARGS, CYCLE_ARGS,
       "Finite filtered simplicial set: list of nondegenerate simplices (dim, birth, [d_0 x, ..., d_n x]); a face\n"
       "is an earlier simplex y or (y, [k1, ..., km]) for s_{k1} ... s_{km} y. Normalised chains." CYCLE_DOC "\n'cells' lists indices into the input.");

    m.def("nerve", [](std::vector<int> src, std::vector<int> tgt, std::vector<int> identities, py::object composition,
                      std::vector<double> weights, int maxdim, bool reduce, bool integral, py::object image, bool return_sset,
                      py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target);
        if (src.size() != tgt.size()) throw std::invalid_argument("src and tgt must have the same length");
        int M = (int)src.size();
        Category Cat; Cat.objects = (int)identities.size(); Cat.src = src; Cat.tgt = tgt; Cat.identity = identities; Cat.weight = weights;
        if (!weights.empty() && (int)weights.size() != M) throw std::invalid_argument("one weight per morphism");
        std::vector<std::vector<int>> table(M, std::vector<int>(M, -1));
        if (py::isinstance<py::dict>(composition)) {
            for (auto kv : composition.cast<py::dict>()) { auto gf = kv.first.cast<std::pair<int, int>>(); table.at(gf.first).at(gf.second) = kv.second.cast<int>(); }
        } else {
            auto t = composition.cast<std::vector<std::vector<int>>>();
            if ((int)t.size() != M) throw std::invalid_argument("composition must be M x M");
            for (int g = 0; g < M; ++g) { if ((int)t[g].size() != M) throw std::invalid_argument("composition must be M x M"); table[g] = t[g]; }
        }
        for (int o2 = 0; o2 < Cat.objects; ++o2) {
            int e = identities[o2]; if (e < 0 || e >= M || src[e] != o2 || tgt[e] != o2) throw std::invalid_argument("bad identity");
            for (int f = 0; f < M; ++f) { if (tgt[f] == o2) table[e][f] = f; if (src[f] == o2) table[f][e] = f; }
        }
        for (int g = 0; g < M; ++g) for (int f = 0; f < M; ++f) if (tgt[f] == src[g]) {
            int h = table[g][f];
            if (h < 0 || h >= M || src[h] != src[f] || tgt[h] != tgt[g]) throw std::invalid_argument("composition (" + std::to_string(g) + ", " + std::to_string(f) + ") missing or with the wrong ends");
        }
        for (int h = 0; h < M; ++h) for (int g = 0; g < M; ++g) for (int f = 0; f < M; ++f)
            if (tgt[f] == src[g] && tgt[g] == src[h] && table[h][table[g][f]] != table[table[h][g]][f]) throw std::invalid_argument("composition is not associative");
        Cat.compose = [table](int g, int f) { return table[g][f]; };
        SimplicialSet S = nerve(Cat, maxdim + 1);
        py::dict res = solve_chain(S.chains(), maxdim, false, "auto", reduce, integral, image, o);
        if (return_sset) res["simplicial_set"] = sset_to_py(S)["simplices"];
        return res;
    }, py::arg("src"), py::arg("tgt"), py::arg("identities"), py::arg("composition"), py::arg("weights") = std::vector<double>(),
       py::arg("maxdim") = 2, py::arg("reduce") = true, py::arg("integral") = false, py::arg("image") = py::none(),
       py::arg("return_sset") = false, COMMON_ARGS,
       "Nerve of a finite category, truncated above maxdim + 1. Morphism m: src[m] -> tgt[m]; identities[o] is the\n"
       "identity of object o; composition[g][f] (or a dict {(g, f): g o f}) is g o f when tgt[f] == src[g].\n"
       "A chain (f_1, ..., f_n) is born at the largest weight of a composite f_j o ... o f_i of consecutive morphisms.");

    m.def("bar_construction", [](std::vector<std::vector<int>> mult, int identity, int maxdim, bool reduce, bool integral,
                                 py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target);
        int n = (int)mult.size();
        for (auto& r : mult) { if ((int)r.size() != n) throw std::invalid_argument("mult must be square"); for (int x : r) if (x < 0 || x >= n) throw std::invalid_argument("mult entry out of range"); }
        for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) for (int c = 0; c < n; ++c) if (mult[mult[a][b]][c] != mult[a][mult[b][c]]) throw std::invalid_argument("mult is not associative");
        for (int a = 0; a < n; ++a) if (mult[identity][a] != a || mult[a][identity] != a) throw std::invalid_argument("not an identity");
        SimplicialSet S = bar_construction(mult, identity, maxdim + 1);
        return solve_chain(S.chains(), maxdim, false, "auto", reduce, integral, py::none(), o);
    }, py::arg("mult"), py::arg("identity") = 0, py::arg("maxdim") = 3, py::arg("reduce") = true, py::arg("integral") = true, COMMON_ARGS,
       "B M for a finite monoid M (mult[a][b] = a * b), truncated above maxdim + 1; for a group this is BG, so with\n"
       "integral=True the result carries H_k(G; Z) for k <= maxdim. It has (|M| - 1)^n simplices in degree n; for a\n"
       "solvable group, pc_group is exponentially cheaper in the degree.");

    m.def("laurent", [](py::list cells, int maxdim, bool classify, bool homology) {
        laurent::LaurentComplex X;
        for (auto item : cells) {
            auto t = item.cast<py::tuple>();
            if (t.size() < 2) throw std::invalid_argument("a cell is (dim, birth, [(face, coefficient), ...])");
            std::vector<std::pair<int32_t, laurent::LPoly>> f;
            if (t.size() > 2) for (auto x : t[2].cast<py::list>()) {
                auto fc = x.cast<py::tuple>();
                if (fc.size() != 2) throw std::invalid_argument("a face is (index, coefficient)");
                int32_t y = fc[0].cast<int32_t>();
                if (y < 0 || (size_t)y >= X.size()) throw std::invalid_argument("a face must be an earlier cell");
                f.push_back({y, lpoly_from_py(fc[1])});
            }
            X.add_cell(t[0].cast<int>(), t[1].cast<double>(), f);
        }
        std::string e = X.validate(); if (!e.empty()) throw std::invalid_argument(e);
        int md = maxdim < 0 ? std::max(0, X.max_dim()) : maxdim;
        laurent::LaurentResult L; { py::gil_scoped_release nogil; L = laurent::laurent_persistence(X, md, classify, homology); }
        py::dict res;
        res["coefficients"] = "Z[t, t^-1]"; res["barcode_over"] = "Q(t)";
        res["barcode"] = lbars_to_py(L.bars);
        if (classify) {
            py::list bi;
            for (auto& b : L.bad_irreducibles) {
                py::dict d; d["polynomial"] = laurent::to_string(b.g);
                py::list c; for (auto& x : b.g) c.append(bigint_to_py(x)); d["coefficients"] = c;
                d["irreducible"] = b.irreducible; d["every_irreducible_factor_of"] = !b.irreducible;
                d["barcode"] = lbars_to_py(b.bars); bi.append(d);
            }
            res["bad_irreducibles"] = bi;
            py::dict bp; for (auto& kv : L.bad_primes) bp[py::int_(kv.first)] = lbars_to_py(kv.second);
            res["bad_primes"] = bp;
            py::dict cand; cand["polynomials"] = L.candidate_polys; cand["primes"] = L.candidate_primes; res["candidates"] = cand;
            res["unresolved"] = L.unresolved; res["complete"] = L.complete;
        }
        if (homology) {
            res["homology_over"] = "Q[t, t^-1]";
            res["homology"] = lhom_to_py(L.homology);
            if (classify) {
                py::dict hb; for (auto& kv : L.homology_bad_primes) hb[py::int_(kv.first)] = lhom_to_py(kv.second);
                res["homology_bad_primes"] = hb; res["homology_candidate_primes"] = L.homology_candidate_primes;
            }
        }
        return res;
    }, py::arg("cells"), py::arg("maxdim") = -1, py::arg("classify") = true, py::arg("homology") = true,
       "Filtered based chain complex over Z[t, t^-1]: list of (dim, birth, [(face index, coefficient), ...]), a\n"
       "coefficient being an int, a string such as '1 - t^-1' or a dict {exponent: coefficient}. Returns the barcode\n"
       "over Q(t), the bad irreducibles f (the barcode over Q[t]/(f) differs) and bad primes p (over F_p(t)), the\n"
       "homology of the whole complex over Q[t, t^-1] (free rank and invariant factors) and the primes p where the\n"
       "homology over F_p[t, t^-1] is not the reduction mod p. The Z[t, t^-1]-module itself is not computed.");

    m.def("magnitude", [](std::vector<std::pair<int, int>> edges, int n, bool directed, int lmax, int threads, std::vector<std::pair<int, int>> pairs) {
        for (auto& e : edges) n = std::max(n, std::max(e.first, e.second) + 1);
        MagGraph G(n, edges, directed);
        MagResult R; { py::gil_scoped_release nogil; R = magnitude_homology(G, lmax, threads > 0 ? threads : (int)std::max(1u, std::thread::hardware_concurrency()), pairs); }
        py::dict res, tab;
        for (int l = 0; l <= lmax; ++l) for (int k = 0; k <= l; ++k) {
            const MagEntry& e = R.table[l][k];
            if (!e.generators) continue;
            py::dict d; d["free"] = e.free;
            py::dict t; for (auto& kv : e.torsion) t[py::int_(py::str(kv.first))] = kv.second;
            d["torsion"] = t; d["generators"] = e.generators; d["after_reduction"] = e.residual;
            tab[py::make_tuple(k, l)] = d;
        }
        res["table"] = tab; res["seconds"] = R.seconds; res["pairs"] = R.pairs; res["vertices"] = n; res["directed"] = directed;
        return res;
    }, py::arg("edges"), py::arg("n") = 0, py::arg("directed") = false, py::arg("lmax") = 4, py::arg("threads") = 0,
       py::arg("pairs") = std::vector<std::pair<int, int>>(),
       "Magnitude homology MH_{k,l} over Z of a graph (Hepworth-Willerton), split by (s, t) pairs and lengths:\n"
       "table[(k, l)] = {'free': rank, 'torsion': {order: multiplicity}, 'generators': ..., 'after_reduction': ...}.");

    m.def("pc_group", [](std::vector<std::vector<int>> mult, std::vector<int> pcgs, std::vector<int> relative_orders, int identity,
                         int maxdim, bool homology, int ring, bool all_products, py::object alternatives, bool keep_pcgs) {
        pcg::PcGroup G(mult, pcgs, relative_orders, identity);
        auto to_alts = [](py::object o) { pcg::PcgsList L; if (o.is_none()) return L; for (auto a : o.cast<py::list>()) { auto t = a.cast<py::sequence>(); L.push_back({t[0].cast<std::vector<int>>(), t[1].cast<std::vector<int>>()}); } return L; };
        pcg::PcgsList alts = to_alts(alternatives);
        pcg::PcResult R; { py::gil_scoped_release nogil; R = pcg::pc_group_compute(G, maxdim, homology, ring, all_products, !keep_pcgs, alts); }
        py::dict res;
        res["order"] = G.n; res["relative_orders"] = G.rel; res["chains"] = R.chains; res["states"] = R.states; res["seconds"] = R.seconds;
        auto used = [](const pcg::PcUsed& u) { py::dict d; d["choice"] = u.choice; d["pcgs"] = u.pcgs; d["relative_orders"] = u.rel; return d; };
        if (R.has_homology) res["pcgs_homology"] = used(R.used_homology);
        if (R.has_ring) res["pcgs_ring"] = used(R.used_ring);
        if (R.has_homology) {
            py::list H;
            for (int d = 0; d <= maxdim; ++d) { py::dict h; h["degree"] = d; h["free"] = R.H.free[d]; h["torsion"] = R.H.torsion[d]; H.append(h); }
            res["homology"] = H;
        }
        if (R.has_ring) {
            py::dict c; c["p"] = R.R.p; c["dims"] = R.R.dims;
            std::vector<size_t> g(R.R.indecomposables); c["generators_by_degree"] = g;
            py::list gens; for (auto& x : R.R.generators) gens.append(py::make_tuple(x.first, x.second)); c["generators"] = gens;
            py::dict prods; for (auto& kv : R.R.products) prods[py::make_tuple(std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first), std::get<3>(kv.first))] = kv.second;
            c["products"] = prods; c["products_of"] = R.R.all_products ? "all basis classes" : "generators";
            py::list basis; for (auto& deg : R.R.basis) { py::list l; for (auto& v : deg) { py::list cv; for (auto& kv : v) cv.append(py::make_tuple(kv.first, kv.second)); l.append(cv); } basis.append(l); }
            c["basis"] = basis;
            res["cohomology"] = c;
        }
        return res;
    }, py::arg("mult"), py::arg("pcgs"), py::arg("relative_orders") = std::vector<int>(), py::arg("identity") = 0,
       py::arg("maxdim") = 4, py::arg("homology") = true, py::arg("ring") = 0, py::arg("all_products") = false,
       py::arg("alternatives") = py::none(), py::arg("keep_pcgs") = false,
       "Homology and mod-p cohomology of a finite solvable group, from its multiplication table (mult[a][b] = a * b)\n"
       "and a polycyclic generating sequence: element ids f_1, ..., f_k with relative orders r_i (inferred when\n"
       "omitted). Uses the Anick resolution of the collection rewriting system, never the bar construction.\n"
       "homology: H_n(G; Z) for n <= maxdim, as {'degree', 'free', 'torsion': invariant factors}.\n"
       "ring=p: the mod-p cohomology ring through degree maxdim: dims, minimal generators by degree, a choice of\n"
       "generators (degree, basis index), and products {(a, i, b, j): coordinates in the basis of H^{a+b}}: by default\n"
       "for (a, i) a generator and every class (b, j); with all_products=True for every pair of basis classes, a <= b;\n"
       "these are cup products (computed by Yoneda composition, checked against Alexander-Whitney); basis: the\n"
       "cocycles on the Anick chains, basis[n][i].\n"
       "tools/export_pcgroup.g writes these inputs from GAP; perseus.read_pcgroup(path) reads them.");

    m.def("pc_series", [](py::list groups, std::vector<std::vector<int>> maps, int maxdim, int p, bool keep_pcgs) {
        auto to_alts = [](py::object o) { pcg::PcgsList L; if (o.is_none()) return L; for (auto a : o.cast<py::list>()) { auto t = a.cast<py::sequence>(); L.push_back({t[0].cast<std::vector<int>>(), t[1].cast<std::vector<int>>()}); } return L; };
        std::vector<pcg::PcGroup> G; std::vector<pcg::PcgsList> alts;
        for (auto item : groups) {
            py::dict d = item.cast<py::dict>();
            G.emplace_back(d["mult"].cast<std::vector<std::vector<int>>>(), d["pcgs"].cast<std::vector<int>>(),
                           d.contains("relative_orders") ? d["relative_orders"].cast<std::vector<int>>() : std::vector<int>{}, d.contains("identity") ? d["identity"].cast<int>() : 0);
            alts.push_back(d.contains("alternatives") ? to_alts(d["alternatives"]) : pcg::PcgsList{});
        }
        pcg::PcSeriesResult R; { py::gil_scoped_release nogil; R = pcg::pc_series(G, maps, maxdim, p, !keep_pcgs, alts); }
        py::dict res; res["p"] = R.p; res["dims"] = R.dims; res["seconds"] = R.seconds;
        py::list degs;
        for (int n = 0; n <= maxdim; ++n) {
            py::dict d; d["degree"] = n; d["rank"] = R.rank[n];
            py::list bars; for (auto& b : R.barcode[n]) bars.append(py::make_tuple(b.birth, b.death, b.mult)); d["barcode"] = bars;
            py::list ms; for (auto& M : R.maps) ms.append(M[n]); d["maps"] = ms;
            degs.append(d);
        }
        res["degrees"] = degs;
        return res;
    }, py::arg("groups"), py::arg("maps"), py::arg("maxdim") = 4, py::arg("p") = 2, py::arg("keep_pcgs") = false,
       "Maps on mod-p homology induced by a chain of homomorphisms G_1 -> G_2 -> ... -> G_m of finite solvable groups,\n"
       "and their persistence (Ellis and King, Persistent homology of groups, J. Group Theory 2011). groups: dicts\n"
       "{'mult', 'pcgs', 'relative_orders', 'identity'} as in pc_group; maps[i]: the image in G_{i+2} of each element of\n"
       "G_{i+1} (a homomorphism, checked). Returns dims[g][n] = dim H_n(G_g; F_p) and, for each degree n = 0..maxdim,\n"
       "'rank'[i][j] = rank of H_n(G_i) -> H_n(G_j) for i <= j (the persistence matrix), 'barcode': (i, j, k) = k\n"
       "classes born in G_i and alive through G_j, and 'maps'[i]: the matrix of H_n(G_i) -> H_n(G_{i+1}) (rows: target)\n"
       "in the homology bases dual to pc_group's cohomology bases (its transpose is the map on cohomology).\n"
       "tools/export_pcseries.g writes quotient and subgroup series; perseus.read_pcseries(path) reads them.");

    m.def("finite_group", [](long long order, py::list primes, int maxdim, bool homology, int ring, bool all_products, bool keep_pcgs) {
        auto to_alts = [](py::object o) { pcg::PcgsList L; if (o.is_none()) return L; for (auto a : o.cast<py::list>()) { auto t = a.cast<py::sequence>(); L.push_back({t[0].cast<std::vector<int>>(), t[1].cast<std::vector<int>>()}); } return L; };
        pcg::SylowData Dt; Dt.order = order;
        for (auto item : primes) {
            py::dict d = item.cast<py::dict>(); pcg::SylowPrime S;
            S.p = d["p"].cast<int>(); S.mult = d["mult"].cast<std::vector<std::vector<int>>>(); S.pcgs = d["pcgs"].cast<std::vector<int>>();
            S.rel = d["relative_orders"].cast<std::vector<int>>(); S.identity = d["identity"].cast<int>();
            if (d.contains("alternatives")) S.alternatives = to_alts(d["alternatives"]);
            for (auto c : d["cosets"].cast<py::list>()) {
                py::dict cd = c.cast<py::dict>(); pcg::SylowCoset C;
                C.elements = cd["elements"].cast<std::vector<int>>(); C.pcgs = cd["pcgs"].cast<std::vector<int>>(); C.images = cd["images"].cast<std::vector<int>>();
                if (cd.contains("alternatives")) C.alternatives = cd["alternatives"].cast<std::vector<std::vector<int>>>();
                S.cosets.push_back(C);
            }
            Dt.primes.push_back(S);
        }
        pcg::SylowResult R; { py::gil_scoped_release nogil; R = pcg::sylow_compute(Dt, maxdim, homology, ring, all_products, !keep_pcgs); }
        py::dict res;
        res["order"] = R.order; res["primes"] = R.primes; res["complete"] = R.complete; res["seconds"] = R.seconds;
        if (R.has_homology) {
            py::list H;
            for (int d = 0; d <= maxdim; ++d) { py::dict h; h["degree"] = d; h["free"] = R.H.free[d]; h["torsion"] = R.H.torsion[d]; H.append(h); }
            res["homology"] = H;
        }
        if (R.has_ring) {
            py::dict c; c["p"] = R.R.p; c["dims"] = R.R.dims; c["generators_by_degree"] = R.R.indecomposables; c["sylow_dims"] = R.R.sylow_dims;
            py::list gens; for (auto& g : R.R.generators) gens.append(py::make_tuple(g.first, g.second)); c["generators"] = gens;
            c["products_of"] = R.R.all_products ? "all basis classes" : "generators";
            c["basis"] = R.R.basis;
            py::dict prods; for (auto& kv : R.R.products) prods[py::make_tuple(std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first), std::get<3>(kv.first))] = kv.second;
            c["products"] = prods;
            res["cohomology"] = c;
        }
        return res;
    }, py::arg("order"), py::arg("primes"), py::arg("maxdim") = 4, py::arg("homology") = true, py::arg("ring") = 0, py::arg("all_products") = false, py::arg("keep_pcgs") = false,
       "Homology and mod-p cohomology of any finite group G from its Sylow subgroups (stable elements; G itself is\n"
       "never needed, so it need not be solvable). primes: for each prime p, {'p', 'mult', 'pcgs', 'relative_orders',\n"
       "'identity', 'cosets'}: a Sylow p-subgroup P as in pc_group, and for each double coset P g P with g outside P,\n"
       "{'elements', 'pcgs', 'images'}: the subgroup Q = P meet g P g^-1 (ids of P's elements), a pcgs of Q, and the images\n"
       "g^-1 y g of its elements. tools/export_sylow.g writes these; perseus.read_sylow(path) reads them.\n"
       "homology: H_n(G; Z) for n <= maxdim ('complete' is False when some prime dividing |G| is missing: then only\n"
       "those p-parts). ring=p: dims of H^n(G; F_p), minimal generators by degree, 'generators' as (degree, basis\n"
       "index), 'basis'[n]: classes of H^n(G; F_p) as stable vectors in the basis of H^n(P; F_p) ('sylow_dims'), and\n"
       "products {(a, i, b, j): coordinates of basis[a][i] . basis[b][j] in basis[a + b]}: for (a, i) a generator and\n"
       "every class (b, j), or with all_products=True for every pair of basis classes, a <= b.");

    m.def("simplices", [](std::vector<std::pair<std::vector<int>, double>> simp, int maxdim, py::object coeff, bool classify, int threads,
                          std::vector<uint64_t> fp, std::string mode, py::object seed, double target, bool torsion, std::string classify_by, py::object cycles, py::object cocycles, double cycle_min_length) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target); o.torsion = torsion; o.classify_by = classify_by; set_cycles(o, cycles, cocycles, cycle_min_length);
        SimplicialBuilder B; for (auto& s : simp) B.add(s.first, s.second);
        FilteredComplex C = B.build();
        Prepared P(C); int md_ = maxdim < 0 ? P.D : maxdim; ExplicitBackend be(P, md_, auto_direction(P, md_));
        if (!o.any_cycles()) return solve(be, o);
        std::vector<int32_t> lab; for (auto& s : simp) lab.insert(lab.end(), s.first.begin(), s.first.end());
        std::sort(lab.begin(), lab.end()); lab.erase(std::unique(lab.begin(), lab.end()), lab.end());   // the order of the 0-cells
        cycles::ExplicitModel X(P, md_); X.name_by_vertices(lab);
        Solved sol; py::dict res = solve(be, o, &sol, [&](uint64_t p) { return X.pair(p); }); add_cycles(res, X, sol, o);
        return res;
    }, py::arg("simplices"), py::arg("maxdim") = -1, COMMON_ARGS, TORSION_ARGS, CYCLE_ARGS,
       "Simplicial complex from (vertices, birth) pairs; faces get the minimum birth of their cofaces.\n"
       "torsion=True adds the torsion of H_q(K_t; Z) at every t where it changes, e.g. along a Linial-Meshulam\n"
       "process: invariant factors and p-primary exponents." CYCLE_DOC "\n'cells' is an (m, k + 1) array of vertices.");

    m.def("cubical", [](py::array_t<double, py::array::forcecast> top_in, std::vector<bool> periodic, int maxdim, std::string engine,
                        py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target) {
        SolveOpts o = make_opts(coeff, classify, threads, fp, mode, seed, target);
        CubicalGrid g;
        const py::ssize_t nd = top_in.ndim();
        if (periodic.empty()) periodic.assign(nd, false);
        if ((py::ssize_t)periodic.size() != nd) throw std::invalid_argument("periodic must have one flag per axis");
        // The engines read axis 0 fastest (Fortran order). A C-ordered array is read as is, with its axes
        // reversed: that is the transposed grid, an isomorphic cubical complex, so the barcode is the same
        // (only ties among equal values are broken in another order, which no positive-length bar sees and
        // zero-length bars are counted per value). This avoids a transposing copy.
        bool fortran = top_in.flags() & py::array::f_style;
        py::array_t<double> top = fortran ? py::array_t<double>(top_in)
                                          : py::array_t<double>(py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(top_in));
        for (py::ssize_t i = 0; i < nd; ++i) {
            py::ssize_t a = fortran ? i : nd - 1 - i;
            g.ext.push_back(top.shape(a)); g.periodic.push_back(periodic[a]);
        }
        bool planar = engine == "planar" || ((engine == "auto" || engine == "implicit") && CubicalPlanar::supports(g));
        if (planar && CubicalPlanar::supports(g)) g.view = top.data();   // no copy: the planar engine reads the array in place
        else g.top.assign(top.data(), top.data() + top.size());
        if (engine == "explicit")                             // NaN = absent cube (the implicit engines test isfinite)
            for (auto& x : g.top) if (std::isnan(x)) x = std::numeric_limits<double>::infinity();
        if (engine == "explicit") {
            FilteredComplex C = cubical_from_grid(g);
            Prepared P(C); int md_ = maxdim < 0 ? P.D : maxdim; ExplicitBackend be(P, md_, auto_direction(P, md_));
            return solve(be, o);
        }
        if (engine != "auto" && engine != "implicit" && engine != "planar" && engine != "morse" && engine != "classic")
            throw std::invalid_argument("engine must be 'auto', 'planar', 'morse', 'classic' or 'explicit'");
        CubicalBackend be(g, maxdim, engine, false, o.threads);
        return solve(be, o);
    }, py::arg("top"), py::arg("periodic") = std::vector<bool>(), py::arg("maxdim") = -1, py::arg("engine") = "auto", COMMON_ARGS,
       "Cubical complex from an n-d array of top-cell values (NaN or inf = absent); optional periodic axes.");
}
