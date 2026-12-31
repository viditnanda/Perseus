// Shared by the source files of the Python module: options, conversions, and 'solve', which runs an engine and packs its answer.
// The module is one source file per family of engines, because each engine is compiled for some fifteen coefficient types: in a
// single file that takes 4.8 GB of memory to compile, now 2.2 GB. A new engine that is not small should get a file of its own.
#pragma once
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include "perseus/io.hpp"
#include "perseus/explicit_engine.hpp"
#include "perseus/certify.hpp"
#include "perseus/torsion.hpp"
#include "perseus/cycles.hpp"
#include "perseus/cech_cycles.hpp"
#include <thread>
#include <cmath>

namespace py = pybind11;
using namespace perseus;

inline py::list bars_to_py(const Barcode& bc) {
    py::list out;
    for (auto& v : bc) {
        py::array_t<double> a({(py::ssize_t)v.size(), (py::ssize_t)2});
        auto m = a.mutable_unchecked<2>();
        for (size_t i = 0; i < v.size(); ++i) { m(i, 0) = v[i].birth; m(i, 1) = v[i].death; }
        out.append(a);
    }
    return out;
}
inline py::object bigint_to_py(const BigInt& x) { return py::int_(py::str(x.str())); }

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
inline void validate_classification(const SolveOpts& o) {
    if (o.classify_by != "auto" && o.classify_by != "sweep" && o.classify_by != "rerun") throw std::invalid_argument("classify_by must be 'auto', 'sweep' or 'rerun'");
}

inline SolveOpts make_opts(py::object coeff, bool classify, int threads, std::vector<uint64_t> fp, std::string mode, py::object seed, double target) {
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
inline bool degrees_from_py(py::handle h, std::vector<int>& out) {
    if (h.is_none()) return false;
    if (!py::isinstance<py::sequence>(h) || py::isinstance<py::str>(h)) return py::bool_(py::reinterpret_borrow<py::object>(h));
    out = h.cast<std::vector<int>>(); return !out.empty();
}
inline void set_cycles(SolveOpts& o, py::handle cycles, py::handle cocycles, double min_length) {
    if (!(min_length >= 0)) throw std::invalid_argument("cycle_min_length must be >= 0");
    o.cycles = degrees_from_py(cycles, o.cyc.degrees); o.cocycles = degrees_from_py(cocycles, o.coc.degrees); o.coc.co = true;
    o.cyc.min_length = o.coc.min_length = min_length;
    if (o.any_cycles() && (o.coeff == "Q" || o.coeff == "q" || o.coeff == "0") && o.mode == "fast") throw std::invalid_argument("cycles and cocycles over Q need mode='proved' (the default)");
}
// res["cycles"][k] and res["cocycles"][k]: one dict per bar of degree k, in the order of the barcode
template <class Model>
inline void add_chains(py::dict& res, Model& X, const Solved& r, const cycles::Request& q, cycles::Expander* E = nullptr) {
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
inline void add_cycles(py::dict& res, Model& X, const Solved& r, const SolveOpts& o) {
    if (o.cycles) add_chains(res, X, r, o.cyc);
    if (o.cocycles) add_chains(res, X, r, o.coc);
}

// the certificate of a Q run, as a dict
inline py::dict cert_to_py(const Certificate& c) {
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
    return cert;
}

template <class B>
inline py::dict solve(const B& be, const SolveOpts& o, Solved* keep = nullptr, const std::function<Barcode(uint64_t)>& pair = nullptr) {
    py::dict res;
    int threads = o.threads > 0 ? o.threads : (int)std::max(1u, std::thread::hardware_concurrency());
    bool qmode = (o.coeff == "Q" || o.coeff == "q" || o.coeff == "0");
    if (qmode) {
        CertifyOptions co; co.threads = threads; co.classify = o.classify; co.mode = o.mode; co.seed = o.seed; co.target_log2 = -o.target;
        const Prepared* prep = prepared_of(be);
        torsion::Cache tcache;
        validate_classification(o);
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
        py::dict cert = cert_to_py(c);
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

// The explicit engine serves almost every file; it is compiled in explicit.cpp only.
extern template py::dict solve<ExplicitBackend>(const ExplicitBackend&, const SolveOpts&, Solved*, const std::function<Barcode(uint64_t)>&);
extern template void add_chains<cycles::ExplicitModel>(py::dict&, cycles::ExplicitModel&, const Solved&, const cycles::Request&, cycles::Expander*);
namespace perseus {
extern template BRun<ExplicitBackend::Clear> run_field<ExplicitBackend>(const ExplicitBackend&, uint64_t, int, int, const ExplicitBackend::Clear*);
extern template std::pair<BRun<ExplicitBackend::Clear>, Certificate> certify<ExplicitBackend>(const ExplicitBackend&, const CertifyOptions&);
}

// chains.cpp: any filtered based chain complex over Z
py::dict solve_chain(FilteredComplex C, int maxdim, bool zero_length, const std::string& direction, bool reduce, bool integral, py::object image, const SolveOpts& o);

#define CYCLE_ARGS py::arg("cycles") = false, py::arg("cocycles") = false, py::arg("cycle_min_length") = 0.0
#define CYCLE_DOC "\ncycles=True adds r['cycles'][k]: a representative cycle for every bar of degree k, in the order of the barcode (only\n" \
    "bars of length >= cycle_min_length), as {'birth', 'death', 'cells', 'coefficients'}. Over Q the coefficients are coprime\n" \
    "integers, and for every prime p not in the certificate's 'candidates' the cycles mod p represent the F_p bars.\n" \
    "cocycles=True adds r['cocycles'][k] in the same format: a cochain that is a cocycle before the death of its bar and vanishes\n" \
    "before the birth. Both also take a list of degrees, such as cocycles=[1]."
#define TORSION_ARGS py::arg("torsion") = false, py::arg("classify_by") = "auto"
#define COMMON_ARGS py::arg("coeff") = "Q", py::arg("classify") = true, py::arg("threads") = 0, \
    py::arg("fp") = std::vector<uint64_t>(), py::arg("mode") = "proved", py::arg("seed") = py::none(), py::arg("target") = 64.0
