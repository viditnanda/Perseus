// Chain complexes over Z, simplicial sets, nerves.
#include "common.hpp"
#include "perseus/chain.hpp"
#include "perseus/simplicial_set.hpp"
#include "perseus/uniform.hpp"
#include <memory>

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
py::dict solve_chain(FilteredComplex C, int maxdim, bool zero_length, const std::string& direction, bool reduce,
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
    const bool qmode = (o.coeff == "Q" || o.coeff == "q" || o.coeff == "0");
    // every residual cell born at one value: with integral=True the Smith forms give the barcode over Q and every F_p
    // and the bad primes, so the reduction over Q and its reruns are skipped (perseus/uniform.hpp)
    std::unique_ptr<uniform::Derived> U;
    double ub = 0;
    if (integral && qmode && o.classify && !o.torsion && uniform::births_uniform(R.C, ub)) {
        validate_classification(o);
        py::gil_scoped_release nogil;
        try { U.reset(new uniform::Derived(uniform::derive(R.C, md_, zero_length, &R.zero))); } catch (std::exception&) { U.reset(); }
    }
    py::dict res;
    if (U) {
        Certificate c; Barcode q;
        { py::gil_scoped_release nogil; q = U->bars(BigInt(0)); c = U->certificate(); }
        res["coefficients"] = "Q"; res["barcode"] = bars_to_py(q); res["certificate"] = cert_to_py(c);
        if (!o.fp.empty()) {
            py::dict fb;
            for (uint64_t p : o.fp) { if (!is_prime64(p)) throw std::invalid_argument("fp entries must be primes"); fb[py::int_(p)] = bars_to_py(U->bars(BigInt::from_u64(p))); }
            res["fields"] = fb;
        }
    } else res = solve(be, o);
    py::dict red; red["cells"] = C.size(); red["after"] = R.C.size(); red["pairs"] = R.pairs; red["skipped_overflow"] = R.skipped_overflow;
    res["reduction"] = red;
    if (integral || !image.is_none()) {
        py::dict I;
        if (integral) {
            IntegralHomology H;
            if (U) H = U->H; else { py::gil_scoped_release nogil; H = integral_homology(R.C, md_); }
            I["homology"] = integral_to_py(H);
            if (qmode && res.contains("certificate")) {
                py::dict fb;
                for (auto item : res["certificate"]["bad_primes"].cast<py::dict>()) {
                    if (!py::isinstance<py::int_>(item.first)) continue;
                    py::int_ pi = item.first.cast<py::int_>();
                    if (pi.attr("bit_length")().cast<int>() > 63) continue;
                    uint64_t p = pi.cast<uint64_t>();
                    if (!is_prime64(p)) continue;
                    Barcode b; { py::gil_scoped_release nogil; b = U ? U->bars(BigInt::from_u64(p)) : run_field(be, p, 0, be.maxdim(), nullptr).bars; }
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

void bind_chains(py::module_& m) {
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
}
