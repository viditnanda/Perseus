// Laurent coefficients, magnitude homology, finite groups.
#include "common.hpp"
#include "perseus/laurent.hpp"
#include "perseus/magnitude.hpp"
#include "perseus/pc_group.hpp"
#include "perseus/sylow.hpp"
#include "perseus/pc_maps.hpp"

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

void bind_algebra(py::module_& m) {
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
}
