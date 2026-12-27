// Python bindings for Perseus 6 (pybind11). The functions are in the other files of this folder.
#include <pybind11/pybind11.h>

void bind_rips(pybind11::module_& m);
void bind_cech(pybind11::module_& m);
void bind_chains(pybind11::module_& m);
void bind_cubical(pybind11::module_& m);
void bind_algebra(pybind11::module_& m);

PYBIND11_MODULE(_perseus, m) {
    m.doc() = "Perseus 6: persistent homology over Q with certified bad primes, or over any F_p.";
    bind_rips(m);
    bind_cech(m);
    bind_chains(m);
    bind_cubical(m);
    bind_algebra(m);
}
