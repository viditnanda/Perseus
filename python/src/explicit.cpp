// The explicit engine, once for all files of the module.
#include "common.hpp"

namespace perseus {
template BRun<ExplicitBackend::Clear> run_field<ExplicitBackend>(const ExplicitBackend&, uint64_t, int, int, const ExplicitBackend::Clear*);
template std::pair<BRun<ExplicitBackend::Clear>, Certificate> certify<ExplicitBackend>(const ExplicitBackend&, const CertifyOptions&);
}
template py::dict solve<ExplicitBackend>(const ExplicitBackend&, const SolveOpts&, Solved*, const std::function<Barcode(uint64_t)>&);
template void add_chains<cycles::ExplicitModel>(py::dict&, cycles::ExplicitModel&, const Solved&, const cycles::Request&, cycles::Expander*);
