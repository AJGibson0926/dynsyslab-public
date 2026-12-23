// The Viewer page of the transfer_operator document (TransferOperatorPayload.cpp), from a small document of the shape the
// workflow query writes (workflow/native/tests/transfer_operator_query_tests.cpp): per space a spectrum on its
// pseudospectrum with the unit circle, the essential radius and the exact resonances, the densities and the table.
#include "DocumentPayload.hpp"

#include <dynsyslab/core/Json.hpp>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
namespace json = dynsyslab::core::json;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        const auto payload = dsl::buildDocumentPayload(json::parse(R"j({"schema":"dynsyslab.transfer-operator/v1",
            "map":{"name":"blaschke_circle","label":"Blaschke product","parameters":{"r":0.5},"exact_geometry":"circle",
                   "exact_resonances":{"real":[1,-0.38],"imag":[0,0.32]}},
            "spectra":[{"space":{"kind":"analytic","label":"analytic (radius 0.05)","geometry":"circle"},"discretization":"fourier",
                "dimension":41,"essential":{"radius":0.25,"status":"exact","formula":"0","reference":"Ruelle 1976"},
                "exact_error":1e-11,
                "eigenpairs":[{"real":1,"imag":0,"modulus":1,"drift":0,"noise_shift":0,"residual":1e-12,"inside_essential":false,"stable":true},
                              {"real":0.1,"imag":0,"modulus":0.1,"drift":0.2,"noise_shift":0,"residual":null,"inside_essential":true,"stable":false}],
                "pseudospectrum":{"points":{"real":[-1,1,-1,1],"imag":[-1,-1,1,1]},"minimum":[0.1,0.2,0.3,0.4],"definition":"d","scope":"s"},
                "grid_x":[0.25,0.75],"grid_y":[],"densities":[{"real":[1,1],"imag":[0,0]}],"notes":["n"]}],
            "cycle_expansion":{"cross_check":[{"real":1,"imag":0}]}})j"), {});
        require(payload.figures.size() == 3, "three figures per space");
        const auto& spectrum = payload.figures[0];
        require(spectrum.square && spectrum.traces.front().heatmap, "spectrum on its pseudospectrum");
        bool essential = false, exact = false, artefact = false;
        for (const auto& t : spectrum.traces) {
            essential = essential || t.label.rfind("essential radius", 0) == 0;
            exact = exact || t.label == "exact";
            artefact = artefact || t.label.rfind("artefact", 0) == 0;
        }
        require(essential && exact && artefact, "essential radius, exact resonances and artefacts drawn");
        require(payload.figures[2].table.size() == 6, "eigenpair table");
    } catch (const std::exception& error) {
        std::cerr << "transfer operator payload tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "transfer operator payload tests passed\n";
    return 0;
}
