// The Viewer pages of the one-dimensional map documents (IntervalMapPayload.cpp): each schema draws its panels from a
// small document of the shape the workflow queries write (workflow/native/tests/interval_map_query_tests.cpp).
#include "DocumentPayload.hpp"

#include <dynsyslab/core/Json.hpp>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
namespace json = dynsyslab::core::json;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
const std::string kMap = R"j("map":{"name":"logistic_map","label":"Logistic map","parameters":{"r":4},"domain":[0,1],
    "exact":{"density_formula":"1/(pi sqrt(x(1-x)))","lyapunov":0.693147,"topological_entropy":0.693147}},
    "graph":{"x":[0,0.5,1],"y":[0,1,0]})j";
}  // namespace

int main() {
    try {
        const auto orbit = dsl::buildDocumentPayload(json::parse(R"j({"schema":"dynsyslab.interval-map-orbit/v1",)j" + kMap + R"j(,
            "start":0.2,"orbit":[0.2,0.64,0.92],"cobweb":{"x":[0.2,0.2,0.64],"y":[0.2,0.64,0.64]},
            "birkhoff":{"mean":0.5,"checkpoints":[1,2],"running":[0.2,0.42]},
            "lyapunov":{"mean":0.69,"standard_error":0.01,"converged":true,"checkpoints":[1,2],"running":[0.6,0.7]},
            "recurrence":{"size":3,"cells":2,"epsilon":0.02,"image":[1,0,0,1],"recurrence_rate":0.33}})j"), {});
        require(orbit.figures.size() == 4 && orbit.tileName == "Logistic map (r = 4)", "orbit pages");
        require(orbit.figures[0].square && orbit.figures[3].traces[0].heatmap, "cobweb is square, recurrence a heat map");

        const auto diagram = dsl::buildDocumentPayload(json::parse(R"j({"schema":"dynsyslab.interval-map-diagram/v1",)j" + kMap + R"j(,
            "parameter":"r","values":[3.5,4],"orbits":[[0.38,0.82],[0.1,null]],"lyapunov":[-0.2,0.69],
            "exact_lyapunov":[null,0.693147],"topological_entropy":[0.1,0.693147],"exact_entropy":[null,0.693147],
            "entropy_method":"kneading"})j"), {});
        require(diagram.figures.size() == 3 && diagram.figures[0].traces[0].x.size() == 3, "diagram skips missing samples");

        const auto density = dsl::buildDocumentPayload(json::parse(R"j({"schema":"dynsyslab.invariant-density/v1",)j" + kMap + R"j(,
            "centres":[0.25,0.75],"ulam_density":[1,1],"histogram":[1.1,0.9],"exact_density":[0.9,0.9],"ulam_l1_error":0.05,
            "histogram_l1_error":0.04,"spectrum":{"bins":2,"real":[1,0.2],"imag":[0,0],"second_modulus":0.2},
            "correlations":{"observable":"x","lags":[0,1,2],"values":[1,0.1,0.01],"noise":0.003,"spectral_rate":1.6},
            "returns":{"set":[0.45,0.55],"measure":0.064,"measure_source":"exact density","histogram_edges":[0,1,2],
                       "histogram":[0.6,0.25],"mean_return":15.6,"kac_prediction":15.6},
            "entropy":{"block_rates":[0.69,0.69],"lap_ratios":[0.69],"exact_topological":0.693147,"kneading":0.693147,
                       "kneading_itinerary":"RLLLL"},
            "lyapunov":{"orbit":{"mean":0.69},"density":0.69,"exact":0.693147,"pesin_gap":0,"pesin_consistent":true}})j"), {});
        require(density.figures.size() == 6, "density pages");
        require(density.figures[2].valueScale == "log" && density.figures[5].table.size() == 14, "correlations and Pesin table");
    } catch (const std::exception& error) {
        std::cerr << "interval map payload tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "interval map payload tests passed\n";
    return 0;
}
