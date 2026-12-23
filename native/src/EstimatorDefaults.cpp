// Estimator starting settings. KLQE is the Kalman-Bucy filter (Kalman & Bucy 1961) on a K-ROM's lifted linear dynamics
// (Surana & Banaszuk 2016); the covariances follow the published RPE echo runs (data-packs/rpe-echo-klqe-*).
#include <dynsyslab/core/EstimatorDefaults.hpp>
#include <dynsyslab/core/Settings.hpp>

#include <stdexcept>

namespace dynsyslab::core {
namespace {
using J = json::Value;

std::string echoOf(const SystemConfiguration& configuration) {
    const auto catalog = createSystem(configuration)->observableCatalog();
    for (const auto& name : catalog.names())
        if (name.find("echo") != std::string::npos && name.find("_d") == std::string::npos) return name;
    return {};
}
}  // namespace

std::vector<std::string> estimatorReadouts(const SystemConfiguration& system) {
    std::vector<std::string> out;
    if (const auto echo = echoOf(system); !echo.empty()) out.push_back(echo);
    out.push_back("state");
    return out;
}

J estimatorDefaults(const std::string& kind, const SystemConfiguration& configuration, const KoopmanModel* krom) {
    if (kind != "klqe") throw std::invalid_argument("estimator defaults are known for klqe");
    std::string measurement = echoOf(configuration), output = "state", representation = "none";
    double process = settings::number("estimator", "klqe.process_covariance"), clock = 0;
    if (krom) {
        const auto& readouts = krom->reconstructions();
        if (!krom->hasReconstruction(measurement)) {
            measurement.clear();
            for (const auto& item : readouts) if (item.first != "state") { measurement = item.first; break; }
        }
        if (!krom->hasReconstruction(output)) output.clear();
        const auto& maps = krom->controlMaps();
        if (!maps.empty()) representation = maps.count("constant") ? std::string("constant") : maps.begin()->first;
        if (krom->coordinates().computableFromMeasurements()) process = settings::number("estimator", "klqe.process_covariance_measured");
        if (const double step = krom->spectrum().sampleInterval(); step > 0) clock = step;
    }
    J::Object out{{"kind", J(kind)}, {"measurement", J(measurement)}, {"process_covariance", J(process)},
                  {"measurement_covariance", J(settings::number("estimator", "klqe.measurement_covariance"))}, {"initial_estimate", J(settings::text("estimator", "klqe.initial_estimate"))},
                  {"control_representation", J(representation)}, {"require_detectable", J(settings::flag("estimator", "klqe.require_detectable"))}};
    if (!output.empty()) out["output"] = J(output);
    if (clock > 0) out["sample_time"] = J(clock);   // else the control clock, or the output step
    return J(std::move(out));
}

}  // namespace dynsyslab::core
