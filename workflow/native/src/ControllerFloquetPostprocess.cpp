// Floquet analysis of a Koopman controller along a periodic target (docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md).
//   {"name": "controller_floquet", "settings": {"period": 62.83, "controller": {...}, "solver": {...}, "initial_state": [...],
//      "start": 0, "samples_per_period": optional}}
// controller_loops freezes the loop at single times; where the target is periodic the loop is a periodic linear system, and its
// stability is the stability of the monodromy matrix, the product of the one-sample matrices over one period (Floquet 1883;
// Hartman 1964, ch. IV; sampled data: Astrom & Wittenmark, Computer-Controlled Systems, 3rd ed., 1997, ch. 7).
//   state law      x_{k+1} = (Phi_k - Gamma_k K_k) x_k,  K = -du/dx at the target state, Phi, Gamma the zero-order hold of the
//                  plant linearised at (x_d(t_k), u_d(t_k))
//   history law    the frozen sampled loop of tracking_prediction on [x_k, y_{k-1} ... y_{k-L+1}] (HistoryTrackingPrediction.hpp)
//   continuous law Runge-Kutta steps of the closed loop's own matrix
// The product is MovingLoop.hpp's. A clock is rounded so that it divides the period into N equal samples. The coefficients are those on the target,
// as everywhere in these steps: a statement about the linearisation along the target, not about large excursions.
#include "MovingLoop.hpp"
#include "PulseControlPostprocess.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

std::filesystem::path runControllerFloquet(const std::vector<std::filesystem::path>& sources, const J& settings,
                                           const std::filesystem::path& root, const std::string& label) {
    auto src = prepareControllerLoopSource(sources, settings);
    const double period = settings.at("period").number(0);
    if (!(period > 0) || !std::isfinite(period)) throw std::invalid_argument("controller_floquet needs a positive \"period\" of the target");
    const double start = settings.at("start").number(0.0);
    const bool history = bool(src.law);
    const double asked = settings.at("samples_per_period").number(0);
    if (asked > 2000000) throw std::invalid_argument("controller_floquet: too many samples per period");
    std::vector<double> peak_time, peak_norm;
    double growth = 0, last = -1;
    const auto loop = movingLoop(src, start, period, std::size_t(std::max(asked, 0.0)), [&](double since, double norm) {
        growth = std::max(growth, norm);
        if (since - last >= period / 400) { peak_time.push_back(since); peak_norm.push_back(norm); last = since; }
    });
    const auto& mu = loop.multipliers;
    J::Array multipliers, exponents;
    for (const auto& m : mu) {
        multipliers.push_back(J(J::Array{J(m.real()), J(m.imag())}));
        const auto e = std::log(m) / period;
        exponents.push_back(J(J::Array{J(e.real()), J(e.imag())}));
    }
    J::Object result{{"period", period}, {"samples", double(loop.steps)}, {"sample_interval", loop.interval}, {"state_size", double(loop.size)},
        {"law", history ? "history window" : "state"}, {"multipliers", J(std::move(multipliers))}, {"exponents", J(std::move(exponents))},
        {"spectral_radius", std::abs(mu.front())}, {"leading_exponent", std::log(std::abs(mu.front())) / period},
        {"stable", std::abs(mu.front()) < 1.0}, {"monodromy_norm", std::exp(loop.logarithm)}, {"peak_partial_product_norm", growth}};
    const auto archive = c::readNpz(sources.front());
    SourceData source; source.path = sources.front(); source.metadataJson = archive.metadataJson();
    c::NpzRecord out;
    out.arrays["time"] = c::NpyArray::fromDoubles({peak_time.size()}, peak_time);
    out.arrays["partial_product_norm"] = c::NpyArray::fromDoubles({peak_norm.size()}, peak_norm);
    const auto serialized = json::dump(J(J::Object{{"schema", "dynsyslab.linear-systems/v1"}, {"controller_floquet", J(std::move(result))}}));
    out.arrays["metadata_json"] = c::NpyArray::fromString(metadata(source, "controller-floquet", label, serialized.substr(1, serialized.size() - 2)));
    return publishObject(root, source, c::object_kind::report, "controller-floquet", std::move(out));
}

}  // namespace dynsyslab::workflow::postprocess_detail
