// Floquet analysis of a Koopman controller along a periodic target (docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md).
//   {"name": "controller_floquet", "settings": {"period": 62.83, "controller": {...}, "solver": {...}, "initial_state": [...],
//      "start": 0, "samples_per_period": optional}}
// controller_loops freezes the loop at single times; where the target is periodic the loop is a periodic linear system, and its
// stability is the stability of the monodromy matrix, the product of the one-sample matrices over one period (Floquet 1883;
// Hartman 1964, ch. IV; sampled data: Astrom & Wittenmark, Computer-Controlled Systems, 3rd ed., 1997, ch. 7).
//   state law      x_{k+1} = (Phi_k - Gamma_k K_k) x_k,  K = -du/dx at the target state, Phi, Gamma the zero-order hold of the
//                  plant linearised at (x_d(t_k), u_d(t_k))
//   history law    the frozen sampled loop of tracking_prediction on [x_k, y_{k-1} ... y_{k-L+1}] (HistoryTrackingPrediction.hpp)
// The period is divided into N equal samples (the control clock rounded to divide it). The coefficients are those on the target,
// as everywhere in these steps: a statement about the linearisation along the target, not about large excursions.
#include "ControllerLoopsSetup.hpp"
#include "PulseControlPostprocess.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

namespace {

std::vector<double> multiply(const std::vector<double>& a, const std::vector<double>& b, std::size_t n) {   // a * b
    std::vector<double> out(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = 0; k < n; ++k) {
            const double v = a[i * n + k];
            if (v == 0) continue;
            for (std::size_t j = 0; j < n; ++j) out[i * n + j] += v * b[k * n + j];
        }
    return out;
}

double frobenius(const std::vector<double>& a) { double s = 0; for (const double v : a) s += v * v; return std::sqrt(s); }

}  // namespace

std::filesystem::path runControllerFloquet(const std::vector<std::filesystem::path>& sources, const J& settings,
                                           const std::filesystem::path& root, const std::string& label) {
    auto src = prepareControllerLoopSource(sources, settings);
    const double period = settings.at("period").number(0);
    if (!(period > 0) || !std::isfinite(period)) throw std::invalid_argument("controller_floquet needs a positive \"period\" of the target");
    const double start = settings.at("start").number(0.0);
    const bool history = bool(src.law);
    const double clock = history ? src.law->transform->sampleInterval() : src.step;
    const std::size_t steps = std::max<std::size_t>(2, settings.at("samples_per_period").isNull() ? std::size_t(std::llround(period / clock))
                                                                                          : std::size_t(settings.at("samples_per_period").number()));
    if (steps > 2000000) throw std::invalid_argument("controller_floquet: too many samples per period");
    const double dt = period / double(steps);
    const std::size_t n = src.n;
    const auto& value = src.policy.value;
    std::size_t size = n;
    std::vector<double> product, peak_time, peak_norm;
    for (std::size_t k = 0; k < steps; ++k) {
        const double t = start + double(k) * dt;
        std::vector<double> F;
        if (history) {
            const auto step = detail::historyStepMatrix(*src.plant, *src.law, src.policy, t);
            F = step.F; size = step.size;
        } else {
            auto x0 = src.setup.target(t);
            const double u0 = value(0, t, x0.data());
            std::vector<double> B;
            const auto M = detail::zeroOrderHoldStep(*src.plant, t, x0, u0, dt, B);
            F.assign(n * n, 0.0);
            std::vector<double> gain(n);
            for (std::size_t j = 0; j < n; ++j) {
                const double h = 1e-5 * std::max(1.0, std::abs(x0[j]));
                auto up = x0, down = x0; up[j] += h; down[j] -= h;
                gain[j] = (value(0, t, up.data()) - value(0, t, down.data())) / (2 * h);   // du/dx
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) F[i * n + j] = M[i * (n + 1) + j] + M[i * (n + 1) + n] * gain[j];
        }
        if (k == 0) { product = F; }
        else product = multiply(F, product, size);
        if (k % std::max<std::size_t>(1, steps / 400) == 0) { peak_time.push_back(double(k + 1) * dt); peak_norm.push_back(frobenius(product)); }
    }
    const auto eig = numerics::eigensystem(product, size, false);
    std::vector<std::complex<double>> mu(eig.eigenvalues.begin(), eig.eigenvalues.end());
    std::sort(mu.begin(), mu.end(), [](const auto& a, const auto& b) { return std::abs(a) > std::abs(b); });
    J::Array multipliers, exponents;
    for (const auto& m : mu) {
        multipliers.push_back(J(J::Array{J(m.real()), J(m.imag())}));
        const auto e = std::log(m) / period;
        exponents.push_back(J(J::Array{J(e.real()), J(e.imag())}));
    }
    double growth = 0; for (const double v : peak_norm) growth = std::max(growth, v);
    J::Object result{{"period", period}, {"samples", double(steps)}, {"sample_interval", dt}, {"state_size", double(size)},
        {"law", history ? "history window" : "state"}, {"multipliers", J(std::move(multipliers))}, {"exponents", J(std::move(exponents))},
        {"spectral_radius", std::abs(mu.front())}, {"leading_exponent", std::log(std::abs(mu.front())) / period},
        {"stable", std::abs(mu.front()) < 1.0}, {"monodromy_norm", frobenius(product)}, {"peak_partial_product_norm", growth}};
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
