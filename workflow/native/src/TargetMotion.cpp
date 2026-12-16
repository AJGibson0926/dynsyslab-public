#include <dynsyslab/workflow/TargetMotion.hpp>

#include <dynsyslab/core/Targets.hpp>
#include <dynsyslab/workflow/ControlTargets.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow {

TargetMotion targetMotion(const core::SystemConfiguration& configuration, const json::Value& spec,
                          double start, double stop, std::size_t samples) {
    if (!(stop > start) || samples < 2) throw std::invalid_argument("target motion needs start < stop and at least 2 samples");
    const auto system = core::createSystem(configuration);
    TargetMotion out;
    const auto n = out.dimension = system->descriptor().stateDimension;
    const auto target = resolveControlTarget(spec, n);
    std::vector<double> f(n), g(n);
    double fastest = 0, widest = 0;
    std::vector<double> first;
    for (std::size_t k = 0; k < samples; ++k) {
        const double t = start + (stop - start) * double(k) / double(samples - 1);
        const auto x = target(t);
        if (first.empty()) first = x;
        // Five-point central difference, error O(h^4).
        const double h = 1e-3 * std::min(1.0, stop - start);
        const auto a = target(t - 2 * h), b = target(t - h), c = target(t + h), d = target(t + 2 * h);
        system->rhsWithInput(t, x.data(), 0.0, f.data());
        system->rhsWithInput(t, x.data(), 1.0, g.data());
        double gg = 0, gr = 0;
        std::vector<double> rest(n);
        for (std::size_t j = 0; j < n; ++j) {
            const double velocity = (a[j] - 8 * b[j] + 8 * c[j] - d[j]) / (12 * h);
            g[j] -= f[j];
            rest[j] = velocity - f[j];
            gg += g[j] * g[j];
            gr += g[j] * rest[j];
            fastest = std::max({fastest, std::abs(velocity), std::abs(f[j])});
            widest = std::max(widest, std::abs(x[j] - first[j]));
        }
        const double u = gg > 0 ? gr / gg : 0.0;
        out.hasInput = out.hasInput || gg > 0;
        double left = 0;
        for (std::size_t j = 0; j < n; ++j) left += (rest[j] - g[j] * u) * (rest[j] - g[j] * u);
        out.time.push_back(t);
        out.states.insert(out.states.end(), x.begin(), x.end());
        out.input.push_back(u);
        out.residual.push_back(std::sqrt(left));
        out.largestInput = std::max(out.largestInput, std::abs(u));
        out.largestResidual = std::max(out.largestResidual, std::sqrt(left));
    }
    out.moves = widest > 0;
    out.followable = std::isfinite(out.largestResidual) && out.largestResidual <= 1e-4 * std::max(fastest, 1e-4);
    return out;
}

namespace {

// When the onset is over, and one turn of the slowest sine (0: no sine; infinite: not a sum of sines).
std::pair<double, double> onsetAndTurn(const json::Value& spec) {
    const auto kind = spec.at("kind").string("constant");
    if (kind == "from_state") return onsetAndTurn(spec.at("state_target"));
    constexpr double turn = 6.283185307179586476925286766559;
    double slowest = std::numeric_limits<double>::infinity(), onset = 0;
    const auto tone = [&](double w) { if (w != 0) slowest = std::min(slowest, std::abs(w)); };
    if (kind == "waveform") {
        for (const auto& w : spec.at("angular_frequencies").array()) tone(w.number());
        for (const auto& f : spec.at("frequencies").array()) tone(turn * f.number());
    } else if (kind == "rpe_canonical") {
        for (const double w : core::rpeControlTarget(spec.at("name").string()).angularFrequencies) tone(w);
    } else if (kind != "constant" && kind != "fixed_point") return {0, std::numeric_limits<double>::infinity()};
    const auto& ramp = spec.at("ramp");
    if (std::holds_alternative<json::Value::Object>(ramp.storage()) && ramp.at("enabled").boolean(true)) onset = ramp.at("start").number(0.0) + ramp.at("duration").number(0.0);
    return {onset, std::isfinite(slowest) ? turn / slowest : 0.0};
}

}  // namespace

double targetSpan(const json::Value& spec) {
    const auto [onset, turn] = onsetAndTurn(spec);
    return onset + turn;
}

std::optional<TargetRepetition> targetRepetition(const json::Value& spec, const std::function<std::vector<double>(double)>& target) {
    const auto [onset, turn] = onsetAndTurn(spec);
    if (!std::isfinite(turn)) return std::nullopt;
    if (turn == 0) return TargetRepetition{onset, 1.0, onset > 0};
    for (int turns = 1; turns <= 12; ++turns) {
        const double period = turns * turn;
        double apart = 0, size = 0;
        for (int k = 0; k < 64; ++k) {
            const double t = onset + period * (k + 0.37) / 64;
            const auto now = target(t), later = target(t + period);
            for (std::size_t j = 0; j < now.size(); ++j) { apart = std::max(apart, std::abs(now[j] - later[j])); size = std::max(size, std::abs(now[j])); }
        }
        if (apart <= 1e-7 * std::max(size, 1e-300)) return TargetRepetition{onset, period, true};
    }
    return std::nullopt;
}

}  // namespace dynsyslab::workflow
