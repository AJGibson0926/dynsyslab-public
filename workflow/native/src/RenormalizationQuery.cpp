// Analytic query operations for period-doubling renormalization (core/FeigenbaumFixedPoint.hpp,
// core/ForcedRenormalization.hpp). Numerical evidence, not certificates.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"feigenbaum_fixed_point","order":24,"order_without_symmetry":40}
//   -> dynsyslab.feigenbaum-fixed-point/v1: g* (even Chebyshev coefficients in 2x^2-1), alpha, delta, the spectrum of DT(g*)
//      on even maps and on maps without symmetry, the left and right delta-eigenvectors, x* and g*'(x*)
//      (Feigenbaum 1979; Lanford 1982, Bull. AMS 6:427).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"renormalization_profile",
//  "system":{...,"driver":{"amplitude":A,"frequency_hz":f}}, "orbit_guess":[...], "period":2^m,
//  "guess_amplitude":A0, "continuation_steps":20, "angle_components":[0], "steps_per_period":256,
//  "seeds":240, "seed_offset":1e-6, "max_bands":120, "grid_points":201, "locate_critical_box":true, "feigenbaum_order":24}
//   -> dynsyslab.renormalization-profile/v1: the saddle of period 2^m at A (continued from a guess at A0 when given), its
//      multipliers, the 1D map on its unstable manifold, the affinely normalized profile h, its even normal form, their
//      distances from g*, the first-order coordinate along delta, the folded strand's gap (2D thickness) and the cost in
//      periods integrated (de Carvalho, Lyubich & Martens 2005, J. Stat. Phys. 121:611, for the Henon-like picture).
#include "RenormalizationQuery.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/FeigenbaumFixedPoint.hpp>
#include <dynsyslab/core/ForcedRenormalization.hpp>

#include <chrono>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
namespace json = dynsyslab::core::json;

namespace {

json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}

json::Value complexes(const std::vector<std::complex<double>>& v, std::size_t limit) {
    json::Value::Array a;
    for (std::size_t i = 0; i < v.size() && i < limit; ++i) a.push_back(json::Value::Array{v[i].real(), v[i].imag()});
    return a;
}

}  // namespace

json::Value evaluateFeigenbaumFixedPointQuery(const json::Value& request) {
    const auto order = std::size_t(request.at("order").number(jobDefault("renormalization.order")));
    const auto fixed = c::feigenbaumFixedPoint(order);
    const auto general = c::renormalizationSpectrumWithoutSymmetry(fixed, std::size_t(request.at("order_without_symmetry").number(jobDefault("renormalization.order_without_symmetry"))));
    return json::Value::Object{{"schema", "dynsyslab.feigenbaum-fixed-point/v1"},
                               {"order", double(order)},
                               {"coefficients", numbers(fixed.coefficients)},
                               {"alpha", fixed.alpha},
                               {"delta", fixed.delta},
                               {"spectrum_even", complexes(fixed.spectrum, 16)},
                               {"spectrum_without_symmetry", complexes(general, 24)},
                               {"right_unstable", numbers(fixed.rightUnstable)},
                               {"left_unstable", numbers(fixed.leftUnstable)},
                               {"fixed_point", fixed.fixedPoint},
                               {"multiplier", fixed.multiplier},
                               {"residual", fixed.residual},
                               {"note", "double-precision collocation; numerical evidence, not an enclosure"}};
}

json::Value evaluateRenormalizationProfileQuery(const json::Value& request) {
    const auto start = std::chrono::steady_clock::now();
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    // As in cycle_fields: the system is built undriven and the query's driver is integrated by the period map.
    c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(), driver.at("phase_radians").number(0)};
    const auto system = c::createSystem(config);
    if (system->descriptor().stateDimension != 2) throw std::invalid_argument("renormalization_profile: planar systems only");

    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("renormalization.steps_per_period")));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    std::vector<double> guess;
    for (const auto& x : request.at("orbit_guess").array()) guess.push_back(x.number());
    const auto period = std::size_t(request.at("period").number(1));
    const double target = drive.amplitude;
    // Natural-parameter continuation of the orbit from the guess amplitude, when one is given.
    const double from = request.at("guess_amplitude").number(target);
    const auto steps = std::max<std::size_t>(1, std::size_t(request.at("continuation_steps").number(from == target ? 1 : 20)));
    c::ForcedOrbit orbit;
    std::size_t periods = 0;
    for (std::size_t k = 1; k <= steps; ++k) {
        drive.amplitude = from + (target - from) * double(k) / double(steps);
        orbit = c::forcedPeriodicOrbit(*system, drive, settings, guess, period, request.at("orbit_tolerance").number(jobDefault("renormalization.orbit_tolerance")));
        periods += (orbit.iterations + 1) * period;
        guess = orbit.points.front();
    }
    drive.amplitude = target;

    const auto fixed = c::feigenbaumFixedPoint(std::size_t(request.at("feigenbaum_order").number(jobDefault("renormalization.feigenbaum_order"))));
    c::RenormalizationProfileOptions options;
    options.seeds = std::size_t(request.at("seeds").number(jobDefault("renormalization.seeds")));
    options.seedOffset = request.at("seed_offset").number(jobDefault("renormalization.seed_offset"));
    options.maxBands = std::size_t(request.at("max_bands").number(jobDefault("renormalization.max_bands")));
    options.gridPoints = std::size_t(request.at("grid_points").number(jobDefault("renormalization.grid_points")));
    options.locateCriticalBox = request.at("locate_critical_box").boolean(true);
    const auto r = c::renormalizationProfile(*system, drive, settings, orbit, fixed, options);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    json::Value::Array points;
    for (const auto& q : r.orbit.points) points.push_back(json::Value::Array{q[0], q[1]});
    return json::Value::Object{{"schema", "dynsyslab.renormalization-profile/v1"},
                               {"amplitude", target},
                               {"period", double(period)},
                               {"orbit", points},
                               {"cycle_point", double(r.cyclePoint)},
                               {"newton_residual", orbit.residual},
                               {"unstable_multiplier", r.unstable},
                               {"stable_multiplier", r.stable},
                               {"unstable_vector", numbers(r.unstableVector)},
                               {"left_unstable", numbers(r.leftUnstable)},
                               {"critical_point", r.criticalPoint},
                               {"critical_value", r.criticalValue},
                               {"scale", r.scale},
                               {"left_end", r.leftEnd},
                               {"right_end", r.rightEnd},
                               {"normalized_fixed_point", r.normalizedFixedPoint},
                               {"arc_samples", double(r.arc.size())},
                               {"x", numbers(r.x)},
                               {"h", numbers(r.h)},
                               {"y", numbers(r.y)},
                               {"even", numbers(r.even)},
                               {"even_coefficients", numbers(r.evenCoefficients)},
                               {"distance_affine", r.distanceAffine},
                               {"distance_even", r.distanceEven},
                               {"unstable_coordinate", r.unstableCoordinate},
                               {"fold_gap", r.foldGap},
                               {"feigenbaum_multiplier", fixed.multiplier},
                               {"feigenbaum_fixed_point", fixed.fixedPoint},
                               {"periods_integrated", double(r.periodsIntegrated + periods)},
                               {"seconds", seconds},
                               {"note", "numerical 1D reduction along the unstable manifold; evidence, not a certificate"}};
}

}  // namespace dynsyslab::workflow
