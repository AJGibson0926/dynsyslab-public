// Analytic query operation "certify_flips": computer-assisted proofs of the first period-doubling bifurcations of the damped
// driven pendulum, theta'' + (c / m L^2) theta' + (g / L) sin theta = A cos(omega t + phi) / (m L^2) (core/CertifiedFlips.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"certify_flips", ...the flip_cascade request (system nonlinear_pendulum,
//  initial_state, angle_components, amplitude_range, initial_step, settle_periods)...,
//  "omega":1, "certify_levels":6, "epsilon_fraction":1e-4, "validated_steps_per_period":64, "taylor_order":18,
//  "certify_windows":true, "window_max_pieces":3000, optional "damping_interval":[betaLow,betaHigh]}
// omega is exact (the driver frequency is omega / 2 pi). The numerical cascade (flip_cascade) supplies A_k and seed orbits;
// each flip is then certified inside [A_k - e, A_k + e], e = epsilon_fraction times the nearer gap,
// divided by 10 up to four times until the proof closes; certification stops at the first level that fails. Returns
// dynsyslab.certified-flips/v1: per level the certificate and the amplitude interval, and interval enclosures of the ratios
// (A_k - A_{k-1}) / (A_{k+1} - A_k) from the certified intervals. Rigour rests on outward-rounded interval arithmetic with
// the stated library sin/cos/exp accuracy assumption (numerics/Interval.hpp).
// With certify_windows, each window between two proved flips is then covered from the upper flip downward by a proved branch
// of the period-2p orbit (certifyBranch), linked to the upper flip's orbit; "reached" says how close to the lower flip it got.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/CertifiedFlips.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {
json::Value interval(Interval x) { return json::Value::Array{x.lo, x.hi}; }
std::vector<std::array<double, 2>> pairs(const c::ForcedOrbit& o) {
    std::vector<std::array<double, 2>> out;
    for (const auto& p : o.points) out.push_back({p[0], p[1]});
    return out;
}
}  // namespace

json::Value evaluateCertifyFlipsQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    if (spec.at("name").string() != "nonlinear_pendulum") throw std::invalid_argument("certify_flips: system must be nonlinear_pendulum");
    const double omega = request.at("omega").number(1.0);
    c::SystemConfiguration config;
    config.identifier = "nonlinear_pendulum";
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driverSpec = spec.at("driver");
    config.driver = {driverSpec.at("amplitude").number(), omega / (2 * 3.141592653589793), driverSpec.at("phase_radians").number(0)};
    const auto system = c::createSystem(config);
    const double L = config.parameters.at("length_m"), m = config.parameters.at("mass_kg");
    const double inertia = m * L * L;

    const double seedBeta = config.parameters.at("damping_n_m_s") / inertia;
    c::DrivenSineOscillator osc;
    osc.beta = seedBeta;
    const auto& damping = request.at("damping_interval");
    if (!damping.isNull()) {
        const auto& endpoints = damping.array();
        const double missing = std::numeric_limits<double>::quiet_NaN();
        if (endpoints.size() != 2) throw std::invalid_argument("certify_flips: damping_interval must have two endpoints");
        const double low = endpoints[0].number(missing), high = endpoints[1].number(missing);
        if (!std::isfinite(low) || !std::isfinite(high) || !(low <= seedBeta && seedBeta <= high))
            throw std::invalid_argument("certify_flips: damping_interval must contain the seed damping");
        osc.beta = Interval(low, high);
    }
    osc.a = config.parameters.at("gravity_m_s2") / L;
    osc.kappa = 1 / inertia;
    // The bias torque (a Josephson junction's bias current; SystemsMechanical.cpp) enters the restoring force as -bias / I.
    if (const auto b = config.parameters.find("bias_torque_n_m"); b != config.parameters.end()) osc.bias = b->second / inertia;
    osc.omega = omega;
    osc.phase = config.driver.phaseRadians;
    osc.stepsPerPeriod = std::size_t(request.at("validated_steps_per_period").number(jobDefault("certify-flips.validated_steps_per_period")));
    osc.order = std::size_t(request.at("taylor_order").number(jobDefault("certify-flips.taylor_order")));

    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("certify-flips.steps_per_period")));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    std::vector<double> start;
    for (const auto& x : request.at("initial_state").array()) start.push_back(x.number());
    const auto& range = request.at("amplitude_range").array();
    const std::size_t levels = std::size_t(request.at("certify_levels").number(jobDefault("certify-flips.certify_levels")));
    if (levels < 1 || levels > 12) throw std::invalid_argument("certify_flips: certify_levels must lie in 1..12");
    c::FlipCascadeOptions options;
    options.amplitudeStart = range.at(0).number();
    options.amplitudeEnd = range.at(1).number();
    options.initialStep = request.at("initial_step").number(0);
    options.levels = levels + 1;
    options.settlePeriods = std::size_t(request.at("settle_periods").number(jobDefault("certify-flips.settle_periods")));
    const auto flips = c::flipCascade(*system, config.driver, settings, start, options);
    const double fraction = request.at("epsilon_fraction").number(jobDefault("certify-flips.epsilon_fraction"));

    json::Value::Array rows, ratios;
    std::vector<Interval> enclosures;
    struct Level { double amplitude, e; c::FlipCertificate cert; std::vector<std::array<double, 2>> low; std::vector<int> winding; };
    std::vector<Level> proved;
    for (std::size_t k = 0; k < std::min(levels, flips.size()); ++k) {
        const double ak = flips[k].amplitude;
        const double before = k == 0 ? ak - options.amplitudeStart : ak - flips[k - 1].amplitude;
        const double after = k + 1 < flips.size() ? flips[k + 1].amplitude - ak : before / 4.669;
        const std::size_t p = flips[k].period;
        auto driverAt = [&](double a) { auto d = config.driver; d.amplitude = a; return d; };
        const auto mid = c::forcedPeriodicOrbit(*system, driverAt(ak), settings, flips[k].orbit.points.front(), p);
        // Winding: the numerical points are successive images, so only the closing step can wrap.
        std::vector<int> winding(p, 0);
        const auto last = c::stroboscopicMap(*system, driverAt(ak), settings, mid.points.back());
        winding.back() = int(std::lround((last[0] - mid.points.front()[0]) / (2 * 3.141592653589793)));
        // Narrower intervals until the proof closes: the orbit must move less than the box across the interval, and the
        // multiplier must still separate from -1 by more than the enclosure width at its ends.
        double e = 0;
        c::FlipCertificate cert;
        std::vector<std::array<double, 2>> lowSeed;
        for (double f = fraction; f >= fraction * 1e-4 && !cert.proved(); f /= 10) {
            e = f * std::min(before, after);
            const auto lo = c::forcedPeriodicOrbit(*system, driverAt(ak - e), settings, mid.points.front(), p);
            const auto hi = c::forcedPeriodicOrbit(*system, driverAt(ak + e), settings, mid.points.front(), p);
            cert = c::certifyFlip(osc, ak - e, ak + e, pairs(lo), pairs(mid), pairs(hi), winding);
            lowSeed = pairs(lo);
        }
        if (cert.proved()) proved.push_back({ak, e, cert, lowSeed, winding});
        if (cert.proved()) enclosures.push_back(Interval(ak - e, ak + e));
        rows.push_back(json::Value::Object{
            {"period", double(p)},
            {"amplitude_interval", json::Value::Array{ak - e, ak + e}},
            {"proved", cert.proved()},
            {"orbit_over_range", cert.orbitOverRange},
            {"sign_change", cert.signChange},
            {"attracting_below", cert.attractingBelow},
            {"minimal_period", cert.minimalPeriod},
            {"chi_minus_one_low", interval(cert.chiMinusOneLow)},
            {"chi_minus_one_high", interval(cert.chiMinusOneHigh)},
            {"chi_one_low", interval(cert.chiOneLow)},
            {"determinant_low", interval(cert.determinantLow)},
            {"box_radius", cert.boxRadius}});
        if (!cert.proved()) break;   // later levels are not attempted once one fails
    }
    for (std::size_t k = 1; k + 1 < enclosures.size(); ++k) {
        const Interval r = (enclosures[k] - enclosures[k - 1]) / (enclosures[k + 1] - enclosures[k]);
        ratios.push_back(interval(r));
    }
    json::Value::Array windows;
    const std::size_t maxPieces = std::size_t(request.at("window_max_pieces").number(jobDefault("certify-flips.window_max_pieces")));
    for (std::size_t k = 0; request.at("certify_windows").boolean(true) && k + 1 < proved.size(); ++k) {
        const auto& lower = proved[k];
        const auto& upper = proved[k + 1];
        const double from = upper.amplitude - upper.e, target = lower.amplitude + lower.e;
        const auto branch = c::certifyBranch(osc, from, target, upper.low, upper.winding, 1e-9 * (from - target), maxPieces);
        const bool linked = branch.pieces > 0 && (c::boxesInside(upper.cert.rangeImages, branch.firstBoxes) ||
                                                  c::boxesInside(branch.firstImages, upper.cert.rangeBoxes));
        windows.push_back(json::Value::Object{
            {"periods", json::Value::Array{double(lower.cert.period), double(upper.cert.period)}},
            {"from", from}, {"target", target}, {"reached", branch.amplitudeReached},
            {"covered_fraction", (from - branch.amplitudeReached) / (from - target)},
            {"pieces", double(branch.pieces)}, {"largest_radius", branch.largestRadius},
            {"linked_to_upper_flip", linked}, {"reached_target", branch.certified}});
    }
    json::Value::Object result{{"schema", "dynsyslab.certified-flips/v1"},
                               {"equation", "theta'' + beta theta' + a sin theta = kappa A cos(omega t + phi)"},
                               {"beta", seedBeta},
                               {"a", osc.a}, {"kappa", osc.kappa}, {"omega", osc.omega},
                               {"validated_steps_per_period", double(osc.stepsPerPeriod)}, {"taylor_order", double(osc.order)},
                               {"levels", rows}, {"ratio_enclosures", ratios}, {"windows", windows},
                               {"assumption", "library sin, cos and exp accurate to 4 ulps (numerics/Interval.hpp)"}};
    if (!damping.isNull()) result.emplace("damping_interval", interval(osc.beta));
    if (osc.bias != 0) result.emplace("bias", osc.bias);
    return result;
}

}  // namespace dynsyslab::workflow
