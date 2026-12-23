// Analytic query operations "certify_flip_curves" and "certify_hill_flip": computer-assisted proofs of the flip curves
// gamma_k(beta) of the damped driven pendulum over damping intervals (core/CertifiedFlipCurves.hpp, core/HillFlip.hpp).
//
// Both take the certify_flips request (system nonlinear_pendulum with its damping as the seed damping, driver, initial_state,
// angle_components, steps_per_period, amplitude_range, initial_step, settle_periods, "omega") and
//   "damping_range":[lo, hi], "initial_width":1e-3, "minimum_width":1e-7, "max_boxes":2000, "continuation_steps":60.
// The numerical cascade (flip_cascade) at the seed damping supplies the flip points, which are continued numerically to lo;
// [lo, hi] is then covered by certified boxes left to right, each box's width halved on failure and grown 1.5x on success.
//
// certify_flip_curves: "levels":[1,2,3,4], "validated_steps_per_period":64, "taylor_order":18, "segments":8 (shooting
// segments per period), "normal_form":true (c at each box's centre damping),
// "threads":2 (levels run in parallel, at most 2 threads). Per level and box: the damping interval, the tube
// A*(beta) in a0 + slope (beta - b0) + offset, its hull, the crossing direction, the normal-form coefficient c and timings.
// Returns dynsyslab.certified-flip-curves/v1.
//
// certify_hill_flip: "harmonics":24, "rho":1.02, "model_degree":0, "exp_terms":60, "samples":64 (the period-1 orbit at the flip
// is sampled at t_k = 2 pi k / M from the shooting flip point), "compare_with_taylor":true (at each box's centre damping b0,
// a Taylor-model certificate of level 1 at b0 itself whose uniqueness box must contain the
// Fourier enclosure of (theta(0), theta'(0), A): then both proofs are of the same flip). Returns dynsyslab.certified-hill-flip/v1.
// Rigour rests on outward-rounded interval arithmetic with the library sin/cos/exp accuracy assumption (numerics/Interval.hpp).
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/CertifiedFlipCurves.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/HillFlip.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
json::Value evaluateFlipCurvesQuery(const json::Value& request);
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {
constexpr double kTwoPi = 2 * 3.141592653589793;
json::Value interval(Interval x) { return json::Value::Array{x.lo, x.hi}; }

json::Value endpoint(const c::FlipBoxCertificate& certificate, bool upper) {
    const auto pack = [](const std::vector<numerics::IVec2>& states, Interval amplitude) {
        json::Value::Array values;
        for (const auto& state : states)
            values.emplace_back(json::Value::Array{interval(state[0]), interval(state[1])});
        return json::Value::Object{{"states", std::move(values)}, {"amplitude", interval(amplitude)}};
    };
    return json::Value::Object{
        {"beta", upper ? certificate.betaHigh : certificate.betaLow},
        {"box", pack(upper ? certificate.boxesHigh : certificate.boxesLow,
                     upper ? certificate.amplitudeBoxHigh : certificate.amplitudeBoxLow)},
        {"image", pack(upper ? certificate.imagesHigh : certificate.imagesLow,
                       upper ? certificate.amplitudeImageHigh : certificate.amplitudeImageLow)}};
}

struct Setup {
    c::SystemConfiguration config;
    std::unique_ptr<c::ODESystem> system;
    c::StroboscopicSettings settings;
    c::FlipCurveSettings curve;
    double seedBeta{}, lo{}, hi{};
    std::vector<c::FlipBifurcation> flips;
};

Setup setup(const json::Value& request, std::size_t levels) {
    Setup s;
    const auto& spec = request.at("system");
    if (spec.at("name").string() != "nonlinear_pendulum") throw std::invalid_argument("flip curves: system must be nonlinear_pendulum");
    const double omega = request.at("omega").number(1.0);
    s.config.identifier = "nonlinear_pendulum";
    for (const auto& p : spec.at("parameters").object()) s.config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    s.config.driver = {driver.at("amplitude").number(), omega / kTwoPi, driver.at("phase_radians").number(0)};
    if (const auto b = s.config.parameters.find("bias_torque_n_m"); b != s.config.parameters.end() && b->second != 0)
        throw std::invalid_argument("flip curves: the validated flip curves have no bias torque term; use certify_flips");
    s.system = c::createSystem(s.config);
    const double L = s.config.parameters.at("length_m"), m = s.config.parameters.at("mass_kg"), inertia = m * L * L;
    s.seedBeta = s.config.parameters.at("damping_n_m_s") / inertia;
    s.curve.a = s.config.parameters.at("gravity_m_s2") / L;
    s.curve.kappa = 1 / inertia;
    s.curve.omega = omega;
    s.curve.phase = s.config.driver.phaseRadians;
    s.curve.stepsPerPeriod = std::size_t(request.at("validated_steps_per_period").number(jobDefault("flip-curves.validated_steps_per_period")));
    s.curve.order = std::size_t(request.at("taylor_order").number(jobDefault("flip-curves.taylor_order")));
    s.curve.segments = std::size_t(request.at("segments").number(jobDefault("flip-curves.segments")));
    s.settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("flip-curves.steps_per_period")));
    for (const auto& a : request.at("angle_components").array()) s.settings.angles.push_back(std::size_t(a.number()));
    const auto& range = request.at("damping_range").array();
    s.lo = range.at(0).number();
    s.hi = range.at(1).number();
    if (!(s.lo < s.hi)) throw std::invalid_argument("flip curves: damping_range must be increasing");
    std::vector<double> start;
    for (const auto& x : request.at("initial_state").array()) start.push_back(x.number());
    const auto& amplitudes = request.at("amplitude_range").array();
    c::FlipCascadeOptions options;
    options.amplitudeStart = amplitudes.at(0).number();
    options.amplitudeEnd = amplitudes.at(1).number();
    options.initialStep = request.at("initial_step").number(0);
    options.levels = levels;
    options.settlePeriods = std::size_t(request.at("settle_periods").number(jobDefault("flip-curves.settle_periods")));
    s.flips = c::flipCascade(*s.system, s.config.driver, s.settings, start, options);
    if (s.flips.size() < levels) throw std::runtime_error("flip curves: the numerical cascade found fewer levels than asked");
    return s;
}

// The flip point of level k (1-based) at the seed damping, from the numerical cascade.
c::FlipPoint seedPoint(const Setup& s, std::size_t k) {
    const auto& f = s.flips[k - 1];
    c::FlipPoint p;
    for (const auto& x : f.orbit.points) p.points.push_back({x[0], x[1]});
    p.amplitude = f.amplitude;
    p.winding.assign(f.period, 0);
    auto d = s.config.driver;
    d.amplitude = f.amplitude;
    const auto last = c::stroboscopicMap(*s.system, d, s.settings, f.orbit.points.back());
    p.winding.back() = int(std::lround((last[0] - f.orbit.points.front()[0]) / kTwoPi));
    return p;
}

std::size_t continuationSteps(const json::Value& request, double from, double to) {
    return std::max<std::size_t>(1, std::size_t(std::ceil(std::abs(to - from) * request.at("continuation_steps").number(jobDefault("flip-curves.continuation_steps")) / 0.1)));
}

json::Value flipBoxJson(const c::FlipBoxCertificate& b, double gammaScale) {
    return json::Value::Object{
        {"beta", json::Value::Array{b.betaLow, b.betaHigh}}, {"proved", b.proved}, {"krawczyk", b.krawczyk},
        {"minimal_period", b.minimalPeriod}, {"beta0", b.beta0}, {"amplitude0", b.amplitude0}, {"slope", b.slope},
        {"offset", interval(b.offset)}, {"amplitude_hull", interval(b.amplitudeHull)},
        {"gamma_hull", interval(b.amplitudeHull * Interval(gammaScale))},
        {"amplitude_low", interval(b.amplitudeLow)}, {"amplitude_high", interval(b.amplitudeHigh)},
        {"crossing", double(b.crossing)}, {"normal_form", interval(b.normalForm)}, {"nondegenerate", b.nondegenerate},
        {"contraction", b.contraction}, {"radius", b.radius}, {"inflations", double(b.inflations)}, {"seconds", b.seconds}};
}

json::Value certifyFlipCurves(const json::Value& request) {
    std::vector<std::size_t> levels;
    for (const auto& l : request.at("levels").array()) {
        const double level = l.number();
        if (!(level >= 1 && level <= 8 && level == std::floor(level)))
            throw std::invalid_argument("certify_flip_curves: levels must be integers in 1..8");
        levels.push_back(static_cast<std::size_t>(level));
    }
    if (levels.empty()) levels = {1};
    const std::size_t top = *std::max_element(levels.begin(), levels.end());
    const Setup s = setup(request, top);
    c::FlipCoverOptions o;
    o.initialWidth = request.at("initial_width").number(jobDefault("flip-curves.initial_width"));
    o.minimumWidth = request.at("minimum_width").number(jobDefault("flip-curves.minimum_width"));
    o.maxBoxes = std::size_t(request.at("max_boxes").number(jobDefault("flip-curves.max_boxes")));
    o.normalForm = request.at("normal_form").boolean(true);
    const bool includeLinks = request.at("include_link_witnesses").boolean(false);
    const std::size_t threads = std::clamp<std::size_t>(std::size_t(request.at("threads").number(jobDefault("flip-curves.threads"))), 1, 2);
    std::vector<c::FlipCurveCover> covers(levels.size());
    std::vector<std::string> errors(levels.size());
    std::vector<double> seedResidual(levels.size());
    std::vector<json::Value::Array> winding(levels.size());
    auto run = [&](std::size_t i) {
        try {
            const auto p0 = c::refineFlipPoint(s.curve, s.seedBeta, c::subdivideFlipPoint(s.curve, s.seedBeta, seedPoint(s, levels[i])), 4,
                                                &seedResidual[i]);
            const auto start = c::continueFlipPoint(s.curve, s.seedBeta, s.lo, p0, continuationSteps(request, s.seedBeta, s.lo));
            if (includeLinks)
                for (int turn : start.winding) winding[i].emplace_back(double(turn));
            covers[i] = c::coverFlipCurve(s.curve, s.lo, s.hi, start, o);
        } catch (const std::exception& e) { errors[i] = e.what(); }
    };
    for (std::size_t first = 0; first < levels.size(); first += threads) {
        std::vector<std::thread> pool;
        for (std::size_t i = first; i < std::min(levels.size(), first + threads); ++i) pool.emplace_back(run, i);
        for (auto& t : pool) t.join();
    }
    const double gammaScale = s.curve.kappa / s.curve.a;
    json::Value::Array rows;
    for (std::size_t i = 0; i < levels.size(); ++i) {
        const auto& cv = covers[i];
        json::Value::Array boxes;
        std::size_t nondegenerate = 0, crossings = 0;
        double maxWidth = 0, slowest = 0;
        for (const auto& b : cv.boxes) {
            boxes.push_back(flipBoxJson(b, gammaScale));
            nondegenerate += b.nondegenerate;
            crossings += b.crossing == -1;
            maxWidth = std::max(maxWidth, b.amplitudeHull.hi - b.amplitudeHull.lo);
            slowest = std::max(slowest, b.seconds);
        }
        json::Value::Object row{
            {"level", double(levels[i])}, {"period", double(std::size_t(1) << (levels[i] - 1))},
            {"seed_amplitude", s.flips[levels[i] - 1].amplitude}, {"seed_residual", seedResidual[i]},
            {"error", errors[i]}, {"complete", cv.complete}, {"reached", cv.reached}, {"boxes_count", double(cv.boxes.size())},
            {"failures", double(cv.failures)}, {"nondegenerate_boxes", double(nondegenerate)},
            {"decreasing_crossings", double(crossings)}, {"max_tube_width_amplitude", maxWidth},
            {"slowest_box_seconds", slowest}, {"seconds", cv.seconds}, {"boxes", std::move(boxes)}};
        if (includeLinks && !cv.boxes.empty()) {
            row.emplace("link_witnesses", json::Value::Object{
                {"lower", endpoint(cv.boxes.front(), false)}, {"upper", endpoint(cv.boxes.back(), true)},
                {"winding", std::move(winding[i])}});
        }
        rows.emplace_back(std::move(row));
    }
    return json::Value::Object{{"schema", "dynsyslab.certified-flip-curves/v1"},
                               {"equation", "theta'' + beta theta' + a sin theta = kappa A cos(omega t + phi); gamma = kappa A / a"},
                               {"a", s.curve.a}, {"kappa", s.curve.kappa}, {"omega", s.curve.omega}, {"seed_beta", s.seedBeta},
                               {"damping_range", json::Value::Array{s.lo, s.hi}},
                               {"validated_steps_per_period", double(s.curve.stepsPerPeriod)}, {"taylor_order", double(s.curve.order)},
                               {"segments", double(s.curve.segments)}, {"levels", rows},
                               {"assumption", "library sin, cos and exp accurate to 4 ulps (numerics/Interval.hpp)"}};
}

json::Value certifyHillFlip(const json::Value& request) {
    const Setup s = setup(request, 1);
    c::HillFlipSettings hs;
    hs.a = s.curve.a;
    hs.kappa = s.curve.kappa;
    if (s.curve.omega != 1 || s.curve.phase != 0) throw std::invalid_argument("certify_hill_flip: needs omega = 1 and phase 0");
    hs.harmonics = int(request.at("harmonics").number(jobDefault("flip-curves.harmonics")));
    hs.rho = request.at("rho").number(jobDefault("flip-curves.rho"));
    hs.modelDegree = int(request.at("model_degree").number(0));
    hs.expTerms = int(request.at("exp_terms").number(jobDefault("flip-curves.exp_terms")));
    // Samples theta(t_k), t_k = 2 pi k / M, of the period-1 orbit at the flip: the shooting flip point (refined at the seed
    // damping) carried forward by the validated integrator's midpoints.
    const std::size_t M = std::max<std::size_t>(8, std::size_t(request.at("samples").number(jobDefault("flip-curves.samples"))));
    c::FlipCurveSettings one = s.curve;
    one.segments = 1;
    const auto fp = c::refineFlipPoint(one, s.seedBeta, seedPoint(s, 1), 4);
    std::vector<double> samples(M);
    for (std::size_t k = 0; k < M; ++k) {
        c::OscillatorBox o = c::segmentBox(one, Interval(s.seedBeta), Interval(fp.amplitude), 0);
        o.stepsPerPeriod = M;
        o.steps = k;
        double x = fp.points[0][0];
        if (k > 0) x = c::enclosePeriodJet(o, c::LohnerSet::box({Interval(fp.points[0][0]), Interval(fp.points[0][1])}), 2, 1).image.hull()[0].mid();
        if (k > 0) x -= kTwoPi * std::round((x - samples[k - 1]) / kTwoPi);
        samples[k] = x;
    }
    const auto started = std::chrono::steady_clock::now();
    auto seed = c::hillFlipSeed(hs, s.seedBeta, c::fourierFromSamples(samples, hs.harmonics), fp.amplitude);
    double residual = 0;
    seed = c::refineHillFlip(hs, s.seedBeta, seed, 2, &residual);
    const auto start = c::continueHillFlip(hs, s.seedBeta, s.lo, seed, continuationSteps(request, s.seedBeta, s.lo));
    const auto cover = c::coverHillFlip(hs, s.lo, s.hi, start, request.at("initial_width").number(jobDefault("flip-curves.initial_width")),
                                        request.at("minimum_width").number(jobDefault("flip-curves.minimum_width")), std::size_t(request.at("max_boxes").number(jobDefault("flip-curves.max_boxes"))));
    const double gammaScale = s.curve.kappa / s.curve.a;
    const bool compare = request.at("compare_with_taylor").boolean(true);
    json::Value::Array boxes;
    std::size_t same = 0;
    double maxWidth = 0;
    for (const auto& b : cover.boxes) {
        json::Value::Object row{
            {"beta", json::Value::Array{b.betaLow, b.betaHigh}}, {"proved", b.proved}, {"beta0", b.beta0},
            {"amplitude0", b.amplitude0}, {"slope", b.slope}, {"radius", b.radius},
            {"amplitude_hull", interval(b.amplitudeHull)}, {"gamma_hull", interval(b.amplitudeHull * Interval(gammaScale))},
            {"y0", b.y0}, {"z0", b.z0}, {"z", b.zTotal}, {"state0", json::Value::Array{interval(b.state[0]), interval(b.state[1])}},
            {"seconds", b.seconds}};
        maxWidth = std::max(maxWidth, b.amplitudeHull.hi - b.amplitudeHull.lo);
        if (compare) {
            // A Taylor-model certificate at b0 whose uniqueness box contains the Fourier enclosure: the same flip point.
            bool agree = false;
            try {
                c::FlipPoint taylorGuess{{{b.state[0].mid(), b.state[1].mid()}}, b.amplitude0, {0}};
                // A single shooting segment makes the Fourier enclosure a box in all
                // the unknowns of the Taylor problem, including the amplitude.
                const auto p = c::refineFlipPoint(one, b.beta0, taylorGuess, 4);
                const auto t = c::flipTangent(one, b.beta0, p);
                const Interval amp = Interval(b.amplitude0) + Interval(-b.radius, b.radius);
                const std::vector<double> radius{
                    numerics::roundUp(1.05 * (b.state[0] - Interval(p.points[0][0])).mag()),
                    numerics::roundUp(1.05 * (b.state[1] - Interval(p.points[0][1])).mag()),
                    numerics::roundUp(1.05 * (amp - Interval(p.amplitude)).mag())};
                const auto tc = c::certifyFlipBox(one, Interval(b.beta0), p, t, radius, 8, false);
                agree = tc.proved && numerics::interiorSubset(b.state[0], tc.boxesLow[0][0]) &&
                        numerics::interiorSubset(b.state[1], tc.boxesLow[0][1]) && numerics::interiorSubset(amp, tc.amplitudeBoxLow);
                row["taylor_box"] = json::Value::Array{interval(tc.boxesLow[0][0]), interval(tc.boxesLow[0][1]), interval(tc.amplitudeBoxLow)};
                row["taylor_seconds"] = tc.seconds;
            } catch (const std::exception& e) { row["taylor_error"] = std::string(e.what()); }
            row["same_flip_as_taylor"] = agree;
            same += agree;
        }
        boxes.push_back(row);
    }
    return json::Value::Object{
        {"schema", "dynsyslab.certified-hill-flip/v1"},
        {"equation", "theta'' + beta theta' + a sin theta = kappa A cos t; u'' + beta u' + a cos(theta) u = 0, u antiperiodic"},
        {"a", hs.a}, {"kappa", hs.kappa}, {"harmonics", double(hs.harmonics)}, {"rho", hs.rho}, {"seed_beta", s.seedBeta},
        {"seed_residual", residual}, {"damping_range", json::Value::Array{s.lo, s.hi}}, {"complete", cover.complete},
        {"reached", cover.reached}, {"boxes_count", double(cover.boxes.size())}, {"failures", double(cover.failures)},
        {"max_tube_width_amplitude", maxWidth}, {"same_flip_boxes", double(same)},
        {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count()},
        {"cover_seconds", cover.seconds}, {"boxes", boxes},
        {"assumption", "library sin, cos and exp accurate to 4 ulps (numerics/Interval.hpp)"}};
}

}  // namespace

json::Value evaluateFlipCurvesQuery(const json::Value& request) {
    const auto& op = request.at("operation").string();
    if (op == "certify_flip_curves") return certifyFlipCurves(request);
    if (op == "certify_hill_flip") return certifyHillFlip(request);
    throw std::invalid_argument("flip curves: unknown operation " + op);
}

}  // namespace dynsyslab::workflow
