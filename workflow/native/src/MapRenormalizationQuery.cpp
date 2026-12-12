// Analytic query operations for period doubling in families of maps, in double-double arithmetic.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
//  "family":{"name":"logistic"|"quadratic"|"sine"|"quartic_quadratic"|"henon", "epsilon":0, "b":0},
//  "parameter_start":2.9, "parameter_step":0.01, "levels":16, "merges":10}
//   -> dynsyslab.map-cascade/v1: per flip the period, a_k (double and [hi, lo]), the orbit point and the other multiplier;
//      the Aitken accumulation a_inf; delta_k = (a_k - a_{k-1})/(a_{k+1} - a_k); the rescaled positions
//      s_k = (a_inf - a_k) delta^(k-1) / (a_inf - a_1); per merge (1D families) m_k, the landing point and the multiplier of
//      the period-2^(k-1) orbit it lands on; rho_k = (m_k - a_inf)/(a_inf - a_{k+1}) (core/MapCascade.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"renormalization_modes","terms":16,"modes":8,
//  "family":{...}, "parameter":"3.5699456718709449018420051513864989367638369115148323781079755299213628875001367775263210342163",
//  "levels":14}
//   -> dynsyslab.renormalization-modes/v1: alpha, the residual of g*, the leading eigenvalues of DR on even normalized maps,
//      the real modes with their kind (unstable, coordinate_change alpha^(-2m), nontrivial) and, when a family and its
//      accumulation parameter (a decimal string, read to double-double) are given, the coordinates c_j(k) of
//      g_k - g* along each mode for the renormalizations g_k = R^k f, and c_j(k) / lambda_j^k
//      (core/RenormalizationModes.hpp; Feigenbaum 1979, J. Stat. Phys. 21:669; Collet & Eckmann 1980).
// Numerical evidence, not certificates.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <dynsyslab/core/MapCascade.hpp>
#include <dynsyslab/core/RenormalizationModes.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using DD = dynsyslab::numerics::DoubleDouble;

namespace {
json::Value pair(DD v) { return json::Value::Array{v.hi, v.lo}; }

c::MapFamily familyOf(const json::Value& spec) {
    c::MapFamily f;
    f.kind = c::mapFamilyKind(spec.at("name").string());
    f.epsilon = spec.at("epsilon").number(0);
    f.b = spec.at("b").number(0);
    return f;
}
// The negative-sine family uses the paper's physical coordinates. The
// normalized sine family used for renormalization has a different parameter.
constexpr double shadowPi = 3.14159265358979323846;

enum class ShadowMapKind { Logistic, Myrberg, NegativeSine };

ShadowMapKind shadowMapKind(const std::string& name) {
    if (name == "myrberg") return ShadowMapKind::Myrberg;
    if (name == "negative_sine") return ShadowMapKind::NegativeSine;
    if (name == "logistic") return ShadowMapKind::Logistic;
    throw std::invalid_argument("Map shadow curves support logistic, myrberg, and negative_sine");
}

double shadowStep(ShadowMapKind map, double parameter, double x) {
    switch (map) {
        case ShadowMapKind::Myrberg: return x * x + parameter;
        case ShadowMapKind::NegativeSine: return parameter * std::sin(x);
        case ShadowMapKind::Logistic: return parameter * x * (1 - x);
    }
    throw std::logic_error("Unknown shadow map");
}

double shadowDerivative(ShadowMapKind map, double parameter, double x) {
    switch (map) {
        case ShadowMapKind::Myrberg: return 2 * x;
        case ShadowMapKind::NegativeSine: return parameter * std::cos(x);
        case ShadowMapKind::Logistic: return parameter * (1 - 2 * x);
    }
    throw std::logic_error("Unknown shadow map");
}

struct ShadowOrbit {
    double value;
    double multiplier;
    double sensitivity;
};

ShadowOrbit shadowIterate(ShadowMapKind map, double parameter, double x, unsigned period) {
    double multiplier = 1, sensitivity = 0;
    for (unsigned n = 0; n < period; ++n) {
        const double derivative = shadowDerivative(map, parameter, x);
        const double parameterDerivative = map == ShadowMapKind::Myrberg ? 1
            : map == ShadowMapKind::NegativeSine ? std::sin(x) : x * (1 - x);
        multiplier *= derivative;
        sensitivity = derivative * sensitivity + parameterDerivative;
        x = shadowStep(map, parameter, x);
    }
    return {x, multiplier, sensitivity};
}

void appendShadowPreimages(ShadowMapKind map, double parameter, double y,
    double lo, double hi, std::vector<double>& roots) {
    const auto add = [&](double x) {
        if (x > lo && x < hi) roots.push_back(x);
    };
    switch (map) {
        case ShadowMapKind::Myrberg:
            if (y >= parameter) {
                const double r = std::sqrt(y - parameter);
                add(-r);
                add(r);
            }
            break;
        case ShadowMapKind::Logistic:
            if (parameter > 0 && y >= 0 && 4 * y <= parameter) {
                const double r = std::sqrt(1 - 4 * y / parameter);
                add((1 - r) / 2);
                add((1 + r) / 2);
            }
            break;
        case ShadowMapKind::NegativeSine:
            // The state interval is inside (-3π/2, 3π/2).
            if (parameter < 0 && std::abs(y) <= -parameter) {
                const double angle = std::asin(y / parameter);
                add(angle);
                add(shadowPi - angle);
                add(-shadowPi - angle);
            }
            break;
    }
}

template<class Function>
double shadowBisect(Function f, double a, double b) {
    const bool positive = f(a) > 0;
    for (unsigned n = 0; n < 49; ++n) {
        const double middle = (a + (b - a) / 2);
        const double value = f(middle);
        if (value == 0 || middle == a || middle == b) return middle;
        if ((value > 0) == positive) a = middle;
        else b = middle;
    }
    return (a + (b - a) / 2);
}

void uniqueShadowRoots(std::vector<double>& roots, double tolerance) {
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end(), [&](double a, double b) {
        return b - a <= tolerance;
    }), roots.end());
}

std::vector<double> shadowPeriodicRoots(ShadowMapKind map, double parameter, unsigned period,
    const std::vector<double>& cuts) {
    std::vector<double> roots;
    const auto evaluate = [&](double x) { return shadowIterate(map, parameter, x, period); };
    const auto residual = [&](double x) { return evaluate(x).value - x; };
    const auto slope = [&](double x) { return evaluate(x).multiplier - 1; };
    const auto bracket = [&](double a, double b, double fa, double fb) {
        constexpr double rootTolerance = 5e-13;
        if (std::abs(fa) <= rootTolerance) roots.push_back(a);
        if (std::abs(fb) <= rootTolerance) roots.push_back(b);
        if (std::abs(fa) > rootTolerance && std::abs(fb) > rootTolerance && (fa > 0) != (fb > 0))
            roots.push_back(shadowBisect(residual, a, b));
    };
    auto left = evaluate(cuts.front());
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        const double a = cuts[i - 1], b = cuts[i];
        const auto right = evaluate(b);
        if (std::min(left.value, right.value) <= b + 5e-13 && std::max(left.value, right.value) >= a - 5e-13) {
            double start = a, fs = left.value - a;
            if (right.value > left.value) {
                // Negative Schwarzian makes 1/sqrt((f^p)') convex on each
                // increasing branch. The set where (f^p)' exceeds one is
                // therefore a single interval. Isolate its edges so that
                // close root pairs around a fold are independently bracketed.
                double peak = (a + (b - a) / 2);
                if (left.multiplier > 1) peak = a;
                else if (right.multiplier > 1) peak = b;
                else if (slope(peak) <= 0) {
                    double l = a, r = b;
                    for (unsigned iteration = 0; iteration < 30; ++iteration) {
                        const double x = l + (r - l) / 3, y = r - (r - l) / 3;
                        if (slope(x) < slope(y)) l = x;
                        else r = y;
                    }
                    peak = (l + (r - l) / 2);
                }
                if (slope(peak) > 0) {
                    if (left.multiplier < 1) {
                        const double cut = shadowBisect(slope, a, peak), f = residual(cut);
                        bracket(start, cut, fs, f);
                        start = cut;
                        fs = f;
                    }
                    if (right.multiplier < 1) {
                        const double cut = shadowBisect(slope, peak, b), f = residual(cut);
                        bracket(start, cut, fs, f);
                        start = cut;
                        fs = f;
                    }
                }
            }
            bracket(start, b, fs, right.value - b);
        }
        left = right;
    }
    uniqueShadowRoots(roots, 2e-9);
    return roots;
}

}  // namespace

json::Value evaluateQCurvesQuery(const json::Value& request) {
    const auto& spec = request.at("family");
    const bool myrberg = spec.at("name").string() == "myrberg";
    const bool negativeSine = spec.at("name").string() == "negative_sine";
    const auto family = myrberg || negativeSine ? c::MapFamily{} : familyOf(spec);
    if (family.dimension() != 1)
        throw std::invalid_argument("q_curves requires a scalar map and its critical point");
    const double missing = std::numeric_limits<double>::quiet_NaN();
    const auto first = request.at("first").number(missing), last = request.at("last").number(missing);
    const auto points = request.at("points").number(801), iterates = request.at("iterates").number(6);
    if (!(last > first && std::isfinite(last - first)) || !(points >= 2 && points <= 8192)
        || points != std::floor(points) || !(iterates >= 1 && iterates <= 64) || iterates != std::floor(iterates))
        throw std::invalid_argument("q_curves needs finite increasing bounds, 2–8,192 points, and 1–64 iterates");
    const auto count = static_cast<std::size_t>(points);
    const auto steps = static_cast<std::size_t>(iterates);
    const double critical = negativeSine ? shadowPi / 2 : myrberg ? 0.0 : family.criticalPoint();
    std::vector<json::Value::Array> values(steps);
    json::Value::Array x;
    for (std::size_t i = 0; i < count; ++i) {
        const double parameter = i + 1 == count ? last : first + (last - first) * (double(i) / (count - 1));
        x.emplace_back(parameter);
        DD state(critical);
        for (auto& series : values) {
            if (std::isfinite(state.toDouble())) {
                if (negativeSine) state = DD(shadowStep(ShadowMapKind::NegativeSine, parameter, state.toDouble()));
                else if (myrberg) state = state * state + DD(parameter);
                else state = c::mapStep(family, {state}, DD(parameter)).front();
            }
            if (std::isfinite(state.toDouble())) series.emplace_back(state.toDouble());
            else series.emplace_back();  // escaped the representable range: leave a plot gap
        }
    }
    json::Value::Array reflected;
    json::Value::Array curves;
    for (std::size_t i = 0; i < steps; ++i) {
        if (negativeSine) {
            json::Value::Array y;
            y.reserve(count);
            for (const auto& value : values[i])
                y.emplace_back(value.isNull() ? json::Value{} : json::Value{-value.number()});
            reflected.emplace_back(json::Value::Object{{"label", "K" + std::to_string(i + 1)}, {"y", std::move(y)}});
        }
        curves.emplace_back(json::Value::Object{{"label", "Q" + std::to_string(i + 1)}, {"y", std::move(values[i])}});
    }
    for (auto& series : reflected) curves.push_back(std::move(series));
    json::Value::Object result{{"schema", "dynsyslab.sweep-curves/v1"}, {"settings_key", request.at("settings_key")},
        {"kind", "q_curves"}, {"family", spec}, {"critical_point", critical}, {"x", std::move(x)}, {"curves", std::move(curves)}};
    if (negativeSine) result["critical_points"] = json::Value::Array{critical, -critical};
    return result;
}

json::Value evaluateMapPCurvesQuery(const json::Value& request) {
    const auto& family = request.at("family");
    const auto map = shadowMapKind(family.at("name").string());
    const bool myrberg = map == ShadowMapKind::Myrberg;
    const bool negativeSine = map == ShadowMapKind::NegativeSine;
    const auto missing = std::numeric_limits<double>::quiet_NaN();
    const double first = request.at("first").number(missing), last = request.at("last").number(missing);
    const double count = request.at("points").number(241), order = request.at("max_period").number(6);
    const auto& requestedPeriods = request.at("periods").array();
    const double stateFirst = request.at("state_first").number(-std::numeric_limits<double>::infinity());
    const double stateLast = request.at("state_last").number(std::numeric_limits<double>::infinity());
    const double cells = request.at("state_cells").number(4096);
    if (!(first < last && (negativeSine ? first > -1.5 * shadowPi : first >= (myrberg ? -2.3 : 0))
          && last <= (negativeSine ? 0 : myrberg ? 0.25 : 4))
        || !(count >= 2 && count <= 2048) || count != std::floor(count)
        || (requestedPeriods.empty() && (!(order >= 1 && order <= 12) || order != std::floor(order)))
        || !(stateFirst < stateLast)
        || !(cells >= 128 && cells <= 16384) || cells != std::floor(cells))
        throw std::invalid_argument("Invalid map P-curve parameter range, point count, period, or state grid");
    std::vector<unsigned> selectedPeriods;
    if (requestedPeriods.empty()) {
        for (unsigned period = 1; period <= static_cast<unsigned>(order); ++period)
            selectedPeriods.push_back(period);
    } else {
        for (const auto& item : requestedPeriods) {
            const double period = item.number();
            if (!(period >= 1 && period <= 20) || period != std::floor(period))
                throw std::invalid_argument("Explicit map P-curve periods must be integers from 1 through 20");
            selectedPeriods.push_back(static_cast<unsigned>(period));
        }
        std::sort(selectedPeriods.begin(), selectedPeriods.end());
        selectedPeriods.erase(std::unique(selectedPeriods.begin(), selectedPeriods.end()), selectedPeriods.end());
    }
    const auto maximum = selectedPeriods.back();
    if (maximum > 12 && (count > 1201 || !std::isfinite(stateFirst) || !std::isfinite(stateLast)))
        throw std::invalid_argument("Periods above 12 require a finite state window and at most 1,201 parameter columns");
    const auto steps = static_cast<unsigned>(count);
    struct Trace {
        unsigned period;
        double lastRoot, lastSlope;
        json::Value::Array x, y, radius, multiplier;
    };
    std::vector<Trace> traces;
    std::vector<std::vector<std::size_t>> active(maximum + 1);
    for (unsigned column = 0; column < steps; ++column) {
        const auto parameter = column + 1 == steps ? last : first + (last - first) * (double(column) / (steps - 1));
        const double myrbergBound = myrberg ? 0.5 + std::sqrt(0.25 - parameter) : 0;
        const double lo = negativeSine ? parameter : myrberg ? -myrbergBound : 0.0;
        const double hi = negativeSine ? -parameter : myrberg ? myrbergBound : 1.0;
        std::vector<double> frontier;
        if (negativeSine && hi > shadowPi / 2)
            frontier = {-shadowPi / 2, shadowPi / 2};
        if (myrberg) frontier = {0};
        if (map == ShadowMapKind::Logistic) frontier = {0.5};
        const double visibleLo = std::max(lo, stateFirst), visibleHi = std::min(hi, stateLast);
        if (!(visibleLo < visibleHi)) {
            for (auto& tracesAtPeriod : active) tracesAtPeriod.clear();
            continue;
        }
        std::vector<double> cuts{visibleLo, visibleHi};
        const auto residual = [&](double x, unsigned period) {
            return shadowIterate(map, parameter, x, period).value - x;
        };
        for (unsigned period = 1; period <= maximum; ++period) {
            for (double point : frontier)
                if (point > visibleLo && point < visibleHi) cuts.push_back(point);
            if (period < maximum) {
                std::vector<double> next;
                for (double y : frontier) appendShadowPreimages(map, parameter, y, lo, hi, next);
                uniqueShadowRoots(next, 1e-14);
                frontier = std::move(next);
            }
            if (!std::binary_search(selectedPeriods.begin(), selectedPeriods.end(), period)) continue;
            uniqueShadowRoots(cuts, 1e-14);
            auto roots = shadowPeriodicRoots(map, parameter, period, cuts);
            roots.erase(std::remove_if(roots.begin(), roots.end(), [&](double x) {
                for (unsigned p = 1; p < period; ++p)
                    if (period % p == 0 && std::abs(residual(x, p)) < 1e-8) return true;
                return false;
            }), roots.end());
            // Estimate each branch's tangent by implicit differentiation.
            // Root counts can change between columns. Reject links that
            // would cross the space between unrelated branches.
            std::vector<std::size_t> next;
            std::size_t cursor = 0;
            const double delta = (last - first) / (steps - 1);
            const auto& previous = active[period];
            for (const double root : roots) {
                const auto orbit = shadowIterate(map, parameter, root, period);
                const double slope = orbit.sensitivity / (1 - orbit.multiplier);
                while (cursor + 1 < previous.size() &&
                    std::abs(traces[previous[cursor + 1]].lastRoot - root) < std::abs(traces[previous[cursor]].lastRoot - root))
                    ++cursor;
                std::size_t index = traces.size();
                if (cursor < previous.size()) {
                    const auto& prior = traces[previous[cursor]];
                    const double change = root - prior.lastRoot;
                    if (std::isfinite(slope) && std::isfinite(prior.lastSlope)) {
                        const double predicted = delta * (prior.lastSlope + slope) / 2;
                        const double error = std::abs(change - predicted);
                        const double budget = 2e-8 * (hi - lo) + delta * (0.03 + 0.35 * std::abs(slope - prior.lastSlope));
                        if (std::abs(change) < (hi - lo) * 0.025 && error < budget)
                            index = previous[cursor++];
                    }
                }
                if (index == traces.size()) traces.push_back({period, root, slope, {}, {}, {}, {}});
                auto& trace = traces[index];
                const double multiplier = orbit.multiplier;
                trace.lastRoot = root;
                trace.lastSlope = slope;
                trace.x.emplace_back(parameter);
                trace.y.emplace_back(root);
                trace.radius.emplace_back(std::abs(multiplier));
                trace.multiplier.emplace_back(multiplier);
                next.push_back(index);
            }
            active[period] = std::move(next);
        }
    }
    json::Value::Array curves;
    for (auto& trace : traces) {
        if (trace.x.size() < 2) continue;
        curves.emplace_back(json::Value::Object{{"label", "P" + std::to_string(trace.period)}, {"period", double(trace.period)},
            {"x", std::move(trace.x)}, {"y", std::move(trace.y)}, {"spectral_radius", std::move(trace.radius)},
            {"multiplier", std::move(trace.multiplier)}});
    }
    return json::Value::Object{{"schema", "dynsyslab.sweep-curves/v1"}, {"kind", "map_p_curves"},
        {"settings_key", request.at("settings_key")}, {"family", family}, {"curves", std::move(curves)},
        {"method", "critical preimage partitions with stationary-point bracketing; links can break at unresolved folds"}};
}

json::Value evaluateMapShadowCurvesQuery(const json::Value& request) {
    auto p = evaluateMapPCurvesQuery(request);
    auto q = evaluateQCurvesQuery(request);
    const auto map = shadowMapKind(request.at("family").at("name").string());
    const auto burnIn = request.at("orbit_transient").number(600);
    const auto retained = request.at("orbit_samples").number(64);
    const double seed = request.at("orbit_initial").number(q.at("critical_point").number());
    if (!(burnIn >= 0 && burnIn <= 100000 && std::floor(burnIn) == burnIn)
        || !(retained >= 1 && retained <= 512 && std::floor(retained) == retained) || !std::isfinite(seed))
        throw std::invalid_argument("Invalid map shadow orbit seed, transient, or sample count");
    json::Value::Array samples;
    for (const auto& parameter : q.at("x").array()) {
        const auto a = parameter.number();
        double x = seed;
        json::Value::Array orbit;
        for (unsigned n = 0; n < static_cast<unsigned>(burnIn + retained); ++n) {
            if (std::isfinite(x)) x = shadowStep(map, a, x);
            if (n >= static_cast<unsigned>(burnIn))
                orbit.emplace_back(std::isfinite(x) ? json::Value{x} : json::Value{});
        }
        samples.emplace_back(std::move(orbit));
    }
    return json::Value::Object{{"schema", "dynsyslab.map-shadow-curves/v1"}, {"family", request.at("family")},
        {"p_curves", std::move(p)}, {"q_curves", std::move(q)}, {"samples", std::move(samples)}};
}

json::Value evaluateMapCascadeQuery(const json::Value& request) {
    const auto family = familyOf(request.at("family"));
    c::MapCascadeOptions o;
    o.parameterStart = request.at("parameter_start").number();
    o.parameterStep = request.at("parameter_step").number();
    o.levels = std::size_t(request.at("levels").number(12));
    o.merges = std::size_t(request.at("merges").number(0));
    const auto r = c::mapCascade(family, o);
    const DD delta = c::feigenbaumDelta();
    json::Value::Array flips, merges, deltas, s, rho;
    for (const auto& f : r.flips) {
        json::Value::Array point;
        for (const auto& v : f.point) point.emplace_back(v.toDouble());
        json::Value::Object row{{"period", double(f.period)}, {"parameter", f.parameter.toDouble()},
                                {"parameter_dd", pair(f.parameter)}, {"point", point}, {"residual", f.residual}};
        if (std::isfinite(f.otherMultiplier)) row["other_multiplier"] = f.otherMultiplier;
        flips.push_back(row);
    }
    const std::size_t n = r.flips.size();
    for (std::size_t k = 1; k + 1 < n; ++k) {
        const DD d = (r.flips[k].parameter - r.flips[k - 1].parameter) / (r.flips[k + 1].parameter - r.flips[k].parameter);
        deltas.push_back(json::Value::Object{{"value", d.toDouble()}, {"minus_delta", (d - delta).toDouble()}});
    }
    if (n >= 3) {
        DD scale(1);
        for (std::size_t k = 0; k < n; ++k) {
            s.emplace_back(((r.accumulation - r.flips[k].parameter) * scale / (r.accumulation - r.flips[0].parameter)).toDouble());
            scale *= delta;
        }
    }
    for (std::size_t k = 0; k < r.merges.size(); ++k) {
        const auto& m = r.merges[k];
        merges.push_back(json::Value::Object{{"bands", double(m.bands)}, {"parameter", m.parameter.toDouble()},
                                             {"parameter_dd", pair(m.parameter)}, {"landing", m.landing.toDouble()},
                                             {"orbit_multiplier", m.orbitMultiplier}, {"residual", m.residual}});
        if (k + 1 < n) rho.emplace_back(((m.parameter - r.accumulation) / (r.accumulation - r.flips[k + 1].parameter)).toDouble());
    }
    return json::Value::Object{{"schema", "dynsyslab.map-cascade/v1"},
                               {"family", request.at("family")},
                               {"flips", flips},
                               {"accumulation", r.accumulation.toDouble()},
                               {"accumulation_dd", pair(r.accumulation)},
                               {"delta_ratios", deltas},
                               {"s", s},
                               {"merges", merges},
                               {"rho", rho},
                               {"note", "double-double Newton continuation, not a certificate"}};
}

json::Value evaluateRenormalizationModesQuery(const json::Value& request) {
    const auto modes = c::renormalizationModes(std::size_t(request.at("terms").number(c::kDefaultRenormalizationModeTerms)),
                                               std::size_t(request.at("modes").number(8)));
    json::Value::Array eigenvalues, rows;
    for (std::size_t k = 0; k < modes.eigenvalues.size() && k < 24; ++k)
        eigenvalues.push_back(json::Value::Array{modes.eigenvalues[k].real(), modes.eigenvalues[k].imag()});
    for (const auto& m : modes.modes) {
        json::Value::Array right, left;
        for (const double v : m.right) right.emplace_back(v);
        for (const double v : m.left) left.emplace_back(v);
        json::Value::Object row{{"eigenvalue", m.eigenvalue}, {"kind", m.kind}, {"coordinate_residual", m.coordinateResidual},
                                {"right", right}, {"left", left}};
        if (m.kind == "coordinate_change") row["coordinate_order"] = double(m.coordinateOrder);
        rows.push_back(row);
    }
    json::Value::Object out{{"schema", "dynsyslab.renormalization-modes/v1"},
                            {"alpha", modes.fixedPoint.alpha},
                            {"fixed_point_residual", modes.fixedPoint.residual},
                            {"terms", double(modes.nodes.size() + 1)},
                            {"eigenvalues", eigenvalues},
                            {"modes", rows},
                            {"note", "collocation in Chebyshev polynomials of 2x^2-1; numerical, not a certificate"}};
    if (!request.at("family").isNull()) {
        const auto family = familyOf(request.at("family"));
        const DD a = c::parseDoubleDouble(request.at("parameter").string());
        const auto levels = std::size_t(request.at("levels").number(12));
        const auto samples = c::renormalizationSamples(family, a, levels, modes.nodes);
        json::Value::Array coordinates, scaled;
        for (std::size_t k = 0; k < samples.size(); ++k) {
            std::vector<double> g;
            for (const auto& v : samples[k]) g.push_back(v.toDouble());
            const auto cj = c::modeCoordinates(modes, g);
            json::Value::Array row, srow;
            for (std::size_t j = 0; j < cj.size(); ++j) {
                row.emplace_back(cj[j]);
                srow.emplace_back(cj[j] / std::pow(modes.modes[j].eigenvalue, double(k)));
            }
            coordinates.push_back(row);
            scaled.push_back(srow);
        }
        out["family"] = request.at("family");
        out["coordinates"] = coordinates;
        out["coordinates_over_lambda_power"] = scaled;
    }
    return out;
}

}  // namespace dynsyslab::workflow
