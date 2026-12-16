// Teaching figures of period-doubling renormalization. The numbers come from the cascade and operator
// modules (core/MapCascade.hpp, RenormalizationModes.hpp, FeigenbaumFixedPoint.hpp), which cite their
// sources: Feigenbaum 1978, 1979; Lanford, Bull. AMS 6 (1982) 427; Collet, Eckmann & Lanford 1980.
#include "GalleryCommon.hpp"

#include <dynsyslab/core/FeigenbaumFixedPoint.hpp>
#include <dynsyslab/core/MapCascade.hpp>
#include <dynsyslab/core/RenormalizationModes.hpp>

#include <algorithm>
#include <map>
#include <stdexcept>

namespace dynsyslab::core::gallery {
namespace {

struct Family {
    MapFamily map;
    double start, step, lo, hi, critical;
};
Family familyOf(const Spec& s) {
    const auto name = s.text("family", "logistic");
    Family f;
    f.map.kind = mapFamilyKind(name);
    f.map.b = s.number("b", 0);
    f.map.epsilon = s.number("epsilon", 0);
    f.critical = f.map.criticalPoint();
    if (name == "logistic") f.start = 2.8, f.step = 0.01, f.lo = 2.8, f.hi = 4;
    else if (name == "quadratic") f.start = 0.5, f.step = 0.01, f.lo = 0, f.hi = 2;
    else if (name == "sine") f.start = 0.7, f.step = 0.005, f.lo = 0.6, f.hi = 1;
    else if (name == "henon") f.start = 0.1, f.step = 0.01, f.lo = 0, f.hi = 1.4;
    else f.start = 0.5, f.step = 0.01, f.lo = 0, f.hi = 2;
    f.start = s.number("parameter_start", f.start);
    f.step = s.number("parameter_step", f.step);
    return f;
}

MapCascade cascadeOf(const Family& f, int levels, int merges) {
    MapCascadeOptions options;
    options.parameterStart = f.start;
    options.parameterStep = f.step;
    options.levels = std::size_t(levels);
    options.merges = std::size_t(merges);
    auto out = mapCascade(f.map, options);
    if (out.flips.size() < 4) throw std::runtime_error("the cascade was not found from this start");
    return out;
}

// The flips a_k, the ratios delta_k of successive gaps and the rescaled positions.
Figures feigenbaumRatios(const Spec& s) {
    const auto f = familyOf(s);
    const int levels = s.bounded("levels", 12, 4, 18);
    const auto cascade = cascadeOf(f, levels, 0);
    const auto& flips = cascade.flips;
    const double delta = feigenbaumDelta().toDouble(), accumulation = cascade.accumulation.toDouble();
    Numbers level, ratio, gapLevel, gap;
    std::vector<std::pair<std::string, std::string>> rows{{"period doubling at", "parameter aₖ     ratio δₖ"}};
    for (std::size_t k = 0; k < flips.size(); ++k) {
        std::string value = num(flips[k].parameter.toDouble(), 13);
        if (k > 0 && k + 1 < flips.size()) {
            const double d = (flips[k].parameter - flips[k - 1].parameter).toDouble()
                           / (flips[k + 1].parameter - flips[k].parameter).toDouble();
            level.push_back(double(k + 1)); ratio.push_back(d);
            value += "     " + num(d, 9);
        }
        rows.emplace_back(std::to_string(1 << k) + " → " + std::to_string(2 << k), value);
        gapLevel.push_back(double(k + 1));
        gap.push_back(std::abs((cascade.accumulation - flips[k].parameter).toDouble()));
    }
    rows.emplace_back("a∞", num(accumulation, 15));
    Plot ratios("The gap ratios converge to \\delta", "level k", "\\delta_k", "time");
    ratios.object["integer_x_ticks"] = true;
    ratios.add(Line("(a_k - a_{k-1}) / (a_{k+1} - a_k)", level, ratio, kBlue));
    ratios.add(Line("", level, ratio, kBlue).points());
    ratios.add(Line("\\delta = 4.669201609...", {level.front(), level.back()}, {delta, delta}, kRed).style("dash"));
    Plot gaps("The distance to the accumulation point", "level k", "|a_\\infty - a_k|", "time");
    gaps.object["value_scale"] = "log"; gaps.object["integer_x_ticks"] = true;
    Numbers law;
    for (const double k : gapLevel) law.push_back(gap.front() * std::pow(delta, 1 - k));
    gaps.add(Line("computed", gapLevel, gap, kBlue).points());
    gaps.add(Line("C \\delta^{-k}", gapLevel, law, kRed).style("dash"));
    Plot list("The flips", "", "");
    list.table(rows);
    return {ratios, gaps, list};
}

// g_k(x) = (f^{2^k}(c + L_k x) - c)/L_k at the accumulation point, converging to the fixed point g*.
Figures renormalizedIterates(const Spec& s) {
    const auto f = familyOf(s);
    if (f.map.dimension() != 1) throw std::invalid_argument("renormalized iterates need a one-dimensional family");
    const int levels = s.bounded("levels", 5, 1, 9);
    const auto cascade = cascadeOf(f, 14, 0);
    const auto x = linspace(-1, 1, 401);
    const auto offsets = s.list("offsets", {0});
    const auto fixed = feigenbaumFixedPoint(24);
    Figures out;
    const double delta = feigenbaumDelta().toDouble();
    for (const double offset : offsets) {
        // offset s moves along the unstable direction: a = a_inf + s (a_1 - a_inf) delta^-k at level k.
        Plot p(offset == 0 ? "g_k = rescaled f^{2^k} at the accumulation point" : "Renormalizations at s = " + num(offset),
               "x", "g_k(x)");
        p.square();
        for (int k = 0; k <= levels; ++k) {
            const double a = cascade.accumulation.toDouble()
                + offset * (cascade.flips.front().parameter - cascade.accumulation).toDouble() * std::pow(delta, -k);
            const auto samples = renormalizationSamples(f.map, offset == 0 ? cascade.accumulation : DoubleDouble(a),
                                                        std::size_t(k), x);
            Numbers y;
            for (const auto& v : samples.back()) y.push_back(v.toDouble());
            p.add(Line("k = " + std::to_string(k), x, y, cycleColor(std::size_t(k))).width(1.4));
        }
        if (offset == 0) {
            Numbers y;
            for (const double v : x) y.push_back(evaluateEvenChebyshev(fixed.coefficients, v));
            p.add(Line("g^* (fixed point)", x, y, kInk).style("dash").width(2.4));
        }
        out.push_back(p);
    }
    return out;
}

// How far g_k is from g*: the max norm, with the rate of the leading irrelevant eigenvalue.
Figures renormalizationError(const Spec& s) {
    const int levels = s.bounded("levels", 8, 2, 10);
    const auto x = linspace(0, 1, 101);
    const auto fixed = feigenbaumFixedPoint(24);
    Plot p(s.text("title", "Different families, one limit"), "level k", "max |g_k - g^*|", "time");
    p.object["value_scale"] = "log"; p.object["integer_x_ticks"] = true;
    std::size_t index = 0;
    auto names = s.strings("families");
    if (names.empty()) names = {"logistic", "sine", "quadratic"};
    for (const auto& name : names) {
        const Value single = Object{{"family", name}};
        const auto f = familyOf(Spec(single));
        const auto cascade = cascadeOf(f, 14, 0);
        const auto samples = renormalizationSamples(f.map, cascade.accumulation, std::size_t(levels), x);
        Numbers k, error;
        for (std::size_t level = 0; level < samples.size(); ++level) {
            double worst = 0;
            for (std::size_t i = 0; i < x.size(); ++i)
                worst = std::max(worst, std::abs(samples[level][i].toDouble()
                                                 - evaluateEvenChebyshev(fixed.coefficients, x[i])));
            k.push_back(double(level)); error.push_back(worst);
        }
        const auto color = cycleColor(index++);
        p.add(Line(name, k, error, color));
        p.add(Line("", k, error, color).points());
    }
    return {p};
}

// g*, its functional equation g(x) = alpha g(g(x/alpha)) and alpha.
Figures fixedPoint(const Spec&) {
    const auto fixed = feigenbaumFixedPoint(24);
    const auto g = [&](double v) { return evaluateEvenChebyshev(fixed.coefficients, v); };
    const double alpha = 1 / g(1);
    const auto x = linspace(-1, 1, 601);
    Numbers y, twice, rescaled, error;
    for (const double v : x) {
        y.push_back(g(v)); twice.push_back(g(g(v)));
        rescaled.push_back(alpha * g(g(v / alpha)));
        error.push_back(rescaled.back() - y.back());
    }
    Plot p("The fixed point: doubling, then zooming, returns g", "x", "y");
    p.square();
    p.add(Line("g(x)", x, y, kBlue).width(4));
    p.add(Line("g(g(x))", x, twice, kGrey));
    p.add(Line("\\alpha g(g(x/\\alpha))", x, rescaled, kRed).style("dash").width(2));
    const double edge = 1 / std::abs(alpha);
    p.add(Line("box |x| \\leq 1/|\\alpha|", {-edge, edge, edge, -edge, -edge},
               {g(g(0)) - edge, g(g(0)) - edge, g(g(0)) + edge, g(g(0)) + edge, g(g(0)) - edge}, kGold));
    p.note("\\alpha = 1/g(1) = " + num(alpha, 11));
    p.note("g(x) \\approx 1 - 1.52763 x^2 + 0.104815 x^4");
    Plot e("The functional equation holds to rounding", "x", "\\alpha g(g(x/\\alpha)) - g(x)", "time");
    e.add(Line("residual", x, error, kRed));
    return {p, e};
}

// The linearization DR at g*: its eigenvalues and eigenfunctions.
Figures renormalizationModesFigure(const Spec& s) {
    const auto modes = renormalizationModes(16, std::size_t(s.bounded("modes", 6, 2, 10)));
    Plot plane("Eigenvalues of DR at g^*", "Re \\lambda", "Im \\lambda");
    plane.square();
    Numbers cx, cy;
    for (const double t : linspace(0, 2 * kPi, 361)) { cx.push_back(std::cos(t)); cy.push_back(std::sin(t)); }
    plane.add(Line("unit circle", cx, cy, kGrey).style("dash"));
    std::map<std::string, std::pair<Numbers, Numbers>> byKind;
    for (const auto& mode : modes.modes) {
        byKind[mode.kind].first.push_back(mode.eigenvalue); byKind[mode.kind].second.push_back(0);
    }
    for (const auto& [kind, points] : byKind)
        plane.add(Line(kind == "coordinate_change" ? "change of coordinates \\alpha^{-2m}" : kind, points.first,
                       points.second, kind == "unstable" ? kRed : kind == "nontrivial" ? kBlue : kGold)
                      .points(kind == "coordinate_change" ? "open-circle" : ""));
    plane.range(-1.6, 5.2, -3.4, 3.4);
    plane.label(modes.modes.front().eigenvalue - 0.5, 0.25, "\\delta");
    Plot functions("Eigenfunctions h(x): how g deforms in each direction", "x", "h(x)", "time");
    const auto x = linspace(0, 1, 301);
    const std::size_t terms = modes.modes.front().right.size();
    std::size_t index = 0;
    for (const auto& mode : modes.modes) {
        if (index >= std::size_t(s.bounded("functions", 4, 1, 10))) break;
        Numbers y;
        for (const double v : x) {
            const double t = 2 * v * v - 1;
            double sum = 0;
            for (std::size_t j = 0; j < terms; ++j)
                sum += mode.right[j] * (std::cos((j + 1) * std::acos(std::clamp(t, -1.0, 1.0)))
                                        - std::cos((j + 1) * kPi));
            y.push_back(sum);
        }
        functions.add(Line("\\lambda = " + num(mode.eigenvalue, 6), x, y, cycleColor(index++)));
    }
    return {plane, functions};
}

// The band merges m_k descending on the accumulation point from the chaotic side.
Figures bandMerging(const Spec& s) {
    const auto f = familyOf(s);
    if (f.map.dimension() != 1) throw std::invalid_argument("band merging needs a one-dimensional family");
    const int merges = s.bounded("merges", 6, 1, 12);
    const auto cascade = cascadeOf(f, merges + 4, merges);
    const double accumulation = cascade.accumulation.toDouble();
    std::vector<std::pair<std::string, std::string>> rows{{"bands", "merge parameter m_k     ratio to the flip side"}};
    Numbers level, mergeGap, flipGap;
    for (std::size_t k = 0; k < cascade.merges.size(); ++k) {
        const auto& merge = cascade.merges[k];
        const double m = std::abs((merge.parameter - cascade.accumulation).toDouble());
        std::string value = num(merge.parameter.toDouble(), 13);
        if (k + 1 < cascade.flips.size()) {
            const double a = std::abs((cascade.accumulation - cascade.flips[k + 1].parameter).toDouble());
            value += "     " + num(m / a, 7);
        }
        rows.emplace_back(std::to_string(2 << k) + " → " + std::to_string(1 << k), value);
        level.push_back(double(k + 1)); mergeGap.push_back(m);
        flipGap.push_back(std::abs((cascade.accumulation - cascade.flips[k].parameter).toDouble()));
    }
    Plot gaps("Flips from below, merges from above", "level k", "|a - a_\\infty|", "time");
    gaps.object["value_scale"] = "log"; gaps.object["integer_x_ticks"] = true;
    gaps.add(Line("flips a_k", level, flipGap, kBlue));
    gaps.add(Line("band merges m_k", level, mergeGap, kRed));
    gaps.add(Line("", level, flipGap, kBlue).points());
    gaps.add(Line("", level, mergeGap, kRed).points());
    Plot list("Band merges of " + s.text("family", "logistic"), "", "");
    list.table(rows);
    list.note("a_\\infty = " + num(accumulation, 13));
    return {gaps, list};
}

}  // namespace

void registerRenormalizationGenerators(Registry& r) {
    r["feigenbaum_ratios"] = feigenbaumRatios;
    r["renormalized_iterates"] = renormalizedIterates;
    r["renormalization_error"] = renormalizationError;
    r["fixed_point"] = fixedPoint;
    r["renormalization_modes"] = renormalizationModesFigure;
    r["band_merging"] = bandMerging;
}

}  // namespace dynsyslab::core::gallery
