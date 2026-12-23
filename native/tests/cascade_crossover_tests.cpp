// Tests of the flip finder with the det(DP^p + I) bracket and the area shrink s (FlipCascade.cpp), the planar map families
// of MapCascade.hpp, the Duffing nonlinear damping, and the cascade analysis (CascadeAnalysis.hpp). Reference values come from
// the research runs they replace (research/pendulum-atlas/runs/crossover-2026-12-19 and numerics-2026-12-19, c12).
#include <dynsyslab/core/CascadeAnalysis.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/MapCascade.hpp>
#include <dynsyslab/core/System.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
using DD = dynsyslab::numerics::DoubleDouble;

void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

std::vector<double> ratios(const MapCascade& r) {
    std::vector<double> d;
    for (std::size_t k = 1; k + 1 < r.flips.size(); ++k)
        d.push_back(((r.flips[k].parameter - r.flips[k - 1].parameter) / (r.flips[k + 1].parameter - r.flips[k].parameter)).toDouble());
    return d;
}

void henonFamilies() {
    const double pi = std::acos(-1.0);
    {   // Area-preserving Henon map, b = -1: the ratios tend to 8.721097 (Greene, MacKay, Vivaldi & Feigenbaum 1981).
        MapFamily f;
        f.kind = MapFamilyKind::Henon;
        f.b = -1;
        MapCascadeOptions o;
        o.parameterStart = 0;
        o.parameterStep = 0.01;
        o.levels = 11;
        const auto r = mapCascade(f, o);
        require(r.flips.size() == 11, "area-preserving Henon: 11 flips, found " + std::to_string(r.flips.size()));
        require(std::abs(r.flips[0].parameter.toDouble() - 3.0) < 1e-14, "area-preserving Henon: first flip at a = 3");
        const auto d = ratios(r);
        require(std::abs(d.back() - kAreaPreservingDelta) < 1e-5, "area-preserving Henon: ratios reach 8.72109, got " + std::to_string(d.back()));
        for (const auto& fl : r.flips) require(std::abs(fl.logDet) < 1e-9, "area-preserving Henon: ln det = 0");
    }
    {   // Henon with c = beta T for the pendulum's beta = 0.005 (hcross.py): delta_m at m = 3..6.
        const double c = 0.005 * 2 * pi;
        const auto run = henonCrossoverCascade(c, 8);
        const double expected[] = {8.5883, 8.2475, 7.2549, 5.6819};
        for (int m = 3; m <= 6; ++m) {
            const auto& p = run.points[std::size_t(m - 1)];
            require(std::round(p.m) == m, "Henon crossover: level numbering");
            require(std::abs(p.delta - expected[m - 3]) < 6e-5, "Henon c = beta T: delta_" + std::to_string(m) + " = " + std::to_string(p.delta));
            require(std::abs(p.s / (std::exp2(m) * c) - 1) < 1e-9, "Henon: s_m = 2^m c");
        }
    }
    {   // Variable Jacobian (1 - a x^2 + y, -b0 x + 0.2 b0 x^2): s doubles per level only in the limit (s_{m+1}/s_m -> 2).
        MapFamily f;
        f.kind = MapFamilyKind::HenonVariable;
        f.b = std::exp(-2.83);
        f.epsilon = 0.2 * f.b;
        MapCascadeOptions o;
        o.parameterStart = 0;
        o.parameterStep = 0.005;
        o.levels = 7;
        const auto r = mapCascade(f, o);
        require(r.flips.size() == 7, "variable-Jacobian Henon: 7 flips, found " + std::to_string(r.flips.size()));
        const double q = r.flips[6].logDet / r.flips[5].logDet;
        require(std::abs(q - 2) < 0.01 && std::abs(q - 2) > 1e-12, "variable-Jacobian Henon: s ratio near but not exactly 2");
        const auto d = ratios(r);
        require(std::abs(d.back() - kDissipativeDelta) < 0.05, "variable-Jacobian Henon: strongly dissipative ratios near 4.669");
    }
    {   // Dissipative standard map: the fixed point (pi, 0) flips where 1 + tr + det = 2 (1 + b) - K = 0.
        MapFamily f;
        f.kind = MapFamilyKind::StandardDissipative;
        f.b = std::exp(-0.5);
        MapCascadeOptions o;
        o.parameterStart = 0.1;
        o.parameterStep = 0.01;
        o.levels = 3;
        const auto r = mapCascade(f, o);
        require(!r.flips.empty() && std::abs(r.flips[0].parameter.toDouble() - 2 * (1 + f.b)) < 1e-13, "standard map: K_1 = 2 (1 + b)");
        require(std::abs(r.flips[0].logDet + 0.5) < 1e-12, "standard map: ln det = ln b");
    }
}

void pendulum() {
    const double pi = std::acos(-1.0), T = 2 * pi;
    auto make = [&](double beta) {
        SystemConfiguration c;
        c.identifier = "nonlinear_pendulum";
        c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", beta}};
        c.driver = {0.0, 1 / T, 0.0};
        return std::make_pair(createSystem(c), c.driver);
    };
    {   // beta = 0.75: the first flip gamma_1 = 1.0663728624552 (c12, Taylor series to 13 digits), and s = beta T.
        const auto [system, driver] = make(0.75);
        StroboscopicSettings s;
        s.angles = {0};
        FlipCascadeOptions o;
        o.amplitudeStart = 2.385;
        o.amplitudeEnd = 2.43675;
        o.initialStep = 0.001;
        o.levels = 1;
        o.settlePeriods = 200;
        const auto r = flipCascadeReport(*system, driver, s, {-pi / 2, 0.0}, o);
        require(r.flips.size() == 1, "pendulum 0.75: one flip");
        require(std::abs(r.flips[0].amplitude / 2.25 - 1.0663728624552) < 2e-12, "pendulum 0.75: gamma_1 to 12 digits");
        require(std::abs(r.flips[0].logDet + 0.75 * T) < 1e-9, "pendulum 0.75: ln det DP = -beta T");
    }
    {   // beta = 0.02 (c12_req_b0.02.json): the earlier multiplier bracket stopped after two flips; the determinant
        // bracket finds them all. Ratios 8.630, 8.254, 7.255, 5.682, 4.775 (c12_results.json, Taylor order 16).
        const auto [system, driver] = make(0.02);
        StroboscopicSettings s;
        s.angles = {0};
        s.stepsPerPeriod = 48;   // the ratios agree with 96 and 256 steps to 1e-6
        FlipCascadeOptions o;
        o.amplitudeStart = 0.9980677870630608;
        o.amplitudeEnd = 1.4482927870630606;
        o.initialStep = 2.8124999999996902e-05;
        o.levels = 7;
        o.settlePeriods = 0;     // the start state is the period-1 orbit already
        o.parameterTolerance = 1e-14;
        const auto r = flipCascadeReport(*system, driver, s, {-2.4059264136542327, 0.14604093637402182}, o);
        require(r.flips.size() == 7, "pendulum 0.02: 7 flips, stopped with: " + r.stopReason);
        const double expected[] = {8.6297, 8.2542, 7.2555, 5.6820, 4.7748};
        for (std::size_t k = 1; k + 1 < r.flips.size(); ++k) {
            const double d = (r.flips[k].amplitude - r.flips[k - 1].amplitude) / (r.flips[k + 1].amplitude - r.flips[k].amplitude);
            require(std::abs(d - expected[k - 1]) < 2e-3, "pendulum 0.02: delta_" + std::to_string(k) + " = " + std::to_string(d));
            require(std::abs(-r.flips[k].logDet / (double(r.flips[k].period) * 0.02 * T) - 1) < 1e-8, "pendulum: s = p beta T");
        }
    }
}

void duffingDamping() {
    SystemConfiguration c;
    c.identifier = "duffing";
    c.parameters = {{"delta", 0.1}, {"alpha", 1.0}, {"beta", 1.0}, {"damping_cubic", 1.0}};
    const auto system = createSystem(c);
    const double x[2] = {0.7, -0.3};
    double f[2];
    system->rhs(0.0, x, f);
    require(std::abs(f[1] - (-0.1 * (1 + 0.49) * -0.3 + 0.7 - 0.343)) < 1e-15, "Duffing: nonlinear damping in the field");
    const auto J = system->jacobian(0.0, x);
    require(std::abs(J[2] - (1 - 3 * 0.49 - 2 * 0.1 * 0.7 * -0.3)) < 1e-15 && std::abs(J[3] + 0.1 * 1.49) < 1e-15,
            "Duffing: nonlinear damping in the Jacobian");
    SystemConfiguration plain;
    plain.identifier = "duffing";
    plain.parameters = {{"delta", 0.1}};
    const auto p = createSystem(plain);
    require(p->configuration().parameters.count("damping_cubic") == 0, "Duffing: damping_cubic recorded only when set");
}

void analysis() {
    // D(s) from a small Henon grid: points of different c agree at equal s, and D falls from 8.72 to 4.67.
    std::vector<CascadeRatios> grid;
    for (const double c : {0.01, 0.04, 0.16, 0.64}) grid.push_back(henonCrossoverCascade(c, 9));
    const auto curve = crossoverCurve(grid, 3, 7, 0.25);
    require(curve.spread < 0.01, "crossover: Henon points collapse at equal s, spread " + std::to_string(curve.spread));
    require(curve.D.front() > 8.5 && curve.D.back() < 4.7, "crossover: D falls from near 8.72 to near 4.67");
    require(std::abs(std::exp2(curve.log2sMid) - 1.293) < 0.1, "crossover: midpoint near s = 1.293");
    require(std::abs(curve.evaluate(1e-9) - kAreaPreservingDelta) < 1e-12, "D(0) = 8.7211");
    // Corrections against the curve with the Henon reference at the same (s, m): zero for a Henon run itself.
    const auto rows = crossoverCorrections(grid[1], curve, 5);
    for (const auto& q : rows) if (std::isfinite(q.residual)) require(std::abs(q.residual) < 1e-12, "crossover: Henon residual against itself");

    // The area-preserving end: delta_c - D = kappa s^2 - kappa4 s^4 with no linear term (kappa ~ 2.07).
    std::vector<CascadeRatios> small;
    for (const double c : {0.0025, 0.005, 0.01, 0.02}) small.push_back(henonCrossoverCascade(c, 11));
    const auto even = evenCrossoverFit(small, 5, 9, 0.35);
    require(std::abs(even.kappa - 2.068) < 0.03 && even.rms < 1e-4, "even fit: kappa " + std::to_string(even.kappa) + " rms " + std::to_string(even.rms));
    require(std::abs(even.linear) < 0.05, "even fit: no linear term");
    const auto laws = fitCorrectionLaws(crossoverCorrections(small[2], crossoverCurve(small, 3, 8, 0.25), 0), 1);
    require(laws.rows > 3 && std::isfinite(laws.K) && std::isfinite(laws.A), "correction laws fitted");
    // D from a flip curve: Xi = 1 + 0.5 sigma^2 gives D(s) = delta_c w(s/2)/w(s), even, -> delta_c as s -> 0.
    std::vector<double> sigma, xi;
    for (int i = 0; i <= 400; ++i) { sigma.push_back(0.01 * i); xi.push_back(1 + 0.5 * sigma.back() * sigma.back()); }
    const auto fromXi = crossoverFromFlipCurve(sigma, xi, {0.02, 1.0});
    const double dc = kAreaPreservingDelta;
    auto w = [&](double v) { return (1 + 0.5 * v * v) - (1 + 2 * v * v) / dc; };
    require(std::abs(fromXi[1] - dc * w(0.5) / w(1.0)) < 1e-12 && std::abs(fromXi[0] - dc) < 1e-2, "D from a flip curve");

    // Logistic decomposition: a_inf from the deepest levels (Briggs 1991: 3.5699456718709449018420051513864989...).
    MapFamily f;
    MapCascadeOptions o;
    o.parameterStart = 2.9;
    o.parameterStep = 0.01;
    o.levels = 14;
    const auto r = mapCascade(f, o);
    std::vector<DD> a;
    for (const auto& fl : r.flips) a.push_back(fl.parameter);
    const auto dec = scalingDecomposition(a, defaultScalingExponents(), 9, 14);
    const DD exact = parseDoubleDouble("3.56994567187094490184200515138649893676");
    require(std::abs((dec.limit - exact).toDouble()) < 1e-20, "logistic decomposition: a_inf to 20 digits");
    const auto aitken = aitkenLimits(a);
    require(std::abs((aitken.back() - exact).toDouble()) < 1e-10, "Aitken limit");

    // Log-periodic fit recovers an exponent and a modulation.
    std::vector<double> x, y;
    for (int i = 0; i < 200; ++i) {
        const double e = std::exp(-1.0 - 0.05 * i), l = std::log(e);
        x.push_back(e);
        y.push_back(3.86 * std::pow(e, 0.4498) * std::exp(0.1 * std::cos(2 * 3.141592653589793 * l / 1.541)));
    }
    const auto fit = logPeriodicFit(x, y, 1.541, 1);
    require(std::abs(fit.exponent - 0.4498) < 1e-10 && fit.rms < 1e-10, "log-periodic fit");
}

}  // namespace

int main() {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        henonFamilies();
        const auto t1 = std::chrono::steady_clock::now();
        pendulum();
        const auto t2 = std::chrono::steady_clock::now();
        duffingDamping();
        analysis();
        const auto t3 = std::chrono::steady_clock::now();
        auto ms = [](auto a, auto b) { return std::chrono::duration_cast<std::chrono::milliseconds>(b - a).count(); };
        std::cout << "cascade crossover tests passed (maps " << ms(t0, t1) << " ms, pendulum " << ms(t1, t2) << " ms, analysis "
                  << ms(t2, t3) << " ms)\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
