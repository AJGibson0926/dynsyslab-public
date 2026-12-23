// Tests of the Taylor period map and the period-map statistics (TaylorPeriodMap.hpp, PeriodMapStatistics.hpp,
// AttractorCensus.hpp, PeriodicOrbitCensus.hpp, BandMergeLyapunov.hpp). Reference values: research/pendulum-atlas/runs/
// numerics-2026-12-19/FINDINGS.md and docs/reports/koopman-renormalization-2026-12/cascade-constants-pendulum.json.
#include <dynsyslab/core/AttractorCensus.hpp>
#include <dynsyslab/core/BandMergeLyapunov.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/PeriodMapStatistics.hpp>
#include <dynsyslab/core/PeriodicOrbitCensus.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace dynsyslab::core;

namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kGammaInf = 1.08284027060;
void require(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }

// theta'' + beta theta' + 2.25 sin theta = 2.25 gamma cos t
std::unique_ptr<ODESystem> pendulum(double beta) {
    SystemConfiguration c;
    c.identifier = "nonlinear_pendulum";
    c.parameters = {{"length_m", 1}, {"mass_kg", 1}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", beta}};
    return createSystem(c);
}
SinusoidalDriver drive(double gamma) { return {2.25 * gamma, 1 / (2 * kPi), 0}; }
TaylorSettings taylor(std::size_t order = 16, std::size_t steps = 40) { return {order, steps, {0}}; }
std::string digits(double v) { char b[40]; std::snprintf(b, sizeof b, "%.14g", v); return b; }
double seconds(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace

int main() {
    try {
        const auto t0 = std::chrono::steady_clock::now();
        const auto p = pendulum(0.75);
        {   // One period: Taylor 16/40 against 24/80 and against DOP853 with 256 steps; Liouville: ln det = -beta T.
            const std::vector<double> x{-1.2, 0.4};
            std::vector<double> m1, m2, m3;
            double l1 = 0;
            const TaylorPeriodMap a(*p, drive(1.0663728624552), taylor()), b(*p, drive(1.0663728624552), taylor(24, 80));
            const auto y1 = a.flow(x, 1, &m1, &l1), y2 = b.flow(x, 1, &m2);
            StroboscopicSettings s;
            const auto y3 = stroboscopicMap(*p, drive(1.0663728624552), s, x, &m3);
            for (int i = 0; i < 2; ++i) {
                require(std::abs(y1[i] - y2[i]) < 1e-13, "Taylor 16/40 against 24/80");
                require(std::abs(y1[i] - y3[i]) < 1e-11, "Taylor against DOP853");
            }
            for (int i = 0; i < 4; ++i) require(std::abs(m1[i] - m3[i]) < 1e-10, "monodromy against DOP853");
            require(std::abs(l1 + 0.75 * 2 * kPi) < 1e-12, "log-determinant is -beta T");
            require(std::abs(std::log(m1[0] * m1[3] - m1[1] * m1[2]) - l1) < 1e-10, "log-determinant matches the monodromy");
            // The stroboscopic integrator option goes through the same map.
            s.integrator = "taylor"; s.stepsPerPeriod = 40;
            const auto y4 = stroboscopicMap(*p, drive(1.0663728624552), s, x);
            require(std::abs(y4[0] - y1[0]) < 1e-15 && std::abs(y4[1] - y1[1]) < 1e-15, "stroboscopicMap taylor option");
        }
        {   // The first flip at beta = 0.75 with the Taylor integrator: gamma_1 = 1.0663728624552 (DOP853, 13 digits).
            StroboscopicSettings s;
            s.integrator = "taylor"; s.stepsPerPeriod = 40; s.angles = {0};
            FlipCascadeOptions o;
            o.amplitudeStart = 2.25 * 1.05; o.amplitudeEnd = 2.25 * 1.075; o.initialStep = 2e-3; o.levels = 1;
            const auto r = flipCascadeReport(*p, drive(1.05), s, {-kPi / 2, 0}, o);
            require(r.flips.size() == 1, "first flip found: " + r.stopReason);
            require(std::abs(r.flips[0].amplitude / 2.25 - 1.0663728624552) < 5e-12, "first flip gamma_1");
        }
        std::cout << "taylor and flip: " << seconds(t0) << " s\n";
        {   // Duffing: the catalogue's expressions through the same map.
            SystemConfiguration c;
            c.identifier = "duffing";
            c.parameters = {{"delta", 0.3}, {"alpha", 1.0}, {"beta", 1.0}, {"input_gain", 1.0}};
            const auto d = createSystem(c);
            const SinusoidalDriver dr{0.5, 1.2 / (2 * kPi), 0.3};
            const TaylorPeriodMap a(*d, dr, {20, 64, {}});
            std::vector<double> m;
            const auto y1 = a.flow({0.7, -0.2}, 1, &m);
            StroboscopicSettings s;
            std::vector<double> m3;
            const auto y3 = stroboscopicMap(*d, dr, s, {0.7, -0.2}, &m3);
            require(std::abs(y1[0] - y3[0]) < 1e-10 && std::abs(y1[1] - y3[1]) < 1e-10, "Duffing Taylor against DOP853");
            require(std::abs(m[1] - m3[1]) < 1e-9, "Duffing monodromy");
            // Cubic damping delta (1 + e x^2) x' (damping_cubic, CascadeAnalysis.hpp): the drift expressions carry it, so the
            // Taylor map agrees with DOP853, and ln det DP = -delta int (1 + e x^2) dt is no longer -delta T.
            c.parameters["damping_cubic"] = 0.5;
            const auto dc = createSystem(c);
            const TaylorPeriodMap ac(*dc, dr, {20, 64, {}});
            std::vector<double> mc, mc3;
            double logDet = 0;
            const auto yc = ac.flow({0.7, -0.2}, 1, &mc, &logDet);
            const auto yc3 = stroboscopicMap(*dc, dr, s, {0.7, -0.2}, &mc3);
            require(std::abs(yc[0] - yc3[0]) < 1e-10 && std::abs(yc[1] - yc3[1]) < 1e-10, "cubic-damped Duffing Taylor against DOP853");
            for (int i = 0; i < 4; ++i) require(std::abs(mc[i] - mc3[i]) < 1e-9, "cubic-damped Duffing monodromy");
            require(std::abs(yc[0] - y1[0]) > 1e-3, "cubic damping changes the map");
            require(std::abs(std::log(mc[0] * mc[3] - mc[1] * mc[2]) - logDet) < 1e-9 && logDet < -0.3 * 2 * kPi / 1.2 - 1e-3,
                    "cubic-damped log-determinant");
            // The periodic-orbit solver runs on it with the Taylor integrator (a weak drive: a period-1 sink in the right well).
            StroboscopicSettings st;
            st.integrator = "taylor"; st.stepsPerPeriod = 40;
            const SinusoidalDriver weak{0.1, 1.2 / (2 * kPi), 0};
            std::vector<double> x0{1.0, 0.0};
            for (int k = 0; k < 200; ++k) x0 = stroboscopicMap(*dc, weak, st, x0);
            const auto o1 = forcedPeriodicOrbit(*dc, weak, st, x0, 1);
            const auto o2 = forcedPeriodicOrbit(*dc, weak, s, x0, 1);
            require(std::abs(o1.points[0][0] - o2.points[0][0]) < 1e-9, "cubic-damped period-1 orbit, Taylor against DOP853");
        }
        {   // Lyapunov exponent on both sides of gamma_inf (FINDINGS C11: negative below, positive above).
            PeriodMapLyapunovOptions o{3000, 4, 2000, 0};
            const TaylorPeriodMap below(*p, drive(kGammaInf - 1e-4), taylor()), above(*p, drive(kGammaInf + 3e-3), taylor());
            const auto lb = periodMapLyapunov(below, {-kPi / 2, 0}, o), la = periodMapLyapunov(above, {-kPi / 2, 0}, o);
            require(lb.exponent < -1e-3, "exponent below gamma_inf is negative: " + std::to_string(lb.exponent));
            require(la.exponent > 0.2 && la.exponent < 0.5, "exponent past the first merge: " + std::to_string(la.exponent));
            require(std::abs(la.logDeterminant + 0.75 * 2 * kPi) < 1e-9, "mean log-determinant");
            std::cout << "lyapunov: " << seconds(t0) << " s\n";
            // Band count with a fixed count per class: 2 bands between merges 1 and 2, 4 between 2 and 3.
            BandCountOptions bo;
            bo.maxLevel = 4; bo.perClass = 1024;
            const TaylorPeriodMap two(*p, drive(kGammaInf + 1.5e-3), taylor()), four(*p, drive(kGammaInf + 3e-4), taylor());
            const auto b2 = periodMapBandCount(two, la.finalState, 3000, bo), b4 = periodMapBandCount(four, la.finalState, 3000, bo);
            require(b2.bands == 2, "two bands, got " + std::to_string(b2.bands));
            require(b4.bands == 4, "four bands, got " + std::to_string(b4.bands));
        }
        std::cout << "taylor, flip, lyapunov, bands: " << seconds(t0) << " s\n";
        {   // Census at (beta, gamma) = (1.8, 2.2): two period-1 attractors (mirror pair), largest multiplier 0.499 (C4).
            const auto q = pendulum(1.8);
            const TaylorPeriodMap map(*q, drive(2.2), taylor());
            const auto starts = randomStates({-kPi, -4}, {kPi, 4}, 16, 7);
            const auto atts = attractorCensus(map, starts, {1000, 16, 1e-3, 256, 0.05});
            require(atts.size() == 2, "two attractors, got " + std::to_string(atts.size()));
            for (const auto& a : atts) {
                require(a.kind == "periodic" && a.period == 1, "period-1 attractors");
                require(std::abs(a.largestMultiplier - 0.499) < 2e-3, "largest multiplier " + std::to_string(a.largestMultiplier));
            }
            const auto e = attractorEntryTimes(map, atts, randomStates({-kPi, -4}, {kPi, 4}, 200, 3), {0.05, 4000, 3, 1});
            const auto esc = escapeRate(e.time);
            require(esc.unresolved == 0 && esc.mean > 1 && esc.mean < 20, "entry times resolved");
        }
        {   // Fractal basin boundary at (1.8, 2.7): uncertainty exponent below 1 (C10: 0.752 +- 0.007 from 40,000 states).
            const auto q = pendulum(1.8);
            const TaylorPeriodMap map(*q, drive(2.7), taylor());
            const auto atts = attractorCensus(map, randomStates({-kPi, -4}, {kPi, 4}, 16, 7), {1000, 16, 1e-3, 256, 0.05});
            require(atts.size() == 2, "two attractors at (1.8, 2.7)");
            UncertaintyOptions u;
            u.samples = 3000; u.low = {-kPi, -4}; u.high = {kPi, 4};
            u.shifts = {1e-1, 3e-2, 1e-2, 3e-3, 1e-3};
            const auto r = basinUncertainty(map, atts, u);
            require(r.exponent && *r.exponent > 0.45 && *r.exponent < 0.95, "uncertainty exponent " + std::to_string(r.exponent.value_or(-1)));
        }
        std::cout << "census and uncertainty: " << seconds(t0) << " s\n";
        {   // The derivative in the drive's amplitude from one integration, and a coarse copy of the map.
            const TaylorPeriodMap map(*p, drive(1.07), taylor());
            const std::vector<double> x{0.4, -0.7};
            std::vector<double> m, d, reference;
            const auto y = map.flowInAmplitude(x, 2, m, d);
            require(y == map.flow(x, 2, &reference) && m == reference, "the same state and monodromy");
            auto up = map.resampled(16, 40), down = map.resampled(16, 40);
            up.setAmplitude(map.amplitude() + 1e-5); down.setAmplitude(map.amplitude() - 1e-5);
            const auto a = up.flow(x, 2), b = down.flow(x, 2), coarse = map.resampled(10, 24).flow(x, 2);
            for (std::size_t i = 0; i < 2; ++i) {
                require(std::abs((a[i] - b[i]) / 2e-5 - d[i]) < 1e-7 * (1 + std::abs(d[i])), "derivative in the amplitude");
                require(std::abs(coarse[i] - y[i]) < 1e-5 && coarse[i] != y[i], "the coarse map is close");
            }
        }
        {   // Periodic-orbit counts: the identity N(P^n) = sum p N_p, a period-2 orbit just past the first flip.
            const TaylorPeriodMap map(*p, drive(1.07), taylor());
            OrbitCensusOptions o;
            o.maxPeriod = 2; o.low = {-kPi, -5}; o.high = {kPi, 5}; o.grid = 16; o.transientStarts = 40;
            const auto c = periodicOrbitCensus(map, o);
            require(c.prime[0] >= 2 && c.prime[1] >= 1, "fixed points and a period-2 orbit");
            require(c.fixedPoints[1] == c.prime[0] + 2 * c.prime[1], "N(P^2) = N_1 + 2 N_2");
        }
        {   // The U-sequence of the logistic map, periods <= 6 (Metropolis, Stein & Stein 1973).
            const auto u = logisticUSequence(6);
            const std::vector<std::size_t> expected{6, 5, 3, 6, 5, 6, 4, 6, 5, 6};
            require(u.size() == expected.size(), "U-sequence length");
            for (std::size_t i = 0; i < u.size(); ++i) require(u[i].period == expected[i], "U-sequence order");
            require(std::abs(u[2].from - 3.8318740552833) < 1e-9, "period-3 superstable parameter");
            require(followsUSequence({{3, 0, 0}, {4, 1, 1}}, u, 6) && !followsUSequence({{4, 0, 0}, {3, 1, 1}}, u, 6), "subsequence test");
        }
        {   // Band merges k = 1..3 as homoclinic tangencies on the Taylor map (cascade-constants-pendulum.json).
            TaylorPeriodMap map(*p, drive(1.06), taylor());
            BandMergeLevelOptions o;
            o.levels = 3;
            for (const double g : {1.0663728624552, 1.0793139059046, 1.0820843842942, 1.0826783527041, 1.0828055911553,
                                   1.0828328432560, 1.0828386798873})
                o.flips.push_back(2.25 * g);
            o.start = {-kPi / 2, 0};
            o.lyapunov = false;
            
            const auto r = bandMergeLevels(map, o);
            const double known[] = {1.0859472189742, 1.0835033054022, 1.0829822832719};
            for (std::size_t k = 0; k < 3; ++k) {
                require(r.levels[k].error.empty(), "merge " + std::to_string(k + 1) + ": " + r.levels[k].error);
                require(std::abs(r.levels[k].merge / 2.25 - known[k]) < 2e-10 + 1e-9 * (known[k] - kGammaInf) / 1e-3,
                        "merge " + std::to_string(k + 1) + " at " + digits(r.levels[k].merge / 2.25) + " refinement " +
                            digits(r.levels[k].refinement / 2.25));
            }
            require(std::abs(r.levels[2].flipMergeRatio - 5.32441) < 0.01, "Theorem T ratio at level 3: " + digits(r.levels[2].flipMergeRatio));
            require(std::abs(r.levels[2].rho - 0.877066) < 2e-5, "rho_3: " + digits(r.levels[2].rho));
        }
        std::cout << "orbit census, U-sequence, merges: " << seconds(t0) << " s\n";
    } catch (const std::exception& e) {
        std::cerr << "period map statistics test failed: " << e.what() << "\n";
        return 1;
    }
    std::cout << "period map statistics tests passed\n";
    return 0;
}
