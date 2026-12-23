// Gate of core/LevelFrames.hpp: level frames of the driven pendulum theta'' + 0.75 theta' + 2.25 sin theta = 2.25 gamma cos t at
// gamma_inf = 1.08284027060011373 (research/koopman-renormalization/henon-like-study/levels_wu.py, multipliers.py), to
// level 3, the refinement of gamma_inf, and the automatic tilt. The flips are those of multipliers.py (flip_cascade).
#include <dynsyslab/core/LevelFrames.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
using namespace dynsyslab;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }

core::ChartOracle pendulum() {
    core::ChartOracle o;
    o.beta = 0.75; o.a = 2.25; o.kappa = 2.25; o.omega = 1;
    return o;
}

constexpr double kGammaInf = 1.08284027060011373;
constexpr double kGPrime = -1.6011913281;   // g'(x*) of the Feigenbaum fixed point (Feigenbaum 1979)

void levels() {
    core::LevelFrameOptions opt;
    opt.maxLevel = 3;
    opt.steps = 256;
    opt.flips = {1.0663728624552069, 1.0793139059037156, 1.0820843842942234, 1.0826783527040158};
    opt.start = {-1.57, 0};
    const auto rows = core::levelFrames(pendulum(), kGammaInf, opt);
    require(rows.size() == 4, "four rows");
    for (const auto& r : rows)
        std::printf("n=%d N=%d a_u=%.10f b_N=%.3e Lambda=%+.6e piC=%+.6e |f~-g|=%.3e conj=%.3e disc1.2=%.3e mult=%.8f branch=%d resid=%.1e\n",
                    r.n, r.N, r.unstableMultiplier, r.jacobian, r.frame.lambda, r.frame.piC, r.distanceRaw, r.distanceConjugate,
                    r.discConjugate, r.fixedPointMultiplier, r.branchPoints, r.transversalResidual);
    const auto& u = rows[0].frame.u;
    const auto& e = rows[0].frame.e;
    require(std::abs(std::hypot(u[0], u[1]) - 1) < 1e-14 && std::abs(std::hypot(e[0], e[1]) - 1) < 1e-14, "unit frame vectors");
    require(std::abs(rows[3].jacobian - std::exp(-0.75 * 8 * 2 * 3.141592653589793)) < 1e-30, "b_N from the damping");
    // a_u tends to g'(x*), with ratio lambda_2 = -0.1237 per level (Feigenbaum 1979)
    const double d1 = rows[1].unstableMultiplier - kGPrime, d3 = rows[3].unstableMultiplier - kGPrime;
    require(std::abs(d3) < 0.25 * std::abs(d1) && std::abs(d3) < 0.01, "a_u tends to g'(x*)");
    // the fixed-point multiplier of f~ is a conjugacy invariant: it equals a_u up to the reduction's error
    require(std::abs(rows[3].fixedPointMultiplier - rows[3].unstableMultiplier) < 5e-3, "f~'s multiplier against a_u");
    // the levels approach g; Lambda alternates in sign and shrinks by about alpha = -2.5029
    // The December study (levels_wu.py, DOP853, 1024 steps; research/.../levels_wu_beta0.75_s1024.json) at levels 1 to 3:
    // conjugacy distances 1.249e-4, 5.680e-6, 7.807e-7 and disc estimates 1.336, 0.0582, 0.0117.
    require(rows[3].distanceRaw < rows[2].distanceRaw && rows[2].distanceRaw < rows[1].distanceRaw, "levels approach g");
    require(rows[3].discConjugate < rows[2].discConjugate && rows[2].discConjugate < rows[1].discConjugate, "disc estimate falls");
    const double study[4] = {0, 1.249e-4, 5.680e-6, 7.807e-7};
    for (int n = 1; n <= 3; ++n)
        require(std::abs(rows[std::size_t(n)].distanceConjugate / study[n] - 1) < 0.02, "conjugacy distance as in the study");
    require(std::abs(rows[3].discConjugate / 0.0117 - 1) < 0.1, "level-3 disc estimate as in the study");
    const double ratio = rows[3].frame.lambda / rows[2].frame.lambda;
    require(ratio < -0.3 && ratio > -0.5, "Lambda ratio near 1 / alpha");
    // the level rule of core/CertificateDesign.hpp on these rows
    std::vector<core::LevelCandidate> c;
    for (const auto& r : rows) if (r.n > 0) c.push_back({r.n, r.jacobian, r.discConjugate});
    const auto choice = core::chooseLevel(c, 32.6516, 0.0038, 5.44e-12);
    std::printf("level rule: %d (%s)\n", choice.level, choice.reason.c_str());

    // the automatic tilt on the level-1 chart (P^2): a choice among the candidates, with a score for each
    auto o = pendulum();
    o.frame = rows[1].frame;
    o.periods = 2; o.steps = 64;
    core::TiltOptions t;
    t.candidates = {-0.05, 0.0, 0.05};
    t.y = {-0.5, 0.5};
    t.nReal = 9; t.nImag = 3; t.sReal = 2; t.sImag = 1;
    const auto tilt = core::chooseTilt(o, kGammaInf, t);
    for (const auto& s : tilt.scores) std::printf("tilt %+.2f: min |dX/ds| %.4f on %d points\n", s.tilt, s.minSlope, s.points);
    require(tilt.scores.size() == 3, "a score per candidate");
    double best = 0;
    for (const auto& s : tilt.scores) best = std::max(best, s.minSlope);
    for (const auto& s : tilt.scores) if (s.tilt == tilt.tilt) require(s.minSlope == best && s.points > 0, "the chosen tilt has the best score");
}

void duffingMap() {   // the oscillator form covers Duffing: x'' + 0.2 x' - x + x^3 = gamma cos t; DOP853 against finer steps
    core::ChartOracle o;
    o.beta = 0.2; o.a = 0; o.linear = -1; o.cubic = 1; o.kappa = 1; o.omega = 1;
    std::array<double, 4> J{};
    const auto x1 = core::oscillatorPower(o, {0.5, 0}, 0.3, 2, 512, false, &J);
    const auto x2 = core::oscillatorPower(o, {0.5, 0}, 0.3, 2, 1024, false);
    require(std::hypot(x1[0] - x2[0], x1[1] - x2[1]) < 1e-11, "Duffing DOP853 converged");
    require(std::abs(J[0] * J[3] - J[1] * J[2] - std::exp(-0.2 * 2 * 2 * 3.141592653589793)) < 1e-8, "Liouville: det DP^2 = exp(-2 pi beta 2)");
}
// From gamma_inf + 2e-8 (the size of a flip extrapolation's error) the Newton steps at level 3 return to gamma_inf.
void refinement() {
    core::LevelFrameOptions opt;
    opt.maxLevel = 3;
    opt.steps = 256;
    opt.flips = {1.0663728624552069, 1.0793139059037156, 1.0820843842942234, 1.0826783527040158};
    opt.start = {-1.57, 0};
    const auto r = core::refineAccumulation(pendulum(), kGammaInf + 2e-8, 1e-9, opt);
    std::printf("refined gamma - gamma_inf = %.2e at level %d, conj %.3e\n", r.gamma - kGammaInf, r.level, r.rows[3].distanceConjugate);
    require(r.level == 3 && std::abs(r.gamma - kGammaInf) < 2e-9, "refinement returns to gamma_inf");
    require(r.rows[3].distanceConjugate < 1e-6, "refined level-3 conjugacy distance");
}
}  // namespace

int main() {
    try {
        levels();
        duffingMap();
        refinement();
        std::cout << "level frames tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
