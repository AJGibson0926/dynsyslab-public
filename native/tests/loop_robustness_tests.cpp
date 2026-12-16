// Analytic checks for classical loop robustness and transfer functions:
// LQR/Kalman guarantees, Doyle's LQG counterexample, loop transfer recovery,
// classical and disk margins, pole/zero/gain and Bode data.
#include <dynsyslab/core/ControlDesign.hpp>
#include <dynsyslab/core/LoopAnalysis.hpp>
#include <dynsyslab/core/LoopMargins.hpp>
#include <dynsyslab/core/StateSpace.hpp>
#include <dynsyslab/core/SystemNorms.hpp>
#include <dynsyslab/core/TransferFunction.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <string>

using namespace dynsyslab::core;
using Cx = std::complex<double>;

namespace {
int failures = 0;
void check(bool ok, const std::string& what) { if (!ok) { ++failures; std::cerr << "FAIL: " << what << "\n"; } }
bool near(double a, double b, double tol) { return std::abs(a - b) <= tol * std::max(1.0, std::abs(b)); }
StateSpaceModel ss(std::vector<double> A, std::vector<double> B, std::vector<double> C, std::size_t n,
                   std::size_t m = 1, std::size_t p = 1) {
    return makeStateSpace(std::move(A), std::move(B), std::move(C), {}, n, m, p);
}
Cx at(const StateSpaceModel& m, double w) { return frequencyResponse(m, {w}).response.front(); }
std::vector<double> outer(double s, std::vector<double> v) {
    std::vector<double> o(v.size() * v.size());
    for (std::size_t i = 0; i < v.size(); ++i) for (std::size_t j = 0; j < v.size(); ++j) o[i * v.size() + j] = s * v[i] * v[j];
    return o;
}

// Loops with a given controller (LoopAnalysis.hpp): closed forms for delay margins, root locus and Nyquist counts.
void givenControllers() {
    const double pi = std::acos(-1.0), root3 = std::sqrt(3.0);
    // P = 1/(s+1), K = 2: crossover sqrt(3), phase margin 120 deg, delay margin (2 pi / 3) / sqrt(3).
    const auto lag = ss({-1}, {1}, {1}, 1);
    const auto a = analyzeFeedback(lag, staticController({2}));
    const double margin = 2 * pi / 3 / root3;
    check(a.rational && a.loop.closedLoopStable && near(a.loop.delayMargin, margin, 1e-8) &&
          near(a.loop.phaseMargin, 120, 1e-8), "first-order delay margin");
    check(a.closedLoopPoles.size() == 1 && std::abs(a.closedLoopPoles[0] + 3.0) < 1e-12, "closed-loop pole");
    bool identity = true;
    for (std::size_t k = 0; k < a.loop.frequencies.size(); ++k) {
        const Cx P = 1.0 / Cx(1.0, a.loop.frequencies[k]);
        identity = identity && std::abs(a.sensitivity[k] + a.complementarySensitivity[k] - 1.0) < 1e-12 &&
            std::abs(a.loadSensitivity[k] - P / (1.0 + 2.0 * P)) < 1e-12 &&
            std::abs(a.controlSensitivity[k] - 2.0 / (1.0 + 2.0 * P)) < 1e-12;
    }
    check(identity, "gang of four closed forms");
    // Either side of the delay margin, by input delay and by a delay tap.
    for (double scale : {0.95, 1.05}) {
        auto c = staticController({2});
        c.inputDelay = scale * margin;
        FeedbackController tapped = staticController({0});
        tapped.taps.push_back({scale * margin, {2}});
        for (const auto& d : {analyzeFeedback(lag, c), analyzeFeedback(lag, tapped)})
            check(!d.rational && d.loop.closedLoopStable == (scale < 1) &&
                  d.closedLoopUnstablePoles == (scale < 1 ? 0u : 2u), "Nyquist count of a delayed loop");
    }
    // Unstable P = 1/(s-1), K = 2: delay margin (pi / 3) / sqrt(3), one open-loop unstable pole.
    const auto unstable = ss({1}, {1}, {1}, 1);
    const auto u = analyzeFeedback(unstable, staticController({2}));
    check(u.openLoopUnstablePoles == 1 && u.loop.closedLoopStable && near(u.loop.delayMargin, pi / 3 / root3, 1e-8) &&
          near(u.loop.gainMarginLower, 0.5, 1e-8), "unstable plant: delay margin and gain reduction margin");
    for (double delay : {0.55, 0.66}) {
        auto c = staticController({2});
        c.inputDelay = delay;
        const auto d = analyzeFeedback(unstable, c);
        check(d.closedLoopUnstablePoles == (delay < pi / 3 / root3 ? 0u : 2u), "unstable plant with delay");
        // The listed pole is a root of s - 1 + 2 exp(-s T), on the side the count gives.
        // At either delay the real pole has met the one from -infinity and become a complex pair.
        check(d.closedLoopPoles.size() == 2, "a delayed loop lists its poles");
        for (const auto& p : d.closedLoopPoles) check((p.real() > 0) == (d.closedLoopUnstablePoles > 0), "the listed poles agree with the count");
        for (const auto& p : d.closedLoopPoles) check(std::abs(p - 1.0 + 2.0 * std::exp(-p * delay)) < 1e-9, "pole of the delayed loop");
    }
    // Integrator P = 1/s with K = 1: delay margin pi / 2, counted with the indented origin.
    for (double delay : {1.5, 1.65}) {
        auto c = staticController({1});
        c.inputDelay = delay;
        const auto d = analyzeFeedback(ss({0}, {1}, {1}, 1), c);
        check(d.closedLoopUnstablePoles == (delay < pi / 2 ? 0u : 2u), "integrator plant with delay");
    }
    // Slow integral action K_i / s beside a large proportional gain: (50 s + K_i) / (s (s + 1)). The proportional part hides the
    // integrator until far below the corner; the count must close all the same (either sign of K_i: the slow pole is about -K_i / 51).
    for (double integral : {1.0, 0.05, -0.05}) {
        auto c = staticController({1});
        c.inputDelay = 0.001;
        const auto d = analyzeFeedback(ss({0, 1, 0, -1}, {0, 1}, {integral, 50}, 2), c);
        check(d.closedLoopUnstablePoles == (integral > 0 ? 0u : 1u), "integrator hidden by the proportional gain");
    }
    // Root locus of 1/(s+1)^3: stable up to k = 8.
    const auto cubic = transferFunctionModel({1}, {1, 3, 3, 1});
    const auto locus = rootLocus(cubic);
    check(locus.order == 3 && locus.stableGains.size() == 1 && near(locus.stableGains[0].second, 8, 1e-8), "root locus limit");
    check(locus.poles.size() == 3 * locus.gains.size(), "root locus branches");
    const auto biproper = transferFunctionModel({1, 5, 7}, {1, 4, 3});
    const Cx s(0, 1.7);
    check(std::abs(at(biproper, 1.7) - (s * s + 5.0 * s + 7.0) / (s * s + 4.0 * s + 3.0)) < 1e-12, "canonical realization");
    // A static state feedback given as a controller is the state-feedback input loop; a dynamic compensator
    // given as C(s) with u = -C y reproduces the LQG loop's robustness.
    const auto two = ss({0, 1, 0, 0}, {0, 1}, {1, 0, 0, 1}, 2, 1, 2);
    const auto full = analyzeFeedback(two, staticController({1, 2}));
    const auto direct = stateFeedbackInputLoop(two, {1, 2});
    bool same = true;
    for (std::size_t k = 0; k < full.loop.frequencies.size(); k += 7) {
        const Cx l = at(direct, full.loop.frequencies[k]);
        same = same && std::abs(full.loop.response[k] - l) < 1e-9 * std::max(1.0, std::abs(l));
    }
    check(same && full.loop.closedLoopStable, "two-output static controller");
    const auto position = ss({0, 1, 0, 0}, {0, 1}, {1, 0}, 2);
    const auto lqg = designLQG(position, {1, 0, 0, 1}, {1}, {1, 0, 0, 1}, {1});
    FeedbackController given;
    given.rational = lqg.compensator;
    for (double& v : given.rational.C) v = -v;
    for (double& v : given.rational.D) v = -v;
    const auto mine = analyzeFeedback(position, given);
    const auto theirs = loopRobustness(outputFeedbackInputLoop(position, lqg.compensator));
    check(mine.loop.closedLoopStable == theirs.closedLoopStable &&
          near(mine.loop.minimumReturnDifference, theirs.minimumReturnDifference, 1e-4) &&
          near(mine.loop.phaseMargin, theirs.phaseMargin, 1e-6), "given compensator matches the LQG loop");
}

// Classical compensator forms and the reference loop.
void compensators() {
    const double w = 1.7;
    const Cx s(0, w);
    check(std::abs(at(pidModel(2, 3, 0.5, 0.1), w) - (2.0 + 3.0 / s + 0.5 * s / (0.1 * s + 1.0))) < 1e-12, "PID transfer function");
    check(std::abs(at(pidModel(2, 0, 0.5, 0.1), w) - (2.0 + 0.5 * s / (0.1 * s + 1.0))) < 1e-12, "PD transfer function");
    check(std::abs(at(pidModel(2, 3, 0, 0), w) - (2.0 + 3.0 / s)) < 1e-12, "PI transfer function");
    check(std::abs(at(zeroPoleGainModel({-1.0}, {-10.0}, 5), w) - 5.0 * (s + 1.0) / (s + 10.0)) < 1e-12, "lead compensator");
    const auto zn = zieglerNichols("pid", 30, 2);
    check(near(zn[0], 18, 1e-12) && near(zn[1], 18, 1e-12) && near(zn[2], 4.5, 1e-12), "Ziegler-Nichols PID");
    const auto lag = ss({-1}, {1}, {1}, 1);
    const auto loop = referenceLoop(lag, staticController({3}), {1});
    check(near(dcGain(loop)[0], 0.75, 1e-12) && near(dcGain(loop)[1], 0.25, 1e-12), "P loop: r and d to y");
    FeedbackController integral;
    integral.rational = pidModel(1, 2, 0, 0);
    const auto pi = referenceLoop(lag, integral, {1});
    check(near(dcGain(pi)[0], 1, 1e-12) && std::abs(dcGain(pi)[1]) < 1e-12, "integral action removes both errors");
}
}  // namespace

int main() {
    try {
        const std::vector<double> I2{1, 0, 0, 1};
        // --- LQR and Kalman loops: guaranteed |1 + L| >= 1 ------------------------------------
        const auto plant = ss({0, 1, 0, 0}, {0, 1}, {1, 0}, 2);  // double integrator, position sensor
        const auto lqr = designLQR(plant, I2, {1});
        const auto rl = loopRobustness(stateFeedbackInputLoop(plant, lqr.gain));
        check(rl.closedLoopStable && rl.minimumReturnDifference >= 1 - 1e-9 && rl.minimumReturnDifference <= 1 + 1e-9,
              "LQR return difference >= 1, reaching 1 as w -> inf");
        const auto hot = loopRobustness(stateFeedbackInputLoop(plant, designLQR(plant, {1e6, 0, 0, 1e6}, {1e-4}).gain));
        check(std::abs(hot.minimumReturnDifference - 1) <= 1e-6, "high-gain LQR loop: grid reaches roll-off");
        check(rl.diskGainLower <= 0.5 + 1e-9 && std::isinf(rl.diskGainUpper) && rl.diskPhaseMargin >= 60 - 1e-6,
              "LQR guaranteed margins [1/2, inf), 60 deg");
        check(rl.phaseMargin >= 60 - 1e-6 && std::isinf(rl.gainMarginUpper), "LQR classical margins");
        const auto lqe = designLQE(plant, I2, {1});
        const auto el = loopRobustness(estimatorOutputLoop(plant, lqe.gain));
        check(el.closedLoopStable && el.minimumReturnDifference >= 1 - 1e-9, "Kalman filter loop return difference >= 1");

        // --- Loop algebra: input and output loops equal -C_K G for SISO -------------------------
        const auto lqg = designLQG(plant, I2, {1}, I2, {1});
        const auto li = outputFeedbackInputLoop(plant, lqg.compensator);
        const auto lo = outputFeedbackOutputLoop(plant, lqg.compensator);
        for (double w : {0.3, 1.0, 4.0}) {
            const Cx direct = -at(lqg.compensator, w) * at(plant, w);
            check(std::abs(at(li, w) - direct) < 1e-10 * std::max(1.0, std::abs(direct)), "LQG input loop is -C_K G");
            check(std::abs(at(lo, w) - direct) < 1e-10 * std::max(1.0, std::abs(direct)), "SISO output loop equals input loop");
        }
        check(loopRobustness(li).closedLoopStable, "LQG loop nominally stable");

        // --- Doyle (1978): LQG has no guaranteed margin ----------------------------------------
        const auto doyle = ss({1, 1, 0, 1}, {0, 1}, {1, 0}, 2);
        const double q = 1000, sigma = 1000;
        const auto dl = designLQG(doyle, outer(q, {1, 1}), {1}, outer(sigma, {1, 1}), {1});
        const auto dr = loopRobustness(stateFeedbackInputLoop(doyle, dl.regulator.gain));
        const auto dg = loopRobustness(outputFeedbackInputLoop(doyle, dl.compensator));
        check(dr.minimumReturnDifference >= 1 - 1e-9, "Doyle example: LQR keeps its guarantee");
        check(dg.closedLoopStable && dg.minimumReturnDifference < 0.1 && dg.diskGainUpper < 1.11,
              "Doyle example: LQG input loop has almost no margin");

        // --- Loop transfer recovery: minimum-phase plant, LQG -> LQR at the input --------------
        const auto mp = ss({0, 1, -1, -1}, {0, 1}, {1, 1}, 2);  // zero at -1
        const auto mpLqr = designLQR(mp, I2, {1});
        const double target = loopRobustness(stateFeedbackInputLoop(mp, mpLqr.gain)).minimumReturnDifference;
        double previousGap = 1e300;
        for (double q2 : {0.0, 1e2, 1e4, 1e6}) {
            const auto design = designLQG(mp, I2, {1}, loopTransferRecoveryCovariance(mp, I2, q2), {1});
            const double alpha = loopRobustness(outputFeedbackInputLoop(mp, design.compensator)).minimumReturnDifference;
            const double gap = std::abs(alpha - target);
            check(gap <= previousGap + 1e-6, "LTR gap shrinks as q2 grows");
            previousGap = gap;
        }
        check(previousGap < 0.02, "LTR recovers the LQR return difference");

        // --- Classical margins both ways ---------------------------------------------------------
        const auto cubic = ss({0, 1, 0, 0, 0, 1, -1, -3, -3}, {0, 0, 2}, {1, 0, 0}, 3);  // 2/(s+1)^3
        const auto cm = loopRobustness(cubic);
        check(near(cm.gainMarginUpper, 4.0, 1e-8) && cm.gainMarginLower == 0.0 && near(cm.phaseCrossover, std::sqrt(3.0), 1e-8),
              "gain margin of 2/(s+1)^3");
        double alpha = 1e300, tpeak = 0;
        for (int k = 0; k <= 200000; ++k) {
            const double w = std::pow(10.0, -3 + 6.0 * k / 200000.0);
            const Cx l = at(cubic, w);
            alpha = std::min(alpha, std::abs(1.0 + l)); tpeak = std::max(tpeak, std::abs(l / (1.0 + l)));
        }
        check(near(cm.minimumReturnDifference, alpha, 1e-3) && near(cm.sensitivityPeak, 1 / alpha, 1e-3), "sensitivity peak");
        check(near(cm.complementarySensitivityPeak, tpeak, 1e-3), "complementary sensitivity peak");
        // a conditionally stable loop: unstable for both larger and smaller gain
        const auto cond = ss({0, 1, 0, 0, 0, 1, -0.5, -3, -3}, {0, 0, 1}, {3, 1.5, 0.2}, 3);
        const auto cc = loopRobustness(cond);
        check(!cc.closedLoopStable || cc.gainMarginLower >= 0.0, "lower gain margin is reported");

        // --- Transfer function: (s+2)/((s+1)(s+3)) ---------------------------------------------
        const auto zeroed = ss({0, 1, -3, -4}, {0, 1}, {2, 1}, 2);
        const auto tf = transferFunction(zeroed, 0, 0);
        check(tf.zeros.size() == 1 && near(tf.zeros[0].real(), -2, 1e-10) && near(tf.gain, 1.0, 1e-10), "zero and gain");
        check(tf.relativeDegree == 1 && tf.cancellations.empty(), "relative degree");
        check(tf.denominator.size() == 3 && near(tf.denominator[1], 4, 1e-10) && near(tf.denominator[2], 3, 1e-10), "denominator");
        check(tf.numerator.size() == 2 && near(tf.numerator[0], 1, 1e-10) && near(tf.numerator[1], 2, 1e-10), "numerator");
        const auto unobservable = ss({-1, 0, 0, -2}, {1, 1}, {1, 0}, 2);  // mode -2 unobservable
        const auto ut = transferFunction(unobservable, 0, 0);
        check(ut.cancellations.size() == 1, "pole/zero cancellation reported");
        const auto b = bode(cubic, 0, 0, {0.01, 1.0, 1000.0});
        check(near(b.magnitudeDb[0], 20 * std::log10(2.0), 1e-3) && near(b.phaseDeg[2], -270.0, 0.5), "Bode magnitude and unwrapped phase");
        const auto two = ss({-1, 0, 1, 0, -1, 0, 0, 0, -3}, {1, 0, 0, 0, 1, 0}, {1, 0, 0, 0, 0, 1}, 3, 2, 2);
        const auto ch = channel(two, 1, 1);
        check(ch.states == 3 && ch.inputs == 1 && ch.outputs == 1, "channel extraction");
        givenControllers();
        compensators();
    } catch (const std::exception& error) {
        std::cerr << "loop robustness tests threw: " << error.what() << "\n";
        return 1;
    }
    if (failures) { std::cerr << failures << " loop robustness checks failed\n"; return 1; }
    std::cout << "loop robustness tests passed\n";
    return 0;
}
