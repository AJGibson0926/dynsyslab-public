// core/TrackingPrediction.hpp against a plant with closed-form answers.
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/TrackingPrediction.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace core = dynsyslab::core;

namespace {

void check(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }

// x' = v, v' = -x - 0.2 v - c x^3 + u.
class Oscillator final : public core::ODESystem {
public:
    explicit Oscillator(double cubic) : cubic_(cubic) {
        descriptor_.identifier = "test_oscillator";
        descriptor_.stateDimension = 2;
        descriptor_.stateNames = {"x", "v"};
    }
    const core::SystemDescriptor& descriptor() const override { return descriptor_; }
    const core::SystemConfiguration& configuration() const override { return configuration_; }
    std::vector<double> initialState() const override { return {0, 0}; }
    void rhs(double t, const double* x, double* d) const override { rhsWithInput(t, x, 0, d); }
    void rhsWithInput(double, const double* x, double u, double* d) const override {
        d[0] = x[1];
        d[1] = -x[0] - 0.2 * x[1] - cubic_ * x[0] * x[0] * x[0] + u;
    }
    std::vector<double> jacobian(double, const double* x) const override { return {0, 1, -1 - 3 * cubic_ * x[0] * x[0], -0.2}; }
    std::vector<double> inputMatrix(const double*) const override { return {0, 1}; }
    bool invalid(double, const double* x) const override { return std::abs(x[0]) > 10; }
private:
    double cubic_;
    core::SystemDescriptor descriptor_;
    core::SystemConfiguration configuration_;
};

constexpr double kA = 0.3, kW = 0.7, kP = 40, kD = 10;

std::vector<double> target(double t) { return {kA * std::sin(kW * t), kA * kW * std::cos(kW * t)}; }

core::ControlPolicy law(double p, double d) {
    core::ControlPolicy out;
    out.value = [p, d](std::size_t, double t, const double* x) {
        const auto r = target(t);
        return -p * (x[0] - r[0]) - d * (x[1] - r[1]);
    };
    return out;
}

}  // namespace

int main() {
    try {
        core::TrackingOptions o;
        o.stop = 20; o.settle = 8; o.initialState = {0, kA * kW};
        Oscillator linear(0);
        const auto p = core::predictTracking(linear, law(kP, kD), target, o);
        const auto K = p.time.size();
        // On a linear plant the first order is the run, the gains are the law's, and e'' + (0.2 + kD) e' + (1 + kP) e = -u_needed.
        double gap = 0, slow = 0;
        for (std::size_t k = 0; k < K; ++k) {
            gap = std::max(gap, std::abs(p.path[2 * k] - p.target[2 * k] - p.firstOrder[2 * k]));
            check(std::abs(p.gains[2 * k] - kP) < 1e-6 && std::abs(p.gains[2 * k + 1] - kD) < 1e-6 && std::abs(p.damping[k] - kD) < 1e-6, "equivalent gains");
            const double needed = kA * (1 - kW * kW) * std::sin(kW * p.time[k]) + 0.2 * kA * kW * std::cos(kW * p.time[k]);
            check(std::abs(p.inputError[k] + needed) < 1e-4 && p.unreachable[k] < 1e-4, "the input the law lacks");
            if (k > K / 2) slow = p.slowRate[k];
        }
        check(gap < 1e-5, "first order on a linear plant, gap " + std::to_string(gap));
        check(std::abs(slow - kP / kD) < 1e-6, "slow rate kP / kD");
        check(std::abs(p.exponent + 5.1) < 0.3, "exponent " + std::to_string(p.exponent));
        check(p.hasTube && !std::isfinite(p.tubeEnd) && p.radius.back() < 1e-6, "a linear tube shrinks");
        // A bounded unknown input: the tube holds the worst case and is not far above it.
        auto pushed = o;
        pushed.disturbance = 0.5;
        const auto q = core::predictTracking(linear, law(kP, kD), target, pushed);
        const double dc = 0.5 / (1 + kP);
        check(q.halfWidth[2 * (K - 1)] >= dc && q.halfWidth[2 * (K - 1)] < 4 * dc, "the tube of a bounded input, " + std::to_string(q.halfWidth[2 * (K - 1)] / dc));
        // Any pushed run stays inside the tube: the largest response is at the resonance or at rest.
        for (const double rate : {0.0, 1.0, 3.0, 6.0}) {
            core::ControlPolicy noisy;
            const auto base = law(kP, kD).value;
            noisy.value = [base, rate](std::size_t i, double t, const double* x) { return base(i, t, x) + 0.5 * std::cos(rate * t); };
            auto quiet = o;
            quiet.tube = false;
            const auto n = core::predictTracking(linear, noisy, target, quiet);
            for (std::size_t k = 0; k < K; ++k)
                for (std::size_t i = 0; i < 2; ++i)
                    check(std::abs(n.path[2 * k + i] - q.path[2 * k + i]) <= q.halfWidth[2 * k + i] + 1e-7, "a pushed run left the tube");
        }
        // A nonlinear plant: runs that start inside the tube stay inside it.
        Oscillator cubic(4);
        auto wide = o;
        wide.initialRadius = 0.5;
        wide.scale = {0.1, 0.5};
        const auto c = core::predictTracking(cubic, law(kP, kD), target, wide);
        check(c.hasTube && !std::isfinite(c.tubeEnd), "the cubic tube lasts");
        for (int s = 0; s < 8; ++s) {
            auto start = wide;
            start.tube = false;
            start.initialState = {o.initialState[0] + 0.499 * 0.1 * std::cos(0.785398 * s), o.initialState[1] + 0.499 * 0.5 * std::sin(0.785398 * s)};
            const auto run = core::predictTracking(cubic, law(kP, kD), target, start);
            for (std::size_t k = 0; k < K; ++k)
                for (std::size_t i = 0; i < 2; ++i)
                    check(std::abs(run.path[2 * k + i] - c.path[2 * k + i]) <= c.halfWidth[2 * k + i] + 1e-7, "a run left the tube");
        }
        // The bound on the first-order prediction: runs from the box of starts stay within it, and it is not far above the truth.
        auto boxed = wide;
        boxed.initialRadius = 0.2;
        const auto b = core::predictTracking(cubic, law(kP, kD), target, boxed);
        check(b.hasOffset && !std::isfinite(b.offsetEnd), "the bound lasts");
        for (int s = 0; s < 4; ++s) {
            auto start = boxed;
            start.tube = start.bound = false;
            start.initialState = {o.initialState[0] + (s & 1 ? 1 : -1) * 0.199 * 0.1, o.initialState[1] + (s & 2 ? 1 : -1) * 0.199 * 0.5};
            const auto run = core::predictTracking(cubic, law(kP, kD), target, start);
            for (std::size_t k = 0; k < K; ++k)
                for (std::size_t i = 0; i < 2; ++i)
                    check(std::abs(run.path[2 * k + i] - b.target[2 * k + i] - b.firstOrder[2 * k + i]) <= b.offset[2 * k + i] + 1e-6, "a run left the bound");
        }
        const auto one = core::predictTracking(cubic, law(kP, kD), target, o);
        double gapCubic = 0, boundCubic = 0;
        for (std::size_t k = K / 2; k < K; ++k) {
            gapCubic = std::max(gapCubic, std::abs(one.path[2 * k] - one.target[2 * k] - one.firstOrder[2 * k]));
            boundCubic = std::max(boundCubic, one.offset[2 * k]);
        }
        check(gapCubic > 1e-6 && boundCubic >= gapCubic - 1e-6 && boundCubic < 20 * gapCubic, "the bound's size " + std::to_string(boundCubic / gapCubic));
        // Negative damping from the law: not attracting, and the tube does not last.
        const auto bad = core::predictTracking(linear, law(kP, -3), target, o);
        check(bad.exponent > 0.5 && (bad.radius.empty() || !(bad.radius.back() < 1e-6)), "negative damping");
        // A clock: stable below D T = 2, unstable above.
        for (const double clock : {0.15, 0.25}) {
            auto held = law(0, 10);
            held.evaluation = core::ControlEvaluationMode::sampled;
            held.sampleTime = clock;
            const auto r = core::predictTracking(linear, held, target, o);
            check(!r.hasTube && r.sampleTime == clock && (clock < 0.2) == (r.exponent < 0), "the clock rule at " + std::to_string(clock));
        }
        // One conjugate pair, scalar Q and R, in closed form: w = (psi - psi_d) / b, u = -p Re w - m Im w.
        const double s = -0.06, w = 6.28, q0 = 50, r0 = 0.5;
        const std::vector<double> generator{s, -w, w, s};
        for (const double size : {0.1, 1.0, 20.0}) {
            const double phase = 0.7, b0 = size * std::cos(phase), b1 = size * std::sin(phase);
            const auto lqr = core::solveContinuousLQR(generator, {b0, b1}, {q0, 0, 0, q0}, {r0}, 2, 1);
            const double rho = q0 * size * size / r0, l2 = s * s + w * w, a0 = std::sqrt(l2 * (l2 + rho)), a1 = std::sqrt(rho + 2 * a0 + 2 * (s * s - w * w));
            const double pp = a1 + 2 * s, mm = (a0 - l2 + s * pp) / w;
            // u = -K e, e = b w: K e = Re[(p - i m) e / b]
            check(std::abs(lqr.gain[0] - (pp * b0 - mm * b1) / (size * size)) < 1e-7 * (1 + pp / size)
                  && std::abs(lqr.gain[1] - (pp * b1 + mm * b0) / (size * size)) < 1e-7 * (1 + pp / size), "closed-form KLQR of one pair");
        }
        std::cout << "tracking prediction tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "tracking prediction tests failed: " << error.what() << "\n";
        return 1;
    }
}
