// The tracking certificate with the linearised loop as nominal loop (core/LinearizedCertificate.hpp; TRACKING_PREDICTION.md,
// statement 14).
#include <dynsyslab/core/LinearizedCertificate.hpp>

#include "TargetTube.hpp"

#include <stdexcept>

namespace dynsyslab::core {
namespace {

using cplx = std::complex<double>;
using State = std::vector<double>;
using tube::Matrix2;
constexpr double kPi = 3.14159265358979323846;

struct Along {   // the target at one time
    double t{};
    State x;
    cplx z, zDot, b, turning;
};

struct Loop {
    const ODESystem& plant;
    const LinearizedCertificateInput& in;
    mutable double orientation{};   // of z on the target, from the first time looked at

    State target(double t) const { return in.target(std::max(t, in.start)); }   // it may not be defined before the run
    Along at(double t) const {
        Along a;
        a.t = t; a.x = target(t);
        a.z = in.psi(a.x.data()); a.b = in.inputMap(a.x.data());
        if (!(std::abs(a.b) > 0)) throw std::runtime_error("the input does not act on the coordinate on the target at t = " + std::to_string(t));
        const double h = 1e-5 * std::max(1.0, std::abs(t)), from = std::max(t - h, in.start), width = t + h - from;
        const auto before = target(from), after = target(t + h);
        a.zDot = (in.psi(after.data()) - in.psi(before.data())) / width;
        a.turning = (in.inputMap(after.data()) - in.inputMap(before.data())) / width / a.b;
        return a;
    }
    cplx nu(const Along& a, const State& x) const { return (in.psi(x.data()) - a.z) / a.b; }
    // F(t, nu(x)): nu' along the closed loop, from the plant and the law themselves.
    cplx rate(const Along& a, const State& x) const {
        State F(2);
        plant.rhsWithInput(a.t, x.data(), in.law(0, a.t, x.data()), F.data());
        cplx zDot = 0;
        for (std::size_t j = 0; j < 2; ++j) {
            const double h = 1e-6 * in.scale[j];
            auto up = x, down = x; up[j] += h; down[j] -= h;
            zDot += (in.psi(up.data()) - in.psi(down.data())) / (2 * h) * F[j];
        }
        return (zDot - a.zDot) / a.b - a.turning * nu(a, x);
    }
    // N(t): the derivatives of F and of nu along each state, and the first times the inverse of the second.
    Matrix2 linear(const Along& a) const {
        cplx f[2], v[2];
        for (std::size_t j = 0; j < 2; ++j) {
            const double h = 1e-4 * in.scale[j];
            auto up = a.x, down = a.x; up[j] += h; down[j] -= h;
            f[j] = (rate(a, up) - rate(a, down)) / (2 * h);
            v[j] = (nu(a, up) - nu(a, down)) / (2 * h);
        }
        const double det = v[0].real() * v[1].imag() - v[1].real() * v[0].imag();
        // A fold between two sampled times shows as a change of sign. Beyond it nu is another coordinate, and a transition
        // matrix or a multiplier carried across would mean nothing.
        if (orientation == 0) orientation = det;
        if (!(std::abs(det) > 1e-10 * std::abs(v[0]) * std::abs(v[1])) || det * orientation < 0)
            throw std::runtime_error("the coordinate folds on the target at t = " + std::to_string(a.t));
        return tube::product({f[0].real(), f[1].real(), f[0].imag(), f[1].imag()},
            {v[1].imag() / det, -v[1].real() / det, -v[0].imag() / det, v[0].real() / det});
    }
};

cplx image(const Matrix2& M, cplx v) { return {M[0] * v.real() + M[1] * v.imag(), M[2] * v.real() + M[3] * v.imag()}; }

// The tube |nu| <= r at every sampled time, and the largest departures from the linearised loop in it.
struct Tube {
    const Loop& loop;
    std::vector<Along> along;
    std::vector<Matrix2> linear;
    std::vector<cplx> rest;          // F(t, 0)
    std::vector<double> memo;        // the distance found last along each ray
    double memoRadius{};

    double distance(std::size_t i, std::size_t ray, double radius) {
        const auto& a = along[i];
        const auto& in = loop.in;
        const double angle = 2 * kPi * double(ray) / double(in.rays);
        const double dx = std::cos(angle) * in.scale[0], dy = std::sin(angle) * in.scale[1];
        return tube::reach([&](double s) {
            const State x{a.x[0] + s * dx, a.x[1] + s * dy};
            return tube::inside(in.lower, in.upper, x) ? std::abs(loop.nu(a, x)) : INFINITY;
        }, radius, memo[i * in.rays + ray] * (memoRadius > 0 ? radius / memoRadius : 1));
    }
    // Empty when the tube could be measured; otherwise why not.
    std::string measure(double radius, double& delta, std::vector<double>& nonlinearity) {
        const auto& in = loop.in;
        delta = 0;
        nonlinearity.clear();
        std::vector<double> found(memo.size());
        for (std::size_t i = 0; i < along.size(); ++i) {
            const auto& a = along[i];
            double worst = 0;
            for (std::size_t ray = 0; ray < in.rays; ++ray) {
                const double s = found[i * in.rays + ray] = distance(i, ray, radius);
                if (s < 0) return "leaves the trusted domain at t = " + std::to_string(a.t);
                const double angle = 2 * kPi * double(ray) / double(in.rays);
                double previous = 0;
                for (const double part : {0.25, 0.5, 0.75, 1.0}) {   // |nu| must grow along the ray: the tube is star-shaped
                    const State x{a.x[0] + part * s * std::cos(angle) * in.scale[0], a.x[1] + part * s * std::sin(angle) * in.scale[1]};
                    const cplx v = loop.nu(a, x);
                    if (std::abs(v) < previous * (1 - 1e-6)) return "is not star-shaped about the target at t = " + std::to_string(a.t);
                    previous = std::abs(v);
                    worst = std::max(worst, std::abs(loop.rate(a, x) - rest[i] - image(linear[i], v)) / std::abs(v));
                }
            }
            if (!std::isfinite(worst)) return "reaches a state where the law is undefined at t = " + std::to_string(a.t);
            nonlinearity.push_back(worst);
            delta = std::max(delta, worst);
        }
        memo = std::move(found);
        memoRadius = radius;
        return {};
    }
};

}  // namespace

LinearizedCertificate certifyLinearized(const ODESystem& plant, const LinearizedCertificateInput& in) {
    if (plant.descriptor().stateDimension != 2) throw std::invalid_argument("linearised certificate: two states only");
    if (in.scale.size() != 2 || in.initialState.size() != 2) throw std::invalid_argument("linearised certificate: scale and initial state per state");
    if (!(in.stop > in.start) || !(in.step > 0)) throw std::invalid_argument("linearised certificate: start < stop and a positive step");
    LinearizedCertificate out;
    const Loop loop{plant, in};
    Tube tubes{loop, {}, {}, {}, {}, 0};
    try {
        const auto count = std::size_t(std::floor((in.stop - in.start) / in.step + 1e-9));
        double fastest = std::max(in.loopRate, std::abs(in.lambda));
        for (std::size_t k = 0; k <= count; ++k) {
            tubes.along.push_back(loop.at(in.start + in.step * double(k)));
            const auto& a = tubes.along.back();
            tubes.linear.push_back(loop.linear(a));
            tubes.rest.push_back(loop.rate(a, a.x));
            out.time.push_back(a.t);
            out.forcing.push_back(std::abs(tubes.rest.back()));
            out.etaMax = std::max(out.etaMax, out.forcing.back());
            fastest = std::max(fastest, tube::norm(tubes.linear.back()));
        }
        const auto N = [&](double t) { return loop.linear(loop.at(t)); };
        const auto steps = [&](double span) {   // a tenth of the fastest time, within reason
            return std::clamp<std::size_t>(std::size_t(std::ceil(span * fastest / 0.1)), 400, 8000);
        };
        const auto n = steps(in.stop - in.start);
        const auto g = tube::gains(tube::transitions(N, in.start, in.stop, n), (in.stop - in.start) / double(n));
        out.gain = g.integral; out.peak = g.peak; out.decayRate = g.decay;
        if (in.period > 0) {
            Matrix2 P{1, 0, 0, 1};
            for (const auto& step : tube::transitions(N, in.start, in.start + in.period, steps(in.period))) P = tube::product(step, P);
            const double half = (P[0] + P[3]) / 2, det = P[0] * P[3] - P[1] * P[2];
            const cplx root = std::sqrt(cplx(half * half - det));
            out.multipliers = {half + root, half - root};
            out.hasMultipliers = true;
        }
    } catch (const std::runtime_error& error) { out.reason = error.what(); return out; }
    if (!std::isfinite(out.gain)) { out.reason = "the linearised loop does not decay"; return out; }
    if (out.hasMultipliers && !(std::abs(out.multipliers[0]) < 1 && std::abs(out.multipliers[1]) < 1)) {
        out.reason = "a Floquet multiplier of the linearised loop is outside the unit circle";
        return out;
    }
    const auto& first = tubes.along.front();
    out.nuStart = std::abs(loop.nu(first, in.initialState));
    // Start just above the smallest bound possible (delta = 0), or a thousandth of a state unit when that is zero.
    auto nudge = first.x; nudge[0] += 1e-3 * in.scale[0];
    double r = std::max(1.02 * (out.peak * out.nuStart + out.gain * out.etaMax), std::abs(loop.nu(first, nudge)));
    tubes.memo.assign(tubes.along.size() * in.rays, 0.0);
    const auto measured = [&](double radius, double& delta, std::vector<double>& nonlinearity) {
        auto why = tubes.measure(radius, delta, nonlinearity);
        if (why.empty() && out.gain * delta < 1)
            out.nuAllowed = std::max(out.nuAllowed, (radius * (1 - out.gain * delta) - out.gain * out.etaMax) / out.peak);
        return why;
    };
    for (int iteration = 0; iteration < 40; ++iteration) {
        const auto why = measured(r, out.delta, out.nonlinearity);
        out.radius = r;
        if (!why.empty()) { out.reason = "the tube |nu| <= " + std::to_string(r) + " " + why; return out; }
        const double product = out.gain * out.delta;
        if (!(product < 1)) {
            out.reason = "the loop is too nonlinear over the tube |nu| <= " + std::to_string(r) + ": G delta = " + std::to_string(product);
            return out;
        }
        out.nuBound = (out.peak * out.nuStart + out.gain * out.etaMax) / (1 - product);
        if (out.nuBound < r) { out.certified = true; break; }
        r = std::max(1.15 * r, 1.05 * out.nuBound);
    }
    if (!out.certified) { out.reason = "the radius did not settle"; return out; }
    out.halfWidth.assign(tubes.along.size() * 2, 0.0);
    const double reachRadius = std::max(out.nuBound, 1e-300);
    for (std::size_t i = 0; i < tubes.along.size(); ++i) for (std::size_t ray = 0; ray < in.rays; ++ray) {
        const double s = out.nuBound > 0 ? tubes.distance(i, ray, reachRadius) : 0, angle = 2 * kPi * double(ray) / double(in.rays);
        if (s < 0) continue;
        out.halfWidth[i * 2] = std::max(out.halfWidth[i * 2], std::abs(s * std::cos(angle) * in.scale[0]));
        out.halfWidth[i * 2 + 1] = std::max(out.halfWidth[i * 2 + 1], std::abs(s * std::sin(angle) * in.scale[1]));
    }
    // How far off the target a run may start: larger radii, until one fails.
    for (int k = 0; k < 14; ++k) {
        double delta = 0;
        std::vector<double> unused;
        if (!measured(r *= 1.35, delta, unused).empty() || out.gain * delta >= 1) break;
    }
    return out;
}

}  // namespace dynsyslab::core
