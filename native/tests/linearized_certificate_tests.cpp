// core/LinearizedCertificate.hpp: a linear loop with known gains and Floquet multipliers, and the plant of twist_tube.py
// (report section 9.6), where runs from the edge of what is certified must stay within the bound.
#include <dynsyslab/core/LinearizedCertificate.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace core = dynsyslab::core;
namespace {

using cplx = std::complex<double>;
void check(bool ok, const std::string& what) { if (!ok) throw std::runtime_error(what); }

// q' = (-d + i (w + a |q|^2)) q + (0.4 k Im q + i (1 + 0.3 k Re q)) u, with q = x + i y: z(x) = q has a rate that moves with |q|
// when a is not zero, and an input map that turns when k is not zero.
class Pair final : public core::ODESystem {
public:
    Pair(double a, double k) : a_(a), k_(k) { descriptor_.identifier = "test_pair"; descriptor_.stateDimension = 2; descriptor_.stateNames = {"x", "y"}; }
    const core::SystemDescriptor& descriptor() const override { return descriptor_; }
    const core::SystemConfiguration& configuration() const override { return configuration_; }
    std::vector<double> initialState() const override { return {0, 0}; }
    cplx rate(cplx q) const { return {-0.2, 1 + a_ * std::norm(q)}; }
    cplx input(cplx q) const { return {0.4 * k_ * q.imag(), 1 + 0.3 * k_ * q.real()}; }
    void rhs(double t, const double* x, double* d) const override { rhsWithInput(t, x, 0, d); }
    void rhsWithInput(double, const double* x, double u, double* d) const override {
        const cplx q(x[0], x[1]), f = rate(q) * q + input(q) * u;
        d[0] = f.real(); d[1] = f.imag();
    }
    std::vector<double> jacobian(double, const double*) const override { throw std::logic_error("not used"); }
    std::vector<double> inputMatrix(const double* x) const override { const auto b = input({x[0], x[1]}); return {b.real(), b.imag()}; }
    bool invalid(double, const double* x) const override { return std::hypot(x[0], x[1]) > 10; }
private:
    double a_, k_;
    core::SystemDescriptor descriptor_;
    core::SystemConfiguration configuration_;
};

// p - i m of the pair's optimal loop at rate^2 = rho.
cplx gains(cplx mu, double rho) {
    const double s = mu.real(), o = mu.imag(), l2 = std::norm(mu), a0 = std::sqrt(l2 * (l2 + rho));
    const double p = std::sqrt(rho + 2 * a0 + 2 * (s * s - o * o)) + 2 * s;
    return {p, -(a0 - l2 + s * p) / o};
}

template <class F> cplx step(const F& f, double t, cplx q, double h) {
    const auto a = f(t, q), b = f(t + h / 2, q + h / 2 * a), c = f(t + h / 2, q + h / 2 * b), d = f(t + h, q + h * c);
    return q + h / 6 * (a + 2.0 * b + 2.0 * c + d);
}

core::LinearizedCertificateInput input(const Pair& plant, double rho, std::function<cplx(double)> target, std::function<double(double)> ahead, double stop) {
    core::LinearizedCertificateInput in;
    in.psi = [](const double* x) { return cplx(x[0], x[1]); };
    in.inputMap = [&plant](const double* x) { return plant.input({x[0], x[1]}); };
    in.target = [target](double t) { const auto q = target(t); return std::vector<double>{q.real(), q.imag()}; };
    in.law = [&plant, rho, target, ahead](std::size_t, double t, const double* x) {
        const cplx q(x[0], x[1]);
        return ahead(t) - (gains(plant.rate(q), rho) * (q - target(t)) / plant.input(q)).real();
    };
    in.start = 0; in.stop = stop; in.step = 0.1; in.scale = {1, 1};
    return in;
}

}  // namespace

int main() {
    try {
        {   // Constant rate and input map: N(t) is the design loop, whose eigenvalues solve s^2 + a1 s + a0 = 0.
            const Pair plant(0, 0);
            const double rho = 25, pi = 3.14159265358979323846;
            auto in = input(plant, rho, [](double t) { return cplx(0.5 * std::cos(1.3 * t), 0.2); }, [](double) { return 0.0; }, 10);
            in.period = 2 * pi / 1.3;
            in.initialState = in.target(0);
            const auto c = core::certifyLinearized(plant, in);
            const cplx mu = plant.rate(0);
            const double l2 = std::norm(mu), a0 = std::sqrt(l2 * (l2 + rho)), a1 = gains(mu, rho).real() - 2 * mu.real();
            const auto root = std::sqrt(cplx(a1 * a1 / 4 - a0));
            check(c.certified && c.delta < 1e-5 && c.etaMax > 0.1, "a linear loop has no nonlinearity: " + c.reason + " " + std::to_string(c.delta));
            double worst = 1;
            for (const auto sign : {1.0, -1.0}) worst = std::min(worst, std::abs(c.multipliers[0] - std::exp((-a1 / 2 + sign * root) * in.period)));
            check(c.hasMultipliers && worst < 1e-6 && std::abs(c.multipliers[0]) < 1, "Floquet multipliers of a constant loop " + std::to_string(worst));
        }
        {   // The section 9.6 example: a reachable target, exact feedforward, 20 time units.
            const Pair plant(0.6, 1);
            const double rho = 25, h = 0.0025;
            const auto ahead = [](double t) { return 0.4 * std::sin(1.3 * t); };
            std::vector<cplx> grid{cplx(0.8, 0.1)};
            const auto free = [&](double t, cplx q) { return plant.rate(q) * q + plant.input(q) * ahead(t); };
            for (int k = 0; k < 8400; ++k) grid.push_back(step(free, k * h, grid.back(), h));
            const auto target = [&](double t) { const auto k = std::min<std::size_t>(std::size_t(t / h + 1e-9), grid.size() - 1); return step(free, k * h, grid[k], t - k * h); };
            auto in = input(plant, rho, target, ahead, 20);
            in.initialState = in.target(0);
            in.initialState[0] += 0.02;
            const auto c = core::certifyLinearized(plant, in);
            check(c.certified && c.etaMax < 1e-4 && c.nuBound >= c.nuStart && c.nuBound < c.radius, "a small start is certified: " + c.reason + " eta " + std::to_string(c.etaMax) + " bound " + std::to_string(c.nuBound) + " of " + std::to_string(c.radius) + " start " + std::to_string(c.nuStart));
            check(c.nuAllowed > 0.02 && c.nuAllowed < 0.2 && c.decayRate > 0.5, "what is allowed " + std::to_string(c.nuAllowed) + ", decay " + std::to_string(c.decayRate));
            // The gain and delta the independent script reports at this radius range: G delta = 0.12 at 0.02 and 0.62 at 0.1.
            check(c.gain * c.delta / c.radius > 5 && c.gain * c.delta / c.radius < 7.5, "G delta per radius " + std::to_string(c.gain * c.delta / c.radius));
            const cplx start = target(0), b = plant.input(start);
            const double size = std::abs((cplx(in.initialState[0], in.initialState[1]) - start) / b);
            const auto run = [&](double amplitude, double bound) {
                for (int direction = 0; direction < 8; ++direction) {
                    cplx q = start + b * std::polar(amplitude, direction * 0.7853981633974483);
                    const auto closed = [&](double t, cplx p) { const double x[2]{p.real(), p.imag()}; return plant.rate(p) * p + plant.input(p) * in.law(0, t, x); };
                    double most = 0;
                    for (int k = 0; k < 4000; ++k) { q = step(closed, k * 0.005, q, 0.005); const auto d = target((k + 1) * 0.005); most = std::max(most, std::abs((q - d) / plant.input(d))); }
                    check(most <= bound * (1 + 1e-6), "a run left the bound: " + std::to_string(most) + " of " + std::to_string(bound));
                }
            };
            run(size, c.nuBound);
            // Every start up to what is allowed is certified when asked for, and one far beyond is not.
            auto edge = in;
            const auto far = start + b * (0.9 * c.nuAllowed);
            edge.initialState = {far.real(), far.imag()};
            const auto e = core::certifyLinearized(plant, edge);
            check(e.certified, "nine tenths of what is allowed: " + e.reason);
            run(0.9 * c.nuAllowed, e.nuBound);
            const auto away = start + b * 1.0;
            edge.initialState = {away.real(), away.imag()};
            check(!core::certifyLinearized(plant, edge).certified, "a far start is refused");
            // Without feedforward the forcing is left in the bound; with a destabilising law nothing is certified.
            auto bare = in;
            const auto law = in.law;
            bare.law = [law, ahead](std::size_t i, double t, const double* x) { return law(i, t, x) - 0.02 * ahead(t); };
            const auto f = core::certifyLinearized(plant, bare);
            check(f.certified && f.etaMax > 1e-3 && f.nuBound > c.nuBound, "a forcing widens the bound: " + f.reason);
            auto bad = in;
            bad.law = [law, ahead](std::size_t i, double t, const double* x) { return 2 * ahead(t) - law(i, t, x); };
            check(!core::certifyLinearized(plant, bad).certified, "a loop that grows is refused");
        }
        {   // A coordinate that folds on the target between two sampled times, x1 + i x0^2 at x0 = 0: refused, with no multipliers.
            const Pair plant(0, 0);
            auto in = input(plant, 25, [](double t) { return cplx(0.5 * std::sin(1.3 * t + 0.4), 0.2); }, [](double) { return 0.0; }, 10);
            in.psi = [](const double* x) { return cplx(x[1], x[0] * x[0]); };
            in.inputMap = [](const double*) { return cplx(1, 0); };
            in.period = 2 * 3.14159265358979323846 / 1.3;
            in.initialState = in.target(0);
            const auto c = core::certifyLinearized(plant, in);
            check(!c.certified && !c.hasMultipliers && c.reason.find("folds") != std::string::npos, "a fold between samples is seen: " + c.reason);
        }
        std::cout << "linearised certificate tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "linearised certificate tests failed: " << error.what() << "\n";
        return 1;
    }
}
