// The Van der Pol limit cycle (VanDerPolCycle.hpp) against its known values, and the system's catalogue entry: the
// focus's principal pair, the cycle's lattice and the regions, loaded through the library.
#include <dynsyslab/core/ComplexContinuation.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/VanDerPolCycle.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void cycle() {
    // mu = 1: T = 6.663286859323130 (e.g. Strogatz 2015, sec. 7.5; any accurate integration).
    const auto one = c::vanDerPolCycle(1.0);
    require(std::abs(one.period - 6.663286859323130) < 1e-9, "the period at mu = 1");
    require(std::abs(one.amplitude - 2.00861986087) < 1e-8, "the amplitude at mu = 1");
    // Small mu: omega = 1 - mu^2/16 + 17 mu^4/3072, kappa = -mu + O(mu^3), amplitude 2 + O(mu^2).
    const double mu = 0.05;
    const auto small = c::vanDerPolCycle(mu);
    require(std::abs(small.frequency - (1 - mu * mu / 16 + 17 * std::pow(mu, 4) / 3072)) < 1e-8, "the small-mu frequency");
    require(std::abs(small.floquetExponent + mu) < 1e-3 * mu, "the small-mu Floquet exponent");
    require(std::abs(small.amplitude - 2) < 1e-3, "the small-mu amplitude");
    // Large mu: T = (3 - 2 ln 2) mu + 3 a mu^(-1/3) + O(ln mu / mu), a = 2.338107 (the first zero of Ai(-x)).
    const double big = 50;
    const double relaxation = (3 - 2 * std::log(2.0)) * big + 3 * 2.338107 * std::pow(big, -1.0 / 3);
    require(std::abs(c::vanDerPolCycle(big).period - relaxation) < 0.02 * relaxation, "the relaxation period");
    require(c::vanDerPolCycle(8).floquetExponent < 0, "the cycle attracts");
    bool refused = false;
    try { (void)c::vanDerPolCycle(0); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "mu must be positive");
}

void library() {
    c::SystemConfiguration configuration;
    configuration.identifier = "van_der_pol";
    configuration.parameters = {{"mu", 1.0}};
    const auto vdp = c::createSystem(configuration);
    const auto bank = c::libraryEigenfunctionBank(*vdp, {"principal", "principal_conjugate"}, {30});
    const auto rates = bank.spectrum.continuousRates();
    require(rates.size() == 2 && std::abs(rates[0] - std::complex<double>(0.5, std::sqrt(0.75))) < 1e-12, "the focus's eigenvalue");
    const auto psi = c::libraryEigenfunctions(*vdp, {"principal"});
    const std::vector<double> near{0.05, -0.03, 0.2, 0.1};
    require(c::eigenfunctionGeneratorResidual(*vdp, psi, near).front() < 1e-6, "the series is an eigenfunction near the origin");
    bool lattice = false, c0 = false;
    for (const auto& region : bank.spectrum.regions()) {
        if (region.name == "cycle_lattice") {
            lattice = region.pieces.size() == 36;
            const auto kappa = c::vanDerPolCycle(1.0).floquetExponent, omega = c::vanDerPolCycle(1.0).frequency;
            bool found = false;
            for (const auto& p : region.pieces)
                found = found || (std::abs(p.realLow - 2 * kappa) < 1e-12 && std::abs(p.imagLow + 3 * omega) < 1e-12);
            lattice = lattice && found;
        }
        c0 = c0 || region.name == "interior_c0";
    }
    require(lattice && c0, "the cycle's lattice and the interior's regions are loaded");
    require(!bank.spectrum.lattices().empty(), "the focus's lattice");
    configuration.parameters = {{"mu", 3.0}};   // a node at the origin: no principal pair, the cycle still applies
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*c::createSystem(configuration), {"principal"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "mu > 2: the origin is a node and the focus entry does not apply");
}

}  // namespace

std::unique_ptr<c::ODESystem> vanDerPol(double mu) {
    c::SystemConfiguration configuration;
    configuration.identifier = "van_der_pol";
    configuration.parameters = {{"mu", mu}};
    return c::createSystem(configuration);
}

// The focus's principal eigenfunction on the real plane, continued along the backward flow (ComplexContinuation.hpp), at
// real states (point x state, real).
std::vector<std::complex<double>> continued(const c::ODESystem& system, const std::vector<double>& states) {
    const auto s = c::libraryPrincipalSeries(system, "principal", 40);
    return c::continueComplexified(s.field, s.series, 0, s.rate, std::vector<std::complex<double>>(states.begin(), states.end())).values;
}

void eigenfunctions() {
    // Approximate entries load only when named.
    const auto one = vanDerPol(1.0);
    for (const auto& psi : c::libraryEigenfunctions(*one)) require(psi.descriptor().name.find("averaged") == std::string::npos,
                                                                    "a default load holds exact entries alone");
    // The exact pair inside the cycle at mu = 1: psi(phi_T(x)) = e^{lambda T} psi(x) along the real flow, from states well
    // beyond the series' disc (the cycle's amplitude is 2.009).
    const auto lambda = std::complex<double>(0.5, std::sqrt(0.75));
    for (const auto& x0 : std::vector<std::vector<double>>{{0.9, 0.0}, {-0.6, 1.1}, {1.4, -0.4}}) {
        c::IntegrationOptions io;
        io.finalTime = 1; io.outputStep = 1; io.relativeTolerance = 1e-12; io.absoluteTolerance = 1e-14;
        io.method = c::IntegrationMethod::dormandPrince853;
        const auto run = c::integrate(*one, x0, 1, io);
        const std::vector<double> later(run.state(0, run.sampleCount - 1), run.state(0, run.sampleCount - 1) + 2);
        const auto values = continued(*one, {x0[0], x0[1], later[0], later[1]});
        require(std::abs(values[1] - std::exp(lambda) * values[0]) < 1e-6 * std::abs(values[1]), "the continued pair is an eigenfunction");
    }
    // First-order averaging: principal_averaged differs from the exact pair by relative O(mu).
    const auto error = [&](double mu) {
        const auto system = vanDerPol(mu);
        const auto averaged = c::libraryEigenfunctions(*system, {"principal_averaged"}).front();
        const std::vector<double> states{0.6, 0.0, 0.0, 1.0, -0.9, -0.5};
        const auto exact = continued(*system, states);
        double worst = 0;
        for (std::size_t k = 0; k < 3; ++k)
            worst = std::max(worst, std::abs(averaged.evaluate(states.data() + 2 * k).front() - exact[k]) / std::abs(exact[k]));
        return worst;
    };
    const double coarse = error(0.2), fine = error(0.05);
    require(coarse < 0.5 && fine < 0.15 && fine < coarse / 2.5, "the averaged principal mode is accurate to O(mu)");
}

// The repelling node (mu > 2): its slow and fast modes, and the fast mode's resonances lambda_f^2 = n.
void node() {
    const auto three = vanDerPol(3.0);
    const auto modes = c::libraryEigenfunctions(*three, {"principal_slow", "principal_fast"});
    const double slow = (3 - std::sqrt(5.0)) / 2, fast = (3 + std::sqrt(5.0)) / 2;
    require(std::abs(modes[0].eigenvalue().continuous - slow) < 1e-12 && std::abs(modes[1].eigenvalue().continuous - fast) < 1e-12,
            "the node's rates, lambda_s lambda_f = 1");
    const std::vector<double> near{0.05, -0.02, -0.03, 0.04};
    for (const auto r : c::eigenfunctionGeneratorResidual(*three, modes, near)) require(r < 1e-6, "the node's series are eigenfunctions");
    const auto resonant = vanDerPol(3 / std::sqrt(2.0));   // lambda_f^2 = 2
    require(!c::libraryEigenfunctions(*resonant, {"principal_slow"}).empty(), "the slow mode is never resonant");
    bool refused = false;
    try { (void)c::libraryEigenfunctions(*resonant, {"principal_fast"}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "at mu = 3/sqrt(2) the fast mode is resonant and does not apply");
}

// The averaged entries' generator residuals: first order falls like mu, second order like mu^2.
void averaging() {
    const std::vector<double> states{1.0, 0.5, 2.5, 0.0, 0.5, -1.2, -1.5, 1.0, 3.0, -2.0};
    const auto residual = [&](double mu, const std::string& id) {
        const auto system = vanDerPol(mu);
        return c::eigenfunctionGeneratorResidual(*system, c::libraryEigenfunctions(*system, {id}), states).front();
    };
    for (const auto& [first, second] : {std::pair<std::string, std::string>{"isostable_averaged", "isostable_second_order"},
                                         std::pair<std::string, std::string>{"isochron_averaged", "isochron_second_order"}}) {
        const double a1 = residual(0.1, first), b1 = residual(0.05, first), a2 = residual(0.1, second), b2 = residual(0.05, second);
        require(a1 / b1 > 1.6 && a1 / b1 < 2.5, first + " is accurate to first order");
        require(a2 / b2 > 3.2 && a2 / b2 < 5.0, second + " is accurate to second order");
        require(a2 < a1 / 3, second + " improves on " + first);
    }
}

int main() {
    try {
        cycle();
        library();
        eigenfunctions();
        node();
        averaging();
        std::cout << "van der pol tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "van der pol tests failed: " << error.what() << "\n";
        return 1;
    }
}
