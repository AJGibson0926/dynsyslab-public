// The pendulum's bias torque: theta'' + beta theta' + sin(theta) = b + gamma cos(omega t), the RCSJ model of a current-biased
// Josephson junction (Josephson 1962, Phys. Lett. 1:251; Stewart 1968, Appl. Phys. Lett. 12:277; McCumber 1968, J. Appl.
// Phys. 39:3113; Levi, Hoppensteadt & Miranker 1978, Q. Appl. Math. 36:167). Checks that a zero bias changes nothing, that a
// nonzero bias moves the equilibria to sin(theta) = b with the saddle's rates obeying
// lambda_u + lambda_s = -beta and lambda_u lambda_s = -sqrt(1 - b^2), that the known spectra are withdrawn, and that the
// flip cascade can follow the bias as its parameter (core/ForcedPeriodicOrbits.hpp, DrivenFamily).
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        const double pi = std::acos(-1.0), beta = 0.5;
        const auto junction = [&](double gamma, const double* bias) {
            SystemConfiguration c;
            c.identifier = "nonlinear_pendulum";
            c.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 1.0}, {"damping_n_m_s", beta}};
            if (bias) c.parameters["bias_torque_n_m"] = *bias;
            c.driver = {gamma, 1 / (3 * pi), 0.0};   // omega = 2/3
            return c;
        };
        {   // Zero bias: the same field, map, fingerprint and knowledge as no bias at all.
            const double zero = 0.0;
            const auto plain = createSystem(junction(0.0, nullptr)), biased = createSystem(junction(0.0, &zero));
            require(plain->configuration().parameters.count("bias_torque_n_m") == 0, "an unset bias is not recorded");
            require(equationsFingerprint(createSystem(junction(0.0, nullptr))->configuration()) ==
                        equationsFingerprint(plain->configuration()), "fingerprint is stable");
            StroboscopicSettings s;
            s.angles = {0};
            const SinusoidalDriver drive{1.07, 1 / (3 * pi), 0.0};
            for (const std::vector<double> x : {std::vector<double>{0.3, -0.2}, std::vector<double>{2.9, 1.4}}) {
                double fa[2], fb[2];
                plain->rhs(0.4, x.data(), fa);
                biased->rhs(0.4, x.data(), fb);
                require(fa[0] == fb[0] && fa[1] == fb[1], "zero bias: identical field");
                std::vector<double> ma, mb;
                const auto pa = stroboscopicMap(*plain, drive, s, x, &ma), pb = stroboscopicMap(*biased, drive, s, x, &mb);
                require(pa == pb && ma == mb, "zero bias: identical stroboscopic map and monodromy");
            }
            const auto ka = plain->dynamicalKnowledge(), kb = biased->dynamicalKnowledge();
            require(ka.eigenfunctions.size() == kb.eigenfunctions.size(), "zero bias: same catalogue entries");
            for (std::size_t i = 0; i < ka.eigenfunctions.size(); ++i)
                require(ka.eigenfunctions[i].applicable == kb.eigenfunctions[i].applicable, "zero bias: same applicability");
            const auto ea = ka.equilibriumGuides({-4, -1}, {4, 1}), eb = kb.equilibriumGuides({-4, -1}, {4, 1});
            require(ea.size() == 3 && eb.size() == 3, "zero bias: equilibria at -pi, 0, pi");
            for (std::size_t i = 0; i < ea.size(); ++i) require(ea[i].state == eb[i].state, "zero bias: same equilibria");
            // The amplitude family and the original overload are the same search.
            FlipCascadeOptions o;
            o.amplitudeStart = 1.05;
            o.amplitudeEnd = 1.10;
            o.initialStep = 0.002;
            o.levels = 1;
            o.settlePeriods = 500;
            const std::shared_ptr<const ODESystem> undriven = createSystem(junction(0.0, nullptr));
            const auto direct = flipCascadeReport(*undriven, drive, s, {0.0, 0.0}, o);
            const auto viaFamily = flipCascadeReport(
                [&](double a) { auto d = drive; d.amplitude = a; return std::make_pair(undriven, d); }, s, {0.0, 0.0}, o);
            require(direct.flips.size() == viaFamily.flips.size() && direct.stopReason == viaFamily.stopReason,
                    "amplitude family: same outcome");
            for (std::size_t i = 0; i < direct.flips.size(); ++i)
                require(direct.flips[i].amplitude == viaFamily.flips[i].amplitude, "amplitude family: identical flips");
        }
        {   // b = 0.3: the centre at asin(b), the saddle at pi - asin(b), and its rates.
            const double b = 0.3;
            const SystemConfiguration c = junction(0.0, &b);
            const auto system = createSystem(c);
            require(system->configuration().parameters.at("bias_torque_n_m") == b, "a set bias is recorded");
            const auto k = system->dynamicalKnowledge();
            const auto seeds = k.equilibriumGuides({-1, -1}, {2 * pi - 1, 1});
            const double saddle = pi - std::asin(b), centre = std::asin(b);
            bool foundSaddle = false, foundCentre = false;
            for (const auto& g : seeds) {
                double f[2];
                system->rhs(0, g.state.data(), f);
                require(std::abs(f[0]) + std::abs(f[1]) < 1e-14, "equilibrium seeds are equilibria");
                foundSaddle = foundSaddle || std::abs(g.state[0] - saddle) < 1e-15;
                foundCentre = foundCentre || std::abs(g.state[0] - centre) < 1e-15;
            }
            require(seeds.size() == 2 && foundSaddle && foundCentre, "equilibria theta_s = pi - asin b and asin b");
            const std::vector<double> xs{saddle, 0.0};
            const auto J = system->jacobian(0, xs.data());
            const double tr = J[0] + J[3], det = J[0] * J[3] - J[1] * J[2];
            const double disc = std::sqrt(tr * tr - 4 * det), lu = (tr + disc) / 2, ls = (tr - disc) / 2;
            require(lu > 0 && ls < 0, "a saddle");
            require(std::abs(lu + ls + beta) < 1e-14, "lambda_u + lambda_s = -beta (|lambda_s| - lambda_u = beta)");
            require(std::abs(lu * ls + std::sqrt(1 - b * b)) < 1e-14, "lambda_u lambda_s = -sqrt(1 - b^2)");
            // The catalogue's spectra are those of the unbiased pendulum: none applies, with or without damping.
            for (const auto& e : k.eigenfunctions) require(!e.applicable, "biased: no catalogue eigenfunction applies");
            for (const auto& e : k.spectralSets) require(!e.applicable, "biased: no catalogue spectral set applies");
            SystemConfiguration free = c;
            free.parameters["damping_n_m_s"] = 0;
            const auto conservative = createSystem(free);
            for (const auto& e : conservative->dynamicalKnowledge().eigenfunctions)
                require(!e.applicable, "biased, undamped: the pendulum's energy and phases do not apply");
            // The tilted energy H = v^2/2 + 1 - cos(theta) - b theta is the undamped invariant.
            std::vector<InvariantGuide> guides;
            for (const auto& g : conservative->dynamicalKnowledge().invariantGuides)
                if (g.label == "Pendulum saddle energy") guides.push_back(g);
            require(guides.size() == 1, "tilted energy guide");
            const std::vector<double> x{0.7, 0.4};
            double f[2];
            conservative->rhs(0, x.data(), f);
            const double h = 1e-6;
            const double dH = (guides[0].value({x[0] + h * f[0], x[1] + h * f[1]}) -
                               guides[0].value({x[0] - h * f[0], x[1] - h * f[1]})) / (2 * h);
            require(std::abs(dH) < 1e-9, "tilted energy is conserved");
            // |b| > 1: the running state, no equilibrium.
            const double strong = 1.2;
            require(createSystem(junction(0.0, &strong))->dynamicalKnowledge().equilibriumGuides({-4, -1}, {4, 1}).empty(), "no equilibria for |b| > 1");
        }
        {   // The bias as the bifurcation parameter: the gamma-flip at b = 0.3 lies on a flip curve, so following b at that
            // gamma from below finds the same point again.
            const double b = 0.3;
            const SystemConfiguration base = junction(0.0, &b);
            const std::shared_ptr<const ODESystem> system = createSystem(base);
            StroboscopicSettings s;
            s.angles = {0};
            SinusoidalDriver drive{1.70, 1 / (3 * pi), 0.0};
            FlipCascadeOptions o;
            o.amplitudeStart = 1.70;
            o.amplitudeEnd = 1.80;
            o.initialStep = 0.002;
            o.levels = 1;
            o.settlePeriods = 1000;
            const auto inGamma = flipCascadeReport(*system, drive, s, {0.0, 0.0}, o);
            require(inGamma.flips.size() == 1, "a flip in gamma at b = 0.3");
            const double gamma1 = inGamma.flips[0].amplitude;
            drive.amplitude = gamma1;
            const auto family = [&](double mu) {
                SystemConfiguration at = base;
                at.parameters["bias_torque_n_m"] = mu;
                return std::make_pair(std::shared_ptr<const ODESystem>(createSystem(at)), drive);
            };
            // Which side of the curve is attracting is not assumed: search from the side where the orbit is a sink.
            FlipCascadeResult inBias;
            for (const double from : {b - 0.01, b + 0.01}) {
                FlipCascadeOptions ob = o;
                ob.amplitudeStart = from;
                ob.amplitudeEnd = 2 * b - from;
                ob.initialStep = 0.0005;
                ob.settlePeriods = 200;
                inBias = flipCascadeReport(family, s, inGamma.flips[0].orbit.points[0], ob);
                if (inBias.flips.size() == 1) break;
                std::cerr << "bias search from " << from << ": " << inBias.stopReason << '\n';
            }
            require(inBias.flips.size() == 1, "a flip in the bias at gamma_1");
            require(std::abs(inBias.flips[0].amplitude - b) < 1e-8, "the bias flip lies on the gamma flip's curve");
        }
        std::cout << "josephson bias tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
