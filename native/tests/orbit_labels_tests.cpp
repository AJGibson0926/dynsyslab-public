// Tests of sweep orbit labels: cyclic structure, Floquet multiplier, aligned addresses, attractor identity
// and label sidecars (core/OrbitLabels.hpp, core/SweepOrbitLabels.hpp).
#include <dynsyslab/core/OrbitLabels.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        using namespace dynsyslab::core;
        const double pi = std::acos(-1.0);
        std::mt19937 random(7);
        std::uniform_real_distribution<double> unit(0.0, 1.0);
        {   // A period-4 cycle, a 2-band and a 1-band "chaotic" cloud (planar samples).
            std::vector<double> cycle, banded, cloud;
            const double points[4][2]{{0, 0}, {1, 2}, {0.5, 1}, {2, 0.3}};
            for (int n = 0; n < 128; ++n) {
                cycle.push_back(points[n % 4][0]); cycle.push_back(points[n % 4][1]);
                banded.push_back((n % 2) * 3 + unit(random)); banded.push_back(unit(random));
                cloud.push_back(unit(random)); cloud.push_back(unit(random));
            }
            OrbitCycleOptions options;
            const auto a = orbitCycles(cycle.data(), 128, 2, options);
            require(a.period == 4 && a.bands == 4 && std::abs(a.centroids[2] - 1) < 1e-12, "period-4 cycle");
            const auto b = orbitCycles(banded.data(), 128, 2, options);
            require(b.period == 0 && b.bands == 2 && b.centroids[2] > 3, "two cyclic bands");
            require(orbitCycles(cloud.data(), 128, 2, options).bands == 1, "one band");
            std::vector<double> many;      // 64 short pieces of a curve visited in turn
            for (int n = 0; n < 1024; ++n) { const double s = (n * 27 % 64) * 0.7 + 0.1 * unit(random); many.push_back(s); many.push_back(std::sin(0.1 * s)); }
            const auto m = orbitCycles(many.data(), 1024, 2, options);
            require(m.period == 0 && m.bands == 64, "sixty-four bands");
            // An angle wrapped across +-pi is still one periodic point.
            std::vector<double> wrapped;
            for (int n = 0; n < 16; ++n) { wrapped.push_back(n % 2 ? pi - 1e-9 : -pi + 1e-9); wrapped.push_back(0.1); }
            options.angles = {0};
            require(orbitCycles(wrapped.data(), 16, 2, options).period == 1, "angles compared modulo 2 pi");
        }
        {   // Linear damped driven oscillator: D P = exp(A T), multipliers exp((-delta/2 +- i w) T), |z| = exp(-delta T / 2).
            const double T = 2 * pi, delta = 0.5;
            SystemConfiguration c;
            c.identifier = "duffing";
            c.parameters = {{"delta", delta}, {"alpha", -1.0}, {"beta", 0.0}};
            c.driver = {0.7, 1 / T, 0.4};
            const auto system = createSystem(c);
            OrbitDynamicsOptions options;
            const auto d = orbitDynamics(*system, 1 / T, 0.0, {0.3, -0.2}, 1, options);
            require(d.kind == "floquet" && std::abs(std::abs(d.multiplier) - std::exp(-delta * T / 2)) < 1e-5, "Floquet modulus");
            const auto l = orbitDynamics(*system, 1 / T, 0.0, {0.3, -0.2}, 0, options);
            require(l.kind == "lyapunov" && std::abs(l.exponent + delta * T / 2) < 1e-2, "Lyapunov exponent of a linear flow");
        }
        {   // Addresses: period 1 -> 2 -> 2 with the bands listed the other way round, then period 4.
            const std::vector<double> one{0, 0}, two{-1, 0, 1, 0}, swapped{1.1, 0, -1.1, 0}, four{-1.2, 0, 1.2, 0, -0.9, 0, 0.9, 0};
            std::vector<LabelledOrbit> orbits{{"a", 1.0, 1, one.data(), 1, {}}, {"a", 2.0, 2, two.data(), 2, {}},
                                              {"a", 3.0, 2, swapped.data(), 2, {}}, {"a", 4.0, 4, four.data(), 2, {}}};
            const auto shift = alignAddresses(orbits, 2, {});
            require(shift[1] == 0 && shift[2] == 1, "address follows the band through a relabelling");
            // Orbit 4: address a has class (a - r) mod 4, and addresses 0, 2 must sit in band "-1" (address 0 of orbit 3 = class 1).
            const auto classOf = [&](std::size_t address) { return (address + 4 - shift[3]) % 4; };
            require(four[classOf(0) * 2] < 0 && four[classOf(2) * 2] < 0 && four[classOf(1) * 2] > 0, "doubled bands keep their parent address");
        }
        {   // Identity: one attractor from two sweeps; a mirror pair; a jump along a chain.
            const std::vector<double> left{-0.5, 0}, right{0.5, 0}, far{2.5, 0};
            std::vector<LabelledOrbit> orbits{{"s1", 1.0, 1, left.data(), 1, {0, -1}}, {"s2", 1.0, 1, left.data(), 1, {0, -1}},
                                              {"s3", 1.0, 1, right.data(), 1, {0, 1}}, {"s1", 1.1, 1, left.data(), 1, {0, -1}},
                                              {"s1", 1.2, 1, far.data(), 1, {0, -1}}};
            const auto identity = attractorIdentity(orbits, 2, {}, 1e-9);
            require(identity.component[0] == identity.component[1] && identity.component[0] == identity.component[3], "same attractor");
            require(identity.component[2] != identity.component[0] && identity.component[4] != identity.component[0], "distinct attractors");
            require(identity.twin[identity.component[0]] == static_cast<long>(identity.component[2]), "mirror twins paired");
        }
        {   // Twins of many attractors: the same pairs as comparing every one with every other.
            const std::size_t count = 3000;
            std::vector<double> at(2 * count);
            std::vector<LabelledOrbit> orbits(count);
            for (std::size_t i = 0; i < count; ++i) {   // chains of one to five orbits, each somewhere else
                const std::size_t chain = i / 5 * 5 + (unit(random) < 0.3 ? i % 5 : 0);
                at[2 * i] = double(chain);
                orbits[i] = {"c" + std::to_string(chain), std::floor(400 * unit(random)) / 100, 1, at.data() + 2 * i, 0.1,
                             {int(chain % 3), int(chain / 5 % 3) - 1}};
            }
            const auto identity = attractorIdentity(orbits, 2, {}, 1e-9);
            const std::size_t n = identity.size.size();
            std::vector<double> low(n, 1e9), high(n, -1e9);
            std::vector<OrbitClass> kind(n);
            for (std::size_t i = 0; i < count; ++i) {
                const auto c = identity.component[i];
                low[c] = std::min(low[c], orbits[i].coordinate); high[c] = std::max(high[c], orbits[i].coordinate); kind[c] = orbits[i].kind;
            }
            std::vector<long> twin(n, -1);
            std::size_t pairs = 0;
            for (std::size_t a = 0; a < n; ++a) {
                if (!kind[a].parity || twin[a] >= 0) continue;
                double best = -1;
                long chosen = -1;
                for (std::size_t b = 0; b < n; ++b) {
                    if (twin[b] >= 0 || kind[b].family != kind[a].family || kind[b].parity != -kind[a].parity) continue;
                    const double overlap = std::min(high[a], high[b]) - std::max(low[a], low[b]);
                    if (overlap >= 0 && overlap > best) { best = overlap; chosen = long(b); }
                }
                if (chosen >= 0) { twin[a] = chosen; twin[std::size_t(chosen)] = long(a); ++pairs; }
            }
            require(n > 500 && pairs > 100 && identity.twin == twin, "twins found through the index");
        }
        {   // Sidecars: written once, read back.
            const auto root = std::filesystem::temp_directory_path() / "dynsyslab-orbit-labels-test";
            std::filesystem::remove_all(root);
            SweepOrbitLabels labels;
            labels.source = "sweeps/x/chunks/a.npz"; labels.dimension = 2; labels.angles = {0};
            SweepOrbitLabel orbit; orbit.row = 3; orbit.period = 2; orbit.bands = 2; orbit.centroids = {1, 2, 3, 4};
            orbit.resonance = "floquet"; orbit.multiplierReal = -0.5; orbit.meanAngle = 0.4;
            labels.orbits.push_back(orbit);
            const auto path = sweepLabelsPath(root, labels.source);
            writeSweepLabels(path, labels);
            bool refused = false;
            try { writeSweepLabels(path, labels); } catch (const std::runtime_error&) { refused = true; }
            const auto back = readSweepLabels(path);
            require(refused && back && back->orbits.size() == 1 && back->orbits[0].bands == 2 && back->orbits[0].multiplierReal == -0.5,
                    "sidecar round trip");
            const auto kind = classifyOrbit(back->orbits[0]);
            require(kind.family == 0 && kind.parity == 1, "asymmetric oscillation");
            // A sidecar written before radices gets them once; afterwards it is left alone.
            require(!back->orbits[0].hasRadices && back->orbits[0].start == -1, "no radices yet");
            require(addSweepLabelRadices(path, {{2}}, {5}) && !addSweepLabelRadices(path, {{2}}, {5}), "radices added once");
            const auto upgraded = readSweepLabels(path);
            require(upgraded->orbits[0].hasRadices && upgraded->orbits[0].radices == std::vector<std::size_t>{2}
                    && upgraded->orbits[0].start == 5 && upgraded->orbits[0].multiplierReal == -0.5, "radices stored, labels kept");
            std::filesystem::remove_all(root);
        }
        {   // Mixed-radix addresses: radices without history, along continuation, and digits.
            using V = std::vector<std::size_t>;
            require(factorRadices(1).empty() && factorRadices(8) == V{2, 2, 2} && factorRadices(12) == V{3, 2, 2}
                    && factorRadices(5) == V{5} && factorRadices(10) == V{5, 2}, "window period first, then doublings");
            require(continueRadices({2, 2}, 8) == V{2, 2, 2} && continueRadices({2, 2, 2}, 2) == V{2}
                    && continueRadices({2, 2}, 1).empty(), "doublings append 2, merges drop digits");
            require(continueRadices({}, 3) == V{3} && continueRadices({3}, 6) == V{3, 2} && continueRadices({2}, 6) == V{2, 3}
                    && continueRadices({2, 2}, 6) == V{3, 2}, "window inside bands, else no history");
            std::vector<LabelledOrbit> chain(4);
            const std::size_t periods[]{1, 3, 6, 12};
            for (std::size_t i = 0; i < 4; ++i) { chain[i].chain = "a"; chain[i].bands = periods[i]; }
            const auto radices = addressRadices(chain);
            require(radices[0].empty() && radices[1] == V{3} && radices[3] == V{3, 2, 2}, "a period-3 window's cascade");
            const V stored{2, 3};
            chain[1].radices = &stored; chain[1].bands = 6;
            require(addressRadices(chain)[2] == V{2, 3} && addressRadices(chain)[3] == V{2, 3, 2}, "stored radices continue");
            chain[3].kind.family = 1;
            require(addressRadices(chain)[3] == V{3, 2, 2}, "another attractor family starts afresh");
            require(addressDigits(5, {3, 2, 2}) == V{2, 1, 0} && addressDigits(11, {3, 2, 2}) == V{2, 1, 1}, "odometer digits");
        }
        std::cout << "orbit labels tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
