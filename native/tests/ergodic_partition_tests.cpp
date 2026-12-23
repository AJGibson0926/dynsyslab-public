// Tests of the ergodic partition (core/ErgodicPartition.hpp, core/ErgodicQuotientEmbedding.hpp): invariance of the
// averages along an orbit, tori of the standard map at small k, oscillating and rotating pendulum orbits, coexisting
// attractors of a damped double well, the convergence flag, the diffusion map and the sweep quotient coordinates.
#include <dynsyslab/core/ErgodicPartition.hpp>
#include <dynsyslab/core/ErgodicQuotientEmbedding.hpp>

#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
using namespace dynsyslab::core;
constexpr double kPi = 3.141592653589793238462643383279502884;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

double wrap(double x) { return x - 2 * kPi * std::floor(x / (2 * kPi)); }

// Chirikov standard map p' = p + k sin(theta), theta' = theta + p' on the torus [0, 2 pi)^2.
std::vector<double> standardOrbit(double theta, double p, double k, std::size_t skip, std::size_t count) {
    std::vector<double> samples;
    for (std::size_t n = 0; n < skip + count; ++n) {
        if (n >= skip) { samples.push_back(theta); samples.push_back(p); }
        p = wrap(p + k * std::sin(theta));
        theta = wrap(theta + p);
    }
    return samples;
}

// Classical RK4 samples of x' = f(x) every `every` time units after `skip` time units.
using Field = std::function<void(const double*, double*)>;
std::vector<double> flowOrbit(const Field& f, std::vector<double> x, double skip, double every, std::size_t count) {
    const std::size_t d = x.size();
    const double h = 0.01;
    std::vector<double> k1(d), k2(d), k3(d), k4(d), y(d), samples;
    const auto step = [&] {
        f(x.data(), k1.data());
        for (std::size_t j = 0; j < d; ++j) y[j] = x[j] + 0.5 * h * k1[j];
        f(y.data(), k2.data());
        for (std::size_t j = 0; j < d; ++j) y[j] = x[j] + 0.5 * h * k2[j];
        f(y.data(), k3.data());
        for (std::size_t j = 0; j < d; ++j) y[j] = x[j] + h * k3[j];
        f(y.data(), k4.data());
        for (std::size_t j = 0; j < d; ++j) x[j] += h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]);
    };
    for (long s = 0; s < std::lround(skip / h); ++s) step();
    const long per = std::lround(every / h);
    for (std::size_t n = 0; n < count; ++n) {
        samples.insert(samples.end(), x.begin(), x.end());
        for (long s = 0; s < per; ++s) step();
    }
    return samples;
}

const Field pendulum = [](const double* x, double* dx) { dx[0] = x[1]; dx[1] = -std::sin(x[0]); };
const Field doubleWell = [](const double* x, double* dx) { dx[0] = x[1]; dx[1] = -0.3 * x[1] + x[0] - x[0] * x[0] * x[0]; };

void testDictionary() {
    const auto d = ergodicDictionary(2, 0);
    require(d.maxWave == 5 && d.waves.size() == 60, "automatic K = 5 gives 60 wave vectors in the plane");
    require(defaultErgodicMaxWave(1) == 8 && defaultErgodicMaxWave(3) == 2, "automatic K by dimension");
    // w_k = [1 + (2 pi |k|)^2]^{-3/2} for D = 2 (Budisic & Mezic 2012, eq. 3).
    for (std::size_t w = 0; w < d.waves.size(); ++w) {
        const double k2 = double(d.waves[w][0] * d.waves[w][0] + d.waves[w][1] * d.waves[w][1]);
        require(std::abs(d.weights[w] - std::pow(1 + 4 * kPi * kPi * k2, -1.5)) < 1e-15, "Sobolev weight");
    }
}

void testStandardMapTori() {
    const auto d = ergodicDictionary(2, 0);
    const ErgodicBox box{{0, 0}, {2 * kPi, 2 * kPi}};
    const ErgodicSettings settings;
    // Invariance: a point and its 37th image have the same averages; another torus has others.
    const auto a = ergodicAverages(standardOrbit(0.3, 1.9, 0.05, 0, 20000).data(), 20000, box, d);
    const auto b = ergodicAverages(standardOrbit(0.3, 1.9, 0.05, 37, 20000).data(), 20000, box, d);
    const auto c = ergodicAverages(standardOrbit(0.3, 2.3, 0.05, 0, 20000).data(), 20000, box, d);
    require(a.converged(settings) && b.converged(settings) && c.converged(settings), "tori converge as 1/N");
    require(ergodicDistance(a, b, d) < 1e-3, "averages are invariant along an orbit");
    require(ergodicDistance(a, c, d) > 0.05, "different tori have different averages");
    // The diffusion map recovers the torus family's parameter p (the action) monotonically (Budisic & Mezic 2012).
    std::vector<ErgodicAverages> family;
    for (int i = 0; i < 12; ++i) family.push_back(ergodicAverages(standardOrbit(0.0, 1.7 + 0.05 * i, 0.05, 0, 8000).data(), 8000, box, d));
    std::vector<double> distances(144);
    for (int i = 0; i < 12; ++i) for (int j = 0; j < 12; ++j) distances[std::size_t(i * 12 + j)] = ergodicDistance(family[std::size_t(i)], family[std::size_t(j)], d);
    DiffusionMapSettings embed;
    embed.neighbours = 3;
    const auto map = diffusionMap(distances, 12, embed);
    require(map.eigenvalues.size() == 4 && map.eigenvalues[0] < 1 && map.eigenvalues[0] > 0, "diffusion eigenvalues below 1");
    int sign = 0;
    for (int i = 1; i < 12; ++i) {
        const double step = map.coordinates[std::size_t(i)][0] - map.coordinates[std::size_t(i - 1)][0];
        const int s = step > 0 ? 1 : -1;
        require(sign == 0 || s == sign, "first diffusion coordinate is monotone in the action");
        sign = s;
    }
}

void testPendulum() {
    const auto d = ergodicDictionary(2, 0);
    const ErgodicBox box{{-kPi, -4}, {kPi, 4}};
    ErgodicSettings settings;
    std::vector<ErgodicAverages> orbits;
    const auto add = [&](double theta, double v, double skip) {
        orbits.push_back(ergodicAverages(flowOrbit(pendulum, {theta, v}, skip, 0.7, 6000).data(), 6000, box, d));
    };
    add(1.0, 0, 0);     // 0: libration, amplitude 1
    add(1.0, 0, 3.3);   // 1: the same libration later
    add(0.0, 0.9588510772, 0);   // 2: the same energy (1 - cos 1 = v^2 / 2) at the bottom
    add(2.0, 0, 0);     // 3: a larger libration
    add(0.0, 2.6, 0);   // 4: rotation, positive
    add(0.0, -2.6, 0);  // 5: rotation, negative, same energy
    std::vector<const ErgodicAverages*> pointers;
    for (const auto& o : orbits) { require(o.converged(settings), "pendulum orbits converge"); pointers.push_back(&o); }
    const auto split = ergodicComponents(pointers, d, settings);
    require(split.component[0] == split.component[1] && split.component[0] == split.component[2], "one energy level is one component");
    require(split.size.size() == 4, "libration 1, libration 2, rotation +, rotation - are four components");
    require(split.component[4] != split.component[5], "rotations of opposite sense are different components");
}

void testCoexistingAttractors() {
    const auto d = ergodicDictionary(2, 0);
    const ErgodicBox box{{-2, -2}, {2, 2}};
    ErgodicSettings settings;
    const std::vector<std::vector<double>> starts{{0.5, 0}, {-0.5, 0}, {1.6, 0.4}, {-1.4, -0.3}, {0.1, 1.0}, {-0.2, -1.0}};
    std::vector<ErgodicAverages> orbits;
    std::vector<int> attractor;
    for (const auto& start : starts) {
        const auto samples = flowOrbit(doubleWell, start, 150, 0.5, 400);
        orbits.push_back(ergodicAverages(samples.data(), 400, box, d));
        attractor.push_back(samples.back() > 0 ? 1 : 0);   // final velocity ~ 0: use position
        attractor.back() = samples[samples.size() - 2] > 0 ? 1 : 0;
    }
    std::vector<const ErgodicAverages*> pointers;
    for (const auto& o : orbits) pointers.push_back(&o);
    const auto split = ergodicComponents(pointers, d, settings);
    require(split.size.size() == 2, "two coexisting attractors are two components");
    for (std::size_t i = 0; i < starts.size(); ++i)
        for (std::size_t j = 0; j < starts.size(); ++j)
            require((split.component[i] == split.component[j]) == (attractor[i] == attractor[j]), "components agree with attractor identity");
    // Without the transient, the averages have not settled: flagged and never labelled.
    const auto early = flowOrbit(doubleWell, {1.6, 0.4}, 0, 0.5, 40);
    const auto unsettled = ergodicAverages(early.data(), 40, box, d);
    require(!unsettled.converged(settings), "a transient is not converged");
    pointers.push_back(&unsettled);
    require(ergodicComponents(pointers, d, settings).component.back() == -1, "an unconverged orbit gets no component");
}

// The sorted, early-stopping grouping gives the components of the definition: single linkage over every pair.
void testAgainstAllPairs() {
    const auto d = ergodicDictionary(2, 0);
    const ErgodicSettings settings;
    std::mt19937_64 random(5);
    std::uniform_real_distribution<double> uniform(-1, 1);
    std::vector<ErgodicAverages> orbits(400);
    for (std::size_t i = 0; i < orbits.size(); ++i) {
        auto& orbit = orbits[i];
        orbit.samples = 64;
        orbit.error = i % 9 ? 0.012 * std::abs(uniform(random)) : 0.2;           // some have not converged
        const double group = double(i % 7) * 0.25;
        for (std::size_t w = 0; w < d.waves.size(); ++w)
            orbit.coefficients.push_back({group * std::cos(double(w)) + 0.02 * uniform(random), group * std::sin(double(w)) + 0.02 * uniform(random)});
    }
    std::vector<const ErgodicAverages*> pointers;
    for (const auto& orbit : orbits) pointers.push_back(&orbit);
    std::vector<std::size_t> group(orbits.size());
    for (std::size_t i = 0; i < group.size(); ++i) group[i] = i;
    for (bool changed = true; changed;) {
        changed = false;
        for (std::size_t i = 0; i < orbits.size(); ++i) for (std::size_t j = 0; j < orbits.size(); ++j) {
            if (group[i] <= group[j] || !orbits[i].converged(settings) || !orbits[j].converged(settings)) continue;
            if (ergodicDistance(orbits[i], orbits[j], d) > std::max(settings.joinFloor, settings.joinFactor * (orbits[i].error + orbits[j].error))) continue;
            group[i] = group[j];
            changed = true;
        }
    }
    const auto split = ergodicComponents(pointers, d, settings);
    require(split.size.size() > 1 && split.size.size() < 300, "several components of several orbits");
    for (std::size_t i = 0; i < orbits.size(); ++i) {
        require((split.component[i] < 0) == !orbits[i].converged(settings), "only converged orbits have a component");
        for (std::size_t j = 0; j < i; ++j)
            if (split.component[i] >= 0 && split.component[j] >= 0)
                require((split.component[i] == split.component[j]) == (group[i] == group[j]), "the components of all pairs");
    }
}

void testChaosConvergence() {
    const auto d = ergodicDictionary(2, 0);
    const ErgodicBox box{{0, 0}, {2 * kPi, 2 * kPi}};
    const ErgodicSettings settings;
    const auto shortRun = ergodicAverages(standardOrbit(1.0, 1.0, 6.0, 0, 32).data(), 32, box, d);
    const auto longRun = ergodicAverages(standardOrbit(1.0, 1.0, 6.0, 0, 200000).data(), 200000, box, d);
    const auto other = ergodicAverages(standardOrbit(2.0, 0.5, 6.0, 0, 200000).data(), 200000, box, d);
    require(!shortRun.converged(settings), "32 chaotic samples are not converged");
    require(longRun.converged(settings) && other.converged(settings), "200000 chaotic samples converge (1/sqrt N)");
    std::vector<const ErgodicAverages*> sea{&longRun, &other};
    require(ergodicComponents(sea, d, settings).size.size() == 1, "two orbits of the chaotic sea are one component");
}

void testSweepColoursAndSidecar() {
    const auto d = ergodicDictionary(2, 0);
    const ErgodicBox box{{-2, -2}, {2, 2}};
    std::vector<ErgodicAverages> stored;
    for (const double x : {0.5, -0.5, 0.6, -0.6, 0.4})
        stored.push_back(ergodicAverages(flowOrbit(doubleWell, {x, 0}, 150, 0.5, 400).data(), 400, box, d));
    stored.push_back(ergodicAverages(flowOrbit(doubleWell, {1.6, 0.4}, 0, 0.5, 40).data(), 40, box, d));
    // Two columns: 1.0 (orbits 0, 1, 5) and 2.0 (orbits 2, 3, 4).
    const std::vector<ErgodicSweepOrbit> orbits{{1.0, &stored[0]}, {1.0, &stored[1]}, {2.0, &stored[2]}, {2.0, &stored[3]},
                                                {2.0, &stored[4]}, {1.0, &stored[5]}, {2.0, nullptr}};
    const auto colours = ergodicSweepColours(orbits, d, ErgodicSettings{}, 1e-9);
    require(colours.components == 4, "two components in each column");
    require(colours.component[5] == -1 && colours.component[6] == -1, "unconverged and missing orbits stay unlabelled");
    require(colours.first[0] == colours.first[2] && colours.first[0] == colours.first[4], "the right well has one hue in every column");
    require(colours.first[0] != colours.first[1], "the two wells have different hues");
    // Sidecar round trip.
    const auto root = std::filesystem::temp_directory_path() / "dynsyslab_ergodic_test";
    std::filesystem::remove_all(root);
    SweepErgodic sidecar{"chunk.npz", box, d.maxWave, {{3, 1.0, stored[0]}}};
    const auto path = sweepErgodicPath(root, "chunk.npz");
    writeSweepErgodic(path, sidecar);
    bool rewritten = false;
    try { writeSweepErgodic(path, sidecar); } catch (const std::exception&) { rewritten = true; }
    require(rewritten, "a sidecar is written once");
    const auto read = readSweepErgodic(path);
    require(read && read->orbits.size() == 1 && read->orbits[0].row == 3, "sidecar rows");
    require(ergodicDistance(read->orbits[0].averages, stored[0], d) < 1e-12, "sidecar averages round trip");
    writeErgodicBox(sweepErgodicBoxPath(root), box, d.maxWave);
    const auto readBox = readErgodicBox(sweepErgodicBoxPath(root));
    require(readBox && readBox->first.upper[1] == 2 && readBox->second == 5, "box round trip");
    std::filesystem::remove_all(root);
}
}  // namespace

int main() {
    try {
        testDictionary();
        testStandardMapTori();
        testPendulum();
        testCoexistingAttractors();
        testAgainstAllPairs();
        testChaosConvergence();
        testSweepColoursAndSidecar();
    } catch (const std::exception& error) {
        std::cerr << "ergodic partition test failed: " << error.what() << "\n";
        return 1;
    }
    std::cout << "ergodic partition tests passed\n";
    return 0;
}
