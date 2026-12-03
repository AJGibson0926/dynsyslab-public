// The real split of a K-ROM (one 2x2 block per conjugate pair, KoopmanModelSplit.cpp), input maps fitted from
// held and ramped inputs, readouts with intercepts, and the estimator driven by a recorded input.
#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/EstimationRuntime.hpp>
#include <dynsyslab/core/EstimationSelection.hpp>
#include <dynsyslab/core/HeldInputKernel.hpp>
#include <dynsyslab/core/KoopmanSplit.hpp>
#include <dynsyslab/core/KoopmanStateSpace.hpp>
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/Observability.hpp>
#include <dynsyslab/core/Reconstruction.hpp>
#include <dynsyslab/core/SystemStructure.hpp>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;
using Complex = std::complex<double>;

void check(bool ok, const char* why) { if (!ok) throw std::runtime_error(why); }
void near(Complex a, Complex b, double tolerance, const char* why) {
    if (!(std::abs(a - b) <= tolerance))
        throw std::runtime_error(std::string(why) + ": " + std::to_string(a.real()) + "," + std::to_string(a.imag()) + " for "
                                 + std::to_string(b.real()) + "," + std::to_string(b.imag()));
}

const Complex kRatio(2.0, -1.0);

// psi_1 = x + i y, psi_2 = ratio conj(psi_1), and a real psi_3 = x - 2 y.
c::KoopmanModel pairModel(Complex rate, Complex ratio, bool otherFunction = false) {
    auto plane = c::FunctionDomain{};
    plane.dimension = 2;
    const Complex second = otherFunction ? Complex(0, 0.5) : -ratio * Complex(0, 1);
    c::EigenfunctionFitResult fit{c::FunctionExpansion({2, {1, 0, 0, 1}, {0, 0}, {1, 1}},
        {1.0, {0, 1}, ratio, second, 1.0, -2.0}, plane), c::Spectrum::fromContinuousRates({rate, std::conj(rate), {-0.7, 0}}), {}};
    return c::KoopmanModel(std::move(fit), 1);
}

void splitIsMinimal() {
    const Complex rate(-0.3, 2.0), b(0.7, 0.2);
    auto model = pairModel(rate, kRatio);
    check(model.splitDimension() == 3 && model.storedSplitDimension() == 5, "a pair owns two coordinates");
    const auto A = model.generatorSplit();
    near(A[0], -0.3, 1e-15, "Re block"); near(A[1], -2.0, 1e-15, "Im block"); near(A[3], 2.0, 1e-15, "Im block"); near(A[8], -0.7, 1e-15, "real mode");
    const double q[2]{0.4, -1.1};
    const auto psi = model.evaluateCoordinates(q);
    const auto split = model.splitValues(psi), back = model.storedSplitExpansion();
    const auto restored = model.valuesFromSplit(split);
    for (std::size_t j = 0; j < 3; ++j) near(restored[j], psi[j], 1e-14, "split round trip");
    check(c::storedSplitValues(model, split).size() == 5 && back.size() == 15, "stored layout");
    near(c::storedSplitValues(model, split)[2], psi[1].real(), 1e-14, "stored partner");
    near(c::storedSplitValues(model, split)[3], psi[1].imag(), 1e-14, "stored partner");

    model.setReconstruction("y", {{{0.3, 0.1}, {-0.2, 0.4}, {0.5, 0}}, 1, 3});
    model.setControlMap("constant", c::ConstantControlMap{{b, kRatio * std::conj(b), 0.4}, 3, 1, "test"});
    const auto C = c::reconstructionSplitMatrix(model, model.reconstruction("y"));
    double y = 0; for (std::size_t i = 0; i < 3; ++i) y += C[i] * split[i];
    const auto direct = c::reconstructObservable(model.reconstruction("y"), psi, 1)[0].real();
    near(y, direct, 1e-13, "C on the split");
    c::KoopmanStateSpaceOptions options; options.measurements = {"y"}; options.controlMap = "constant";
    const auto structure = c::analyzeStructure(c::koopmanStateSpace(model, options));
    check(structure.controllable && structure.observable && structure.minimalOrder == 3, "the realization is minimal");
    check(c::splitModeGroups(model).size() == 2, "mode groups");

    // The design in the older layout (both members of the pair) maps to this one exactly.
    const std::size_t n = 3, stored = 5;
    std::vector<double> fullA(25, 0.0), fullB(5), identity(25, 0.0);
    const Complex rates[2]{rate, std::conj(rate)}, inputs[2]{b, kRatio * std::conj(b)};
    for (std::size_t j = 0; j < 2; ++j) {
        const auto r = 2 * j;
        fullA[r * 5 + r] = fullA[(r + 1) * 5 + r + 1] = rates[j].real();
        fullA[r * 5 + r + 1] = -rates[j].imag(); fullA[(r + 1) * 5 + r] = rates[j].imag();
        fullB[r] = inputs[j].real(); fullB[r + 1] = inputs[j].imag();
    }
    fullA[24] = -0.7; fullB[4] = 0.4;
    for (std::size_t i = 0; i < 5; ++i) identity[i * 6] = 3.0;
    const auto full = c::solveContinuousLQR(fullA, fullB, identity, {1.0}, stored, 1);
    const auto splitB = model.realControlMap(std::get<c::ConstantControlMap>(model.storedControlMap("constant")).matrix);
    const auto reduced = c::solveContinuousLQR(A, splitB, c::splitStateWeight(model, {}, 3.0, "Q"), {1.0}, n, 1);
    const auto mapped = c::splitGain(model, full.gain, 1, "gain");
    for (std::size_t i = 0; i < n; ++i) near(reduced.gain[i], mapped[i], 1e-9, "LQR gain of the older layout");
    check(c::splitStateWeight(model, {1, 1, 1}, 0, "Q")[4] == 1.0, "a diagonal in this layout is used as it is");
    near(c::splitCoordinates(model, c::storedSplitValues(model, split), "z")[1], split[1], 1e-14, "lifted vector");

    // An unstable pair is detectable; with both members it was not.
    auto growing = pairModel({0.1, 2.0}, kRatio);
    growing.setReconstruction("y", {{{0.3, 0.1}, {0, 0}, {0.5, 0}}, 1, 3});
    const auto design = c::designKoopmanLQEFromMeasurements(growing, "y", c::splitCovariance(growing, {}, 1.0, "W"), {0.1});
    for (const auto pole : design.solution.observerPoles) check(pole.real() < 0, "the estimator of an unstable pair is stable");

    // Eigenvalues in a pair whose functions are not conjugate keep coordinates of their own.
    check(pairModel(rate, 1.0, true).splitDimension() == 5, "unrelated functions are not merged");
}

// psi_1 = (x - 0.3) + i v and its conjugate on Duffing states.
c::KoopmanModel dataModel(Complex rate) {
    c::SystemConfiguration system;
    system.identifier = "duffing"; system.preset = "double_well_reference";
    auto fit = c::polynomialEigenfunctions(2, {0, 0, 1, 0, 0, 1}, {{-0.3, 0}, 1.0, {0, 1}, {-0.3, 0}, 1.0, {0, -1}},
        c::Spectrum::fromContinuousRates({rate, std::conj(rate)}), {0, 0}, {1, 1});
    return c::KoopmanModel(std::move(fit), std::move(system));
}

struct Noise {
    unsigned state{12345};
    double operator()() { state = state * 1664525u + 1013904223u; return 2.0 * double(state >> 8) / double(1u << 24) - 1.0; }
};

template <class Step>
c::TimeSeriesRecord record(std::size_t samples, double dt, bool ramps, Step step) {
    std::vector<double> time, states, inputs;
    Noise noise;
    for (std::size_t k = 0; k < samples; ++k) { time.push_back(double(k) * dt); inputs.push_back(noise()); }
    Complex psi(0.4, -0.2);
    for (std::size_t k = 0; k < samples; ++k) {
        states.insert(states.end(), {psi.real() + 0.3, psi.imag()});
        if (k + 1 < samples) psi = step(psi, inputs[k], ramps ? inputs[k + 1] - inputs[k] : 0.0, dt);
    }
    c::TimeSeriesRecord out;
    out.inputs = c::TimeSeries(time, inputs, 1);
    out.series = c::TimeSeries(time, states, 2);
    return out;
}

void inputMaps() {
    const Complex rate(-0.1, 2.0), B(0.7, 0.2);
    const double dt = 0.13;
    auto model = dataModel(rate);
    check(model.splitDimension() == 2, "data pair");
    const auto linearStep = [&](Complex psi, double u, double du, double h) {
        return std::exp(rate * h) * psi + B * (c::heldInputKernel(rate, 0.0, h) * u + c::heldInputKernel(rate, 0.0, h, 1) * du);
    };
    const auto held = record(60, dt, false, linearStep), ramped = record(60, dt, true, linearStep);
    const auto system = c::createSystem(model.systemConfiguration());
    c::KoopmanModes position{{0.5, 0.5}, 1, 2};
    position.offset = {0.3};  // x = 0.3 + Re psi
    const auto multistep = c::fitConstantControlMultistepOutput(model, held, system->observableCatalog().at("state_0"), position);
    near(multistep.representation.matrix[0], B, 1e-9, "multistep B of a complex pair with an offset readout");
    near(multistep.representation.matrix[1], std::conj(B), 1e-9, "multistep B of the partner");
    check(multistep.diagnostics.relativeResidual < 1e-9, "multistep residual");
    const auto residual = c::fitConstantControlResidual(model, held);
    near(residual.representation.matrix[0], B, 1e-10, "controlled residual of inputs held one sample");
    const auto linear = c::InputBetweenSamples::linear;
    near(c::fitConstantControlResidual(model, {ramped}, 0.0, {linear}).representation.matrix[0], B, 1e-10, "controlled residual of a ramped input");
    near(c::fitConstantControlMultistepOutput(model, {ramped}, system->observableCatalog().at("state_0"), position, 0.0, {linear})
             .representation.matrix[0], B, 1e-9, "multistep B of a ramped input");

    // psi' = lambda psi + (b0 + n psi) u under inputs held for one sample.
    const Complex n(0.3, -0.2);
    const auto bilinearStep = [&](Complex psi, double u, double, double h) {
        const auto a = rate + n * u;
        return std::exp(a * h) * psi + B * u * (std::exp(a * h) - 1.0) / a;
    };
    const auto fine = record(400, 0.02, false, bilinearStep);
    const auto bilinear = c::fitBilinearControlResidual(model, fine).representation;
    near(bilinear.offsets[0], B, 1e-3, "bilinear offset");
    near(bilinear.operators[0], n, 2e-3, "bilinear operator");
    near(bilinear.operators[1], 0.0, 2e-3, "bilinear cross term");
    near(bilinear.operators[3], std::conj(n), 2e-3, "bilinear operator of the partner");
}

void extraction() {
    auto model = pairModel({-0.3, 2.0}, kRatio);
    c::BilinearControlMap map;
    map.modes = 3; map.inputs = 1; map.provenance = "test";
    map.offsets.assign(3, 0.0); map.operators.assign(9, 0.0);
    map.operators[0 * 3 + 1] = 1.0;  // B_1 = psi_2 only
    map.operators[2 * 3 + 2] = 3.0; map.operators[2 * 3 + 0] = 4.0;
    model.setControlMap("bilinear", map);
    check(model.extract({0}).controlMaps().empty(), "a map left without any term is dropped");
    const auto kept = std::get<c::BilinearControlMap>(model.extract({2}).storedControlMap("bilinear"));
    near(kept.operators[0], 3.0, 1e-15, "principal restriction");
    check(kept.provenance.find("removed modes: 0.8") != std::string::npos, "the lost share is recorded");
}

void readoutsAndEstimators() {
    // y = 2 + 3 Re psi with a mean: only a fit with an intercept is exact.
    Noise noise;
    std::vector<Complex> psi, y;
    for (int k = 0; k < 40; ++k) { const Complex z(noise(), noise()); psi.insert(psi.end(), {z, std::conj(z)}); y.push_back(2.0 + 3.0 * z.real()); }
    const auto with = c::fitObservableReconstruction(psi, 40, 2, y, 1, 0.0, true);
    near(with.offset.at(0), 2.0, 1e-12, "fitted intercept"); near(with.matrix[0], 1.5, 1e-12, "coefficient"); check(with.residualMaximum < 1e-12, "exact with an intercept");
    check(c::fitObservableReconstruction(psi, 40, 2, y, 1).relativeResidual > 0.1, "not without");

    // klqe-assessment reads intercepts.
    auto model = dataModel({-0.1, 2.0});
    c::KoopmanModes state{{0.5, 0.5, {0, -0.5}, {0, 0.5}}, 2, 2}, position{{0.5, 0.5}, 1, 2};
    state.offset = {0.3, 0.0}; position.offset = {0.3};
    model.setReconstruction("state", state);
    model.setReconstruction("x", position);
    std::vector<double> time, states, measured;
    std::vector<Complex> lifted;
    Complex z(0.4, -0.2);
    for (int k = 0; k < 20; ++k) {
        time.push_back(0.1 * k); states.insert(states.end(), {z.real() + 0.3, z.imag()}); measured.push_back(z.real() + 0.3);
        lifted.insert(lifted.end(), {z, std::conj(z)}); z *= std::exp(Complex(-0.1, 2.0) * 0.1);
    }
    c::EstimationSelectionOptions options; options.measurement = "x"; options.outputScales = {1, 1}; options.horizon = 1; options.sampleTime = 0.1;
    const auto assessment = c::assessEstimationSubset(model, time, lifted, states, measured, options);
    check(assessment.stateReconstructionMse < 1e-24 && assessment.measurementReconstructionMse < 1e-24, "assessment with intercepts");

    // The estimator of a forced record follows it when it knows the input and drifts when it does not.
    const Complex rate(-0.1, 2.0), B(0.7, 0.2);
    model.setControlMap("constant", c::ConstantControlMap{{B, std::conj(B)}, 2, 1, "test"});
    const double dt = 0.05;
    std::vector<double> clock, outputs, inputs, truth;
    z = {0.4, -0.2};
    for (int k = 0; k < 200; ++k) {
        clock.push_back(dt * k); outputs.push_back(z.real() + 0.3); truth.insert(truth.end(), {z.real() + 0.3, z.imag()});
        const double u = std::sin(0.3 * k);
        if (k < 199) inputs.push_back(u);
        z = std::exp(rate * dt) * z + B * u * c::heldInputKernel(rate, 0.0, dt);
    }
    const auto design = c::designKoopmanLQEFromMeasurements(model, "x", c::splitCovariance(model, {}, 1e-4, "W"), {1.0}, "state");
    const std::vector<double> start{0.4, -0.2};
    const auto known = c::runKoopmanLQEWithInput(model, design, "constant", clock, outputs, inputs, start, truth);
    const auto blind = c::runKoopmanLQEFromLifted(model, design, clock, outputs, start, truth);
    check(known.stateRmse[0] < 1e-3 && known.stateRmse[1] < 1e-3 && blind.stateRmse[0] > 0.1, "KLQE with the recorded input");
}

}  // namespace

// A real eigenvalue's eigenfunction stored with a complex phase (a complex eigensolver's): psi = i (x - 2 y).
void realModePhase() {
    auto plane = c::FunctionDomain{};
    plane.dimension = 2;
    c::EigenfunctionFitResult fit{c::FunctionExpansion({2, {1, 0, 0, 1}, {0, 0}, {1, 1}}, {Complex(0, 1), Complex(0, -2)}, plane),
                                  c::Spectrum::fromContinuousRates({{-0.7, 0}}), {}};
    const c::KoopmanModel model(fit, 1);
    check(model.splitDimension() == 1, "a real mode has one coordinate whatever its phase");
    const double q[2] = {0.3, -0.4};
    const auto psi = model.evaluateCoordinates(q);
    const auto z = model.splitValues(psi);
    near(std::abs(z[0]), 1.1, 1e-12, "its coordinate is the real function, not Re psi");
    near(model.valuesFromSplit(z)[0], psi[0], 1e-12, "the coordinate gives psi back");
    c::KoopmanModes readout;
    readout.outputs = 1; readout.modes = 1; readout.matrix = {Complex(0, -2)};
    near(c::reconstructionSplitMatrix(model, readout)[0] * z[0], (readout.matrix[0] * psi[0]).real(), 1e-12, "and its readout");
    near(model.realControlMap({Complex(0, 3)})[0] * z[0], (Complex(0, 3) * std::conj(psi[0])).real(), 1e-12, "and its input map");
}

int main() {
    try {
        splitIsMinimal(); realModePhase(); inputMaps(); extraction(); readoutsAndEstimators();
        std::cout << "dynsyslab_krom_split_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_krom_split_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
