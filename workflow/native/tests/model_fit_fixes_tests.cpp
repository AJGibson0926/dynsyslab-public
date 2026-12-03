// Regressions of the eigenfunction and model-fit stages: seed sample intervals, child kroms as spectra, origins and
// time domains, leave-one-out interpolation errors, generator residuals, search boxes, sample weights in weak form,
// model coordinates, affine POD-Galerkin terms, unit independence and self-crossings.
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/BoundaryEigenfunctions.hpp>
#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/EigenvalueOptimization.hpp>
#include <dynsyslab/core/FunctionInterpolation.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/RunInvariant.hpp>
#include <dynsyslab/core/SindyDynamics.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace core = dynsyslab::core;
namespace json = core::json;
using O = json::Value::Object;
using A = json::Value::Array;
using Complex = std::complex<double>;

const char* const kDuffing = R"({"schema":"dynsyslab.trajectory/v1","system":"duffing","system_preset":"double_well_reference",)"
    R"("resolved_system_parameters":{},"integration_form":"dimensionless","forcing_type":"free","controller_kind":"none"})";
const char* const kTriangular = R"({"schema":"dynsyslab.trajectory/v1","system":"quadratic_triangular",)"
    R"("system_preset":"gradient_closed_reference","resolved_system_parameters":{},"integration_form":"dimensionless"})";
const char* const kMeasured = R"({"forcing_type":"free","controller_kind":"none"})";

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void refuses(const std::function<void()>& act, const std::string& part, const std::string& message) {
    try { act(); } catch (const std::exception& error) {
        require(std::string(error.what()).find(part) != std::string::npos, message + " (refused with: " + error.what() + ")");
        return;
    }
    throw std::runtime_error(message);
}

using State = std::function<std::vector<double>(double)>;
std::filesystem::path record(const std::filesystem::path& path, std::size_t samples, double dt, const State& state,
                             const char* metadata, const State& sourceStates = {}) {
    std::vector<double> time, values, physical;
    for (std::size_t k = 0; k < samples; ++k) {
        time.push_back(double(k) * dt);
        const auto x = state(time.back());
        values.insert(values.end(), x.begin(), x.end());
        if (sourceStates) { const auto s = sourceStates(time.back()); physical.insert(physical.end(), s.begin(), s.end()); }
    }
    core::NpzRecord archive;
    archive.arrays["time"] = core::NpyArray::fromDoubles({samples}, time);
    archive.arrays["values"] = core::NpyArray::fromDoubles({samples, values.size() / samples}, values);
    if (sourceStates) archive.arrays["source_states"] = core::NpyArray::fromDoubles({samples, physical.size() / samples}, physical);
    archive.arrays["metadata_json"] = core::NpyArray::fromString(metadata);
    core::writeNpzAtomic(path, archive);
    return path;
}

std::vector<std::filesystem::path> run(const std::vector<std::filesystem::path>& sources, const std::filesystem::path& root,
                                       const std::string& method, O settings) {
    A list;
    for (const auto& s : sources) list.push_back(s.generic_u8string());
    const json::Value job = O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"}, {"label", method}, {"sources", list},
        {"methods", A{O{{"name", method}, {"enabled", true}, {"settings", std::move(settings)}}}}, {"archive", O{{"enabled", true}}}};
    return dynsyslab::workflow::executeJob(job, root).archives;
}

json::Value metaOf(const std::filesystem::path& path) { return json::parse(core::readNpz(path).metadataJson()); }

// A decaying oscillation fitted at 0.1, read by records sampled at 0.02.
const Complex kRate{-0.3, 2.0};
constexpr double kSeedStep = 0.1, kStep = 0.02;
State oscillation(double amplitude, double phase, double lift) {
    return [=](double t) {
        return std::vector<double>{amplitude * std::exp(kRate.real() * t) * std::cos(kRate.imag() * t + phase), lift + 0.01 * t}; };
}

// A krom of two (conjugate) oscillation pairs and a real one, and a child of it that keeps the oscillation.
std::filesystem::path childKrom(const std::filesystem::path& root) {
    const Complex slow{-0.05, 0.0};
    const auto spectrum = core::Spectrum::fromDiscreteMultipliers(
        {std::exp(slow * kSeedStep), std::exp(kRate * kSeedStep), std::exp(std::conj(kRate) * kSeedStep)}, kSeedStep);
    core::SystemConfiguration system;
    system.identifier = "duffing"; system.preset = "double_well_reference";
    const auto bank = core::polynomialEigenfunctions(2, {1, 0, 0, 1}, {Complex(1), Complex(0), Complex(1), Complex(0, 1),
                                                                       Complex(1), Complex(0, -1)}, spectrum);
    const core::KoopmanModel parent(bank, system);
    core::saveKoopmanModel(root / "parent.npz", parent);
    core::saveKoopmanModel(root / "child.npz", core::loadKoopmanModel(root / "parent.npz", {1, 2}));
    const auto stored = core::readNpz(root / "child.npz");
    require(!core::hasSpectrumArrays(stored), "the child stores no spectrum of its own");
    return root / "child.npz";
}

void spectrumConsumers(const std::filesystem::path& root) {
    const auto child = childKrom(root);
    const auto first = record(root / "osc-0.npz", 200, kStep, oscillation(1.0, 0.0, 0.0), kDuffing);
    const auto second = record(root / "osc-1.npz", 200, kStep, oscillation(0.7, 1.1, 5.0), kDuffing);
    const A more{second.generic_u8string()};

    const auto optimized = core::readNpz(run({first}, root / "optimized", "eigenvalue_optimization",
        {{"spectrum_archive", child.generic_u8string()}, {"additional_sources", more}}).front());
    const auto initial = optimized.at("initial_discrete_eigenvalues").complexDoubles();
    require(initial.size() == 2 && std::abs(initial[0] - std::exp(kRate * kStep)) < 1e-12, "the seed is read at the record's sample interval");
    const auto found = core::readSpectrumArrays(optimized);
    require(std::abs(found.continuousRates()[0] - kRate) < 1e-4 && found.sampleInterval() == kStep, "the optimized rate");
    require(json::parse(optimized.metadataJson()).at("optimization_metric_columns").array().size() == 5, "metric columns are named");

    const auto kromPath = run({first}, root / "boundary", "boundary_eigenfunctions",
        {{"spectrum_archive", child.generic_u8string()}, {"additional_sources", more}}).front();
    const auto krom = core::loadKoopmanModel(kromPath);
    require(krom.spectrum().domain() == core::EigenvalueDomain::discreteTime && krom.spectrum().sampleInterval() == kSeedStep,
            "boundary eigenfunctions keep the spectrum's domain and interval");
    require(std::abs(krom.continuousEigenvalues()[0] - kRate) < 1e-12, "boundary eigenvalue");
    require(krom.origin().method == "boundary_eigenfunctions" && krom.origin().inputs.size() == 3, "boundary origin names its records and spectrum");
    const auto& samples = krom.samples();
    require(samples.samples() == 400 && samples.time[200] == 0.0 && std::abs(samples.time[399] - 199 * kStep) < 1e-12
            && samples.sampleIndices[200] == 200, "training times restart with each record");
    const auto residual = krom.errors().koopmanResidual;
    require(residual[0] < 1e-9, "the interpolation advances by the eigenvalue at the samples");
    require(core::readNpz(kromPath).at("fit_relative_residual_by_output").doubles()[0] < 1e-9, "boundary fit of the observable");
    refuses([&] { (void)run({first}, root / "bad", "boundary_eigenfunctions",
        {{"spectrum_archive", child.generic_u8string()}, {"mode_groups", A{json::Value(A{0.0, -1.0})}}}); }, "mode_groups", "a negative mode index is refused");

    // Two turns of a closed orbit cannot carry a decaying eigenfunction: psi would take two values at one state.
    core::NpzRecord decay;
    decay.arrays["continuous_eigenvalues"] = core::NpyArray::fromComplex({1}, {Complex(-0.5, 0.0)});
    decay.arrays["metadata_json"] = core::NpyArray::fromString("{}");
    core::writeNpzAtomic(root / "decay.npz", decay);
    const auto circle = record(root / "circle.npz", 252, 0.05, [](double t) { return std::vector<double>{std::cos(t), -std::sin(t)}; }, kDuffing);
    refuses([&] { (void)run({circle}, root / "bad", "boundary_eigenfunctions", {{"spectrum", (root / "decay.npz").generic_u8string()}}); },
            "recurrence_tolerance", "a recurrent boundary set is refused");
}

void pairedDiagnostics() {
    // An asymmetric box moves one of a pair: the diagnostics must describe the symmetrized eigenvalues returned.
    core::KoopmanTrajectoryEnsemble ensemble;
    ensemble.samples = 40; ensemble.trajectories = 1; ensemble.stateDimension = 1;
    const Complex mu(0.8, 0.5);
    for (std::size_t k = 0; k < 40; ++k) { ensemble.time.push_back(0.1 * double(k)); ensemble.states.push_back(std::pow(mu, double(k)).real()); }
    const auto observable = core::Observable::stateComponent(1, 0, "x", "x", "dimensionless");
    core::EigenvalueOptimizationOptions options;
    options.initialDiscreteGroups = {{Complex(0.3, 0.5), Complex(0.3, -0.5)}};
    options.lowerBound = -1.05; options.upperBound = 0.3; options.maximumIterations = 3;
    const auto narrow = core::optimizeTrajectoryEigenvalues(ensemble, observable, options);
    require(std::abs(narrow.discreteEigenvalues[0] - std::conj(narrow.discreteEigenvalues[1])) < 1e-14, "the pair is symmetric");
    const auto refit = core::fitBoundaryEigenfunctions(narrow.continuousEigenvalues, 0.1, ensemble, observable);
    require(std::abs(refit.relativeResidualByOutput[0] - narrow.diagnostics[0].relativeResidual) < 1e-8,
            "diagnostics describe the returned eigenvalues");
}

void interpolantErrors(const std::filesystem::path& root) {
    // psi = (x_1 + i x_2)^2 of a rotation, sampled, interpolated and also given exactly.
    const Complex rate(0.0, 2.0);
    core::InterpolationData data;
    core::EigenfunctionSamples samples;
    samples.modes = 1;
    for (std::size_t k = 0; k < 120; ++k) {
        const double t = 0.1 * double(k), r = 1.0 + 0.2 * std::sin(0.3 * t);
        data.trainingStates.insert(data.trainingStates.end(), {r * std::cos(t), r * std::sin(t)});
        samples.time.push_back(t); samples.sampleIndices.push_back(k);
        samples.values.push_back(std::pow(Complex(r * std::cos(t), r * std::sin(t)), 2));
    }
    data.trainingValues = samples.values; data.samples = 120; data.stateDimension = 2;
    const auto spectrum = core::Spectrum::fromDiscreteMultipliers({std::exp(rate * 0.1)}, 0.1);
    const auto bank = core::polynomialEigenfunctions(2, {2, 0, 1, 1, 0, 2}, {Complex(1), Complex(0, 2), Complex(-1)}, spectrum);
    core::KoopmanModel model(spectrum, samples, core::DataOrigin{"test", {}, {}},
        {std::make_shared<const core::FunctionInterpolation>(data), std::make_shared<const core::FunctionExpansion>(bank.functions)});
    core::saveKoopmanModel(root / "interpolated.npz", model);
    const auto errors = core::readNpz(run({root / "interpolated.npz"}, root / "errors", "eigenfunction_errors",
        {{"interpolation_methods", A{O{{"name", "nearest"}}, O{{"name", "inverse_distance"}}, O{{"name", "rbf_thin_plate"}, {"neighbors", 12.0}}}},
         {"include_expansion", true}}).front());
    const auto value = errors.at("value_error").doubles();
    require(value.size() == 4, "three interpolants and the polynomial are scored");
    require(value[0] > 1e-2 && value[1] > 1e-3 && value[2] > 1e-9 && value[2] < 0.2 * value[0],
            "leave-one-out errors rank interpolants that reproduce their nodes");
    require(value[3] < 1e-12, "the exact polynomial is scored at the samples");
}

void expansionResiduals(const std::filesystem::path& root) {
    const auto source = record(root / "triangular.npz", 60, 0.05, [](double t) {
        return std::vector<double>{std::cos(3 * t), 0.4 + std::sin(5 * t)}; }, kTriangular);
    const auto expansion = [&](const std::string& real, double rate, O extra = {}) {
        O settings{{"variables", A{"x1", "x2"}}, {"eigenvalues", A{json::Value(A{rate, 0.0})}}, {"eigenfunctions", A{O{{"real", real}}}}};
        for (auto& [key, v] : extra) settings[key] = v;
        return core::loadKoopmanModel(run({source}, root / "expansion", "eigenfunction_expansion", settings).front());
    };
    const auto good = expansion("x2 - x1^2", -3.0).spectrum().residual(0);  // the triangular system's eta
    const auto bad = expansion("x1 + 1", -1.0).spectrum().residual(0);
    require(good && good->definition == core::residual_definition::generatorRelative && good->value < 1e-10, "an exact eigenfunction's residual");
    require(bad && bad->value > 0.1, "a wrong eigenfunction shows its residual");
    // A vector observable is one coordinate per output.
    core::SystemConfiguration system;
    system.identifier = "quadratic_triangular"; system.preset = "gradient_closed_reference";
    const auto catalog = core::createSystem(system)->observableCatalog();
    for (const auto& name : catalog.names())
        if (catalog.at(name).outputDimension() == 2) {
            require(expansion("x2 - x1^2", -3.0, {{"domain", A{name}}}).coordinateDimension() == 2, "vector observable domain");
            break;
        }
    refuses([&] { (void)run({source}, root / "bad", "eigenfunction_expansion", {{"library", true}, {"domain", "state"}}); },
            "does not read", "the library refuses settings it does not read");
}

void historySearch(const std::filesystem::path& root) {
    const double frequency = 1.3;
    std::vector<std::filesystem::path> sources;
    for (int r = 0; r < 2; ++r) {
        core::NpzRecord a;
        std::vector<double> t, y;
        for (std::size_t k = 0; k < 900; ++k) { t.push_back(0.02 * double(k)); y.push_back((1 + 0.3 * r) * std::sin(frequency * t.back() + 0.7 * r)); }
        a.arrays["time"] = core::NpyArray::fromDoubles({t.size()}, t);
        a.arrays["signal"] = core::NpyArray::fromDoubles({y.size()}, y);
        a.arrays["metadata_json"] = core::NpyArray::fromString(kMeasured);  // unforced, no data_role
        sources.push_back(root / ("signal-" + std::to_string(r) + ".npz"));
        core::writeNpzAtomic(sources.back(), a);
    }
    const O settings{{"observation_array", "signal"}, {"delays", 120.0}, {"hankel_rank", 2.0}, {"coordinate_rank", 2.0}, {"polynomial_degree", 1.0}};
    const auto path = run(sources, root / "history", "history_koopman", settings).front();
    const auto krom = core::loadKoopmanModel(path);
    require(std::abs(krom.continuousEigenvalues().at(0) - Complex(0, frequency)) < 1e-3, "a mode outside the echo-bubble box is found");
    auto real = settings;
    real["include_real_modes"] = true;
    real["polynomial_degree"] = 2.0;
    real["maximum_continuous_imaginary"] = 0.1;
    require(std::abs(core::loadKoopmanModel(run(sources, root / "history-real", "history_koopman", real).front()).continuousEigenvalues().at(0)) < 1e-3,
            "with real modes, the conserved amplitude (not the constant) wins");
    require(krom.origin().inputs.size() == 2, "the history krom names its training records");
    require(core::readNpz(path).contains("candidate_mean_pair_residual"), "every candidate's score is kept");
    refuses([&] { (void)run(sources, root / "bad", "echo_history_koopman", settings); }, "no admissible", "the echo method keeps its box");
}

void weakWeights() {
    // q' = -q until 0.9, then q' = -3q: windows of weight zero must not enter the fit.
    std::vector<double> t, q, weights;
    for (std::size_t k = 0; k <= 4000; ++k) {
        t.push_back(0.0005 * double(k));
        q.push_back(t.back() <= 0.9 ? std::exp(-t.back()) : std::exp(-0.9 - 3 * (t.back() - 0.9)));
        weights.push_back(t.back() <= 0.8 ? 1.0 : 0.0);
    }
    const core::TimeSeries series(t, q, 1), rates(t, std::vector<double>(t.size(), 0.0), 1);
    core::SindyDynamicsOptions options;
    options.weakDurations = {0.05}; options.weakStride = 5; options.sampleWeights = weights; options.threshold = 0;
    const auto model = core::fitSindyDynamics(series, rates, core::polynomialDynamicsLibrary(1, 1), options);
    require(std::abs(model.coefficients()[1] + 1) < 1e-4 && std::abs(model.coefficients()[0]) < 1e-4, "weak-form rows carry the sample weights");
    options.sampleWeights.pop_back();
    refuses([&] { (void)core::fitSindyDynamics(series, rates, core::polynomialDynamicsLibrary(1, 1), options); }, "one value per sample",
            "weak-form weights of the wrong length are refused");
}

void modelCoordinates(const std::filesystem::path& root) {
    const auto source = record(root / "validate.npz", 200, 0.01, [](double t) { return std::vector<double>{std::cos(t), -std::sin(t)}; }, kDuffing);
    const auto model = [&](const std::string& name, std::size_t d, const std::string& schema) {
        const core::SindyDynamicsModel m(core::polynomialDynamicsLibrary(d, 1), std::vector<double>((d + 1) * d, 0.1));
        core::NpzRecord a;
        a.arrays["dynamics_model_json"] = core::NpyArray::fromString(json::dump(m.definition()));
        auto meta = json::parse(kDuffing);
        meta.object()["schema"] = schema;
        a.arrays["metadata_json"] = core::NpyArray::fromString(json::dump(meta));
        core::writeNpzAtomic(root / name, a);
        return (root / name).generic_u8string();
    };
    const auto validate = [&](const std::string& path) { return run({source}, root / "validation", "dynamics_validation", {{"model_archive", path}}); };
    require(validate(model("field.npz", 2, "dynsyslab.derived/v1")).size() == 1, "a model in the record's coordinates validates");
    refuses([&] { (void)validate(model("ssm.npz", 2, "dynsyslab.spectral-submanifold/v1")); }, "chart", "an SSM chart model is refused");
    refuses([&] { (void)validate(model("three.npz", 3, "dynsyslab.derived/v1")); }, "coordinates", "a model of another dimension is refused");
}

void ssmFromMeasurements(const std::filesystem::path& root) {
    const auto signal = [](double t) { return std::vector<double>{std::exp(-0.1 * t) * std::cos(t), -std::exp(-0.1 * t) * std::sin(t)}; };
    const auto rest = record(root / "measured-rest.npz", 2000, 0.05, signal, kMeasured);
    const auto early = record(root / "measured-early.npz", 600, 0.05, signal, kMeasured);
    const O settings{{"mode", "data"}, {"order", 3.0}, {"dynamics_order", 3.0}};
    const auto settled = metaOf(run({rest}, root / "ssm", "ssm", settings).front());
    require(settled.at("equilibrium_warning").isNull() && !settled.at("coordinate_definition").isNull(), "an SSM from measured records at rest");
    require(!metaOf(run({early}, root / "ssm", "ssm", settings).front()).at("equilibrium_warning").isNull(),
            "records that have not come to rest are reported");
    const auto forced = record(root / "measured-forced.npz", 400, 0.05, signal, R"({"forcing_type":"sine"})");
    refuses([&] { (void)run({forced}, root / "bad", "ssm", settings); }, "forced", "forced records are refused");
}

void podConstant(const std::filesystem::path& root) {
    const auto source = record(root / "pod.npz", 100, 0.05, [](double t) { return std::vector<double>{1.4 + 0.3 * std::cos(t), 0.2 + 0.3 * std::sin(2 * t)}; }, kDuffing);
    const auto archive = core::readNpz(run({source}, root / "pod", "pod_galerkin", {{"rank", 2.0}}).front());
    const auto meta = json::parse(archive.metadataJson());
    core::SystemConfiguration configuration;
    configuration.identifier = "duffing"; configuration.preset = "double_well_reference";
    const auto system = core::createSystem(configuration);
    const auto reference = archive.at("reference_state").doubles(), modes = archive.at("pod_modes").doubles();
    std::vector<double> f(2);
    system->rhs(0.0, reference.data(), f.data());
    const auto constant = archive.at("reduced_constant").doubles();
    double size = 0;
    for (std::size_t k = 0; k < 2; ++k) {
        require(std::abs(constant[k] - (modes[k] * f[0] + modes[2 + k] * f[1])) < 1e-12, "the affine term is Phi^T f(x_r)");
        size += std::abs(constant[k]);
    }
    require(size > 0.1, "the snapshot mean is not an equilibrium");
    require(meta.at("system_configuration").at("identifier").string() == "duffing" && meta.at("source_archives").array().size() == 1,
            "the model names its system and records");
}

void invariantUnits() {
    const auto separation = [](double unit) {
        std::vector<core::TimeSeries> runs;
        for (const double radius : {0.5, 1.0, 1.5}) {
            std::vector<double> t, v;
            for (int k = 0; k < 400; ++k) {
                const double s = 0.02 * k, r = radius * (1 + 0.02 * std::sin(7 * s));
                t.push_back(s); v.push_back(unit * r * std::cos(s)); v.push_back(-r * std::sin(s));
            }
            runs.emplace_back(t, v, 2);
        }
        return core::fitRunInvariant(runs, 2).separation;
    };
    const double one = separation(1.0);
    require(std::abs(separation(1e4) - one) < 1e-3 * one && std::abs(separation(1e-4) - one) < 1e-3 * one,
            "the run invariant does not depend on the coordinates' units");
}

void selfCrossings(const std::filesystem::path& root) {
    const State eight = [](double t) { return std::vector<double>{std::cos(t), std::sin(2 * t)}; };
    const State circle = [](double t) { return std::vector<double>{std::cos(t), std::sin(t)}; };
    const auto plain = record(root / "eight-plain.npz", 800, 0.05, [&](double t) { auto x = circle(t); x[0] += 5; return x; }, kMeasured);
    const auto crossed = record(root / "eight.npz", 800, 0.05, eight, kMeasured, circle);
    // The first record has no states, the second has: the scales come from the one that does.
    const auto meta = metaOf(run({plain, crossed}, root / "orbits", "orbit_geometry", {{"cycle_samples", 400.0}}).front()).at("training");
    require(meta.at("records").array()[0].at("self_crossings").number() == 0, "a closed circle does not cross itself");
    require(meta.at("records").array()[1].at("self_crossings").number() == 1, "a figure eight crosses itself once");
    require(std::abs(meta.at("self_state_ambiguity_maximum").number() - 1.0) < 0.05, "its crossing joins opposite states");
    require(meta.at("crossings").number() == 0 && meta.at("state_ambiguity_maximum").isNull(), "no cross-orbit crossing: no ambiguity value");
    require(meta.at("nearest_separation_lifted").number() > 0, "separation in all coordinates");
    refuses([&] { (void)run({plain, crossed}, root / "bad", "orbit_geometry", {{"groups", A{"one"}}}); }, "one label per source",
            "too few group labels are refused");
}

void fieldScores(const std::filesystem::path& root) {
    const auto source = record(root / "field.npz", 200, 0.01, [](double t) { return std::vector<double>{std::cos(t), -std::sin(t)}; }, kMeasured);
    const auto meta = metaOf(run({source}, root / "field", "field_model", {{"kind", "polynomial"},
        {"library", O{{"degree", 1.0}}}, {"rollout", O{{"horizon", 50.0}}}}).front());
    require(meta.at("training").at("rollout_relative_rms").isNull() && meta.at("training").at("rollout_completion").isNull(),
            "a rollout longer than the record has no score");
    require(meta.at("zero_outputs").array().empty(), "every output kept a term");
    const auto emptied = metaOf(run({source}, root / "field", "field_model", {{"kind", "polynomial"},
        {"library", O{{"degree", 1.0}, {"threshold", 1e6}}}}).front());
    require(emptied.at("zero_outputs").array().size() == 2, "outputs without terms are listed");
}

}  // namespace

int main() {
    std::filesystem::path root;
    int failures = 0;
    root = std::filesystem::temp_directory_path()
         / ("dynsyslab-model-fits-" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(root);
    const std::vector<std::pair<const char*, std::function<void()>>> tests{
        {"spectrum consumers", [&] { spectrumConsumers(root); }}, {"paired diagnostics", [] { pairedDiagnostics(); }},
        {"interpolant errors", [&] { interpolantErrors(root); }}, {"expansion residuals", [&] { expansionResiduals(root); }},
        {"history search", [&] { historySearch(root); }}, {"weak weights", [] { weakWeights(); }},
        {"model coordinates", [&] { modelCoordinates(root); }}, {"ssm from measurements", [&] { ssmFromMeasurements(root); }},
        {"pod constant", [&] { podConstant(root); }}, {"invariant units", [] { invariantUnits(); }},
        {"self crossings", [&] { selfCrossings(root); }}, {"field scores", [&] { fieldScores(root); }}};
    for (const auto& [name, test] : tests) {
        try { test(); } catch (const std::exception& error) { ++failures; std::cerr << name << ": " << error.what() << '\n'; }
    }
    std::error_code ignored;
    std::filesystem::remove_all(root, ignored);
    if (!failures) std::cout << "model fit fixes tests passed\n";
    return failures ? 1 : 0;
}
