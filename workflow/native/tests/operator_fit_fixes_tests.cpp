// Regressions of the operator fits (dmd, edmd, hdmd, the spectral family, dmdc, edmdc): the eigenfunctions,
// residuals and readouts a krom stores are those of the fit it says it is, and settings are read or refused.
#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/Decomposition.hpp>
#include <dynsyslab/core/HankelRepresentations.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanSpectralAnalysis.hpp>
#include <dynsyslab/core/Spectral.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <algorithm>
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
namespace c = dynsyslab::core;
namespace w = dynsyslab::workflow;
namespace fs = std::filesystem;
namespace json = c::json;
using Complex = std::complex<double>;

void check(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

void refuses(const std::function<void()>& call, const std::string& word, const std::string& message) {
    try { call(); } catch (const std::exception& error) {
        check(std::string(error.what()).find(word) != std::string::npos, message + " (said: " + error.what() + ")");
        return;
    }
    throw std::runtime_error(message + " (accepted)");
}

w::PostprocessResult post(const fs::path& source, const std::string& methods, const fs::path& root) {
    auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"operator-fits","methods":)" + methods + "}");
    job.at("sources") = json::Value::Array{source.generic_u8string()};
    return w::executePostprocess(job, root, {});
}

json::Value meta(const fs::path& path) { return json::parse(c::readNpz(path).metadataJson()); }

constexpr const char* kDuffing =
    R"({"schema":"dynsyslab.trajectory/v1","system":"duffing","system_preset":"double_well_reference","integration_form":"dimensionless"})";

fs::path record(const fs::path& path, double dt, const std::vector<double>& values, std::size_t width, const char* metadata) {
    std::vector<double> time;
    for (std::size_t k = 0; k < values.size() / width; ++k) time.push_back(dt * double(k));
    c::NpzRecord source;
    source.arrays["time"] = c::NpyArray::fromDoubles({time.size()}, time);
    source.arrays["values"] = c::NpyArray::fromDoubles({time.size(), width}, values);
    source.arrays["metadata_json"] = c::NpyArray::fromString(metadata);
    c::writeNpzAtomicNew(path, source);
    return path;
}

// (x, x') of a damped rotation x_{k+1} = e^{-a dt} R(w dt) x_k in skewed coordinates, with deterministic noise.
std::vector<double> rotation(std::size_t n, double dt, double noise, double phase = 0.0) {
    std::vector<double> out;
    for (std::size_t k = 0; k < n; ++k) {
        const double t = dt * double(k), g = std::exp(-0.1 * t);
        out.push_back(g * std::cos(1.7 * t + phase) + noise * std::sin(37.0 * double(k * k)));
        out.push_back(g * (0.4 * std::cos(1.7 * t + phase) - 1.7 * std::sin(1.7 * t + phase)) + noise * std::cos(53.0 * double(k * k)));
    }
    return out;
}

double stored(const c::KoopmanModel& model, std::size_t mode) {
    const auto& residual = model.spectrum().residual(mode);
    check(residual.has_value(), "every pair carries a residual");
    return residual->value;
}

void dmdLeftEigenvectors(const fs::path& root) {
    const auto values = rotation(60, 0.05, 0.02);
    for (const std::size_t rank : {std::size_t(1), std::size_t(2)})
        for (const bool exact : {true, false}) {
            c::DMDOptions options;
            options.rank = rank; options.exactModes = exact;
            const auto fit = c::dynamicModeDecomposition(values, 60, 2, 0.05, options);
            check(fit.rank == rank && fit.eigenfunctionCoefficients.size() == rank * 2, "DMD returns its left eigenvectors");
            // L A = Lambda L on the retained directions: with A U W = Phi_exact, L Phi_exact = Lambda.
            if (exact)
                for (std::size_t i = 0; i < rank; ++i) for (std::size_t j = 0; j < rank; ++j) {
                    Complex product{};
                    for (std::size_t s = 0; s < 2; ++s) product += fit.eigenfunctionCoefficients[i * 2 + s] * fit.modes[s * rank + j];
                    check(std::abs(product - (i == j ? fit.spectrum.values()[i] : Complex{})) < 1e-10, "rows are left eigenvectors of the fitted operator");
                }
            for (std::size_t k = 0; k < 60; ++k) for (std::size_t j = 0; j < rank; ++j) {
                Complex value{};
                for (std::size_t s = 0; s < 2; ++s) value += fit.eigenfunctionCoefficients[j * 2 + s] * values[2 * k + s];
                check(std::abs(value - fit.coordinates[k * rank + j]) < 1e-10, "the sample values are those functions'");
            }
        }
    const auto source = record(root / "dmd.npz", 0.05, values, 2, kDuffing);
    for (const char* settings : {"{}", R"({"rank":1})"}) {
        const auto path = post(source, std::string(R"([{"name":"dmd","settings":)") + settings + "}]", root).archives.front();
        const auto model = c::loadKoopmanModel(path);
        const auto mu = model.spectrum().discreteMultipliers();
        const auto& psi = model.samples().values;
        const std::size_t m = mu.size();
        for (std::size_t j = 0; j < m; ++j) {
            double error = 0, norm = 0;
            for (std::size_t k = 0; k + 1 < 60; ++k) {
                error += std::norm(psi[(k + 1) * m + j] - mu[j] * psi[k * m + j]);
                norm += std::norm(psi[k * m + j]);
            }
            check(std::abs(stored(model, j) - std::sqrt(error / norm)) < 1e-10, "the residual is the published functions' own");
        }
        for (std::size_t k : {std::size_t(4), std::size_t(31)})
            check(std::abs(model.evaluate(values.data() + 2 * k)[0] - psi[k * m]) < 1e-10, "the expansion evaluates them");
        const auto& readout = model.reconstructions().at("velocity");
        check(readout.outputs == 1 && readout.modes == m, "the columns have readouts");
        if (m == 2) check(readout.relativeResidual < 1e-10, "which reproduce them at full rank");
        else check(readout.relativeResidual > 1e-3, "and keep their error when truncated");
        const auto references = meta(path).at("dataset_references").at("references").array();
        check(references.size() == 1 && references[0].at("role").string() == "training", "the record is a training reference");
    }
    refuses([&] { (void)post(source, R"([{"name":"dmd","settings":{"rank":1.5}}])", root); }, "rank", "a fractional rank is refused");
}

void edmd(const fs::path& root) {
    const auto values = rotation(80, 0.02, 0.01);
    const auto source = record(root / "edmd.npz", 0.02, values, 2, kDuffing);
    refuses([&] { (void)post(source, R"([{"name":"edmd","settings":{"dictionary":{"kind":"hermite","degree":6}}}])", root); },
            "koopman_spectral", "a dictionary object never becomes degree-two monomials");
    const auto path = post(source, R"([{"name":"edmd","settings":{"polynomial_degree":2}}])", root).archives.front();
    const auto model = c::loadKoopmanModel(path);
    check(model.hasPhysicalSystem() && model.coordinates().isPhysicalState() && meta(path).at("system").string() == "duffing",
          "the edmd krom has its system");
    check(std::abs(meta(path).at("delta_t").number() - 0.02) < 1e-12, "and its sample interval");
    const auto mu = model.spectrum().discreteMultipliers();
    const std::size_t m = mu.size();
    const auto& psi = model.samples().values;
    for (std::size_t j = 0; j < m; ++j) {
        double error = 0, norm = 0;
        for (std::size_t k = 0; k + 1 < 80; ++k) {
            error += std::norm(psi[(k + 1) * m + j] - mu[j] * psi[k * m + j]);
            norm += std::norm(psi[k * m + j]);
        }
        check(std::abs(stored(model, j) - std::sqrt(error / norm)) < 1e-8 * (1 + std::sqrt(error / norm)), "edmd residuals are its pairs'");
    }
    check(model.reconstructions().at("position").relativeResidual < 1e-8, "a polynomial dictionary reads the state out");
}

// A scaled channel shapes the dictionary; the functions, samples and readouts are of the recorded values.
void channelScales(const fs::path& root) {
    const auto values = rotation(120, 0.05, 0.0);
    const auto source = record(root / "scales.npz", 0.05, values, 2, kDuffing);
    for (const char* dictionary : {R"({"kind":"polynomial","degree":2})", R"({"kind":"gaussian","centers":6,"bandwidth":0.7})",
                                   R"({"kind":"hermite","degree":3,"normalize":true})"}) {
        const auto path = post(source, std::string(R"([{"name":"resdmd","settings":{"channel_scales":[2.0,0.25],"svd_tolerance":1e-8,"dictionary":)")
                               + dictionary + "}}]", root).archives.front();
        const auto model = c::loadKoopmanModel(path);
        const std::size_t m = model.liftedDimension();
        check(model.representation().name != "interpolation", "the state identifies the coordinates");
        for (std::size_t k : {std::size_t(3), std::size_t(70)}) {
            const auto psi = model.evaluate(values.data() + 2 * k);
            for (std::size_t j = 0; j < m; ++j)
                check(std::abs(psi[j] - model.samples().values[k * m + j]) < 1e-8 * (1 + std::abs(psi[j])),
                      std::string("the expansion equals its samples: ") + dictionary);
        }
        const auto& readout = model.compression()->readouts.at("coordinates");
        if (readout.relativeTrainingError < 1e-6) {
            const auto x = model.compression()->reconstruct("coordinates", {values[20], values[21]});
            check(std::abs(x[0] - values[20]) < 1e-5 && std::abs(x[1] - values[21]) < 1e-5, "the readout is in recorded units");
        }
        const auto& position = model.reconstructions().at("position");
        if (position.relativeResidual < 1e-6)
            check(std::abs(model.reconstruct("position", values.data() + 2 * 10)[0] - values[20]) < 1e-5, "and so are the Koopman modes");
    }
    const auto plain = meta(post(source, R"([{"name":"resdmd","settings":{"dictionary":{"kind":"linear","constant":false}}}])", root).archives.front());
    check(std::abs(plain.at("delta_t").number() - 0.05) < 1e-12 && plain.at("rank").number() == 2 && !plain.at("hankel_window").isNull()
          && plain.at("dictionary").at("kind").string() == "linear" && plain.at("dataset_references").at("references").array().size() == 1,
          "the krom records its interval, rank, window, dictionary and training record");
    refuses([&] { (void)post(source, R"([{"name":"resdmd","settings":{"dictionary":{"kind":"polynomial","degre":4}}}])", root); },
            "degre", "a misspelt dictionary setting is refused");
    refuses([&] { (void)post(source, R"([{"name":"resdmd","settings":{"method":"mpedmd"}}])", root); }, "method", "a second method is refused");
    refuses([&] { (void)post(source, R"([{"name":"resdmd","settings":{"successor_replicates":[1,2]}}])", root); }, "successor_replicates",
            "replicates on a deterministic fit are refused");
}

// A measured series with no system: zero and negative multipliers, data coordinates, weights.
void measuredSpectra(const fs::path& root) {
    std::vector<double> impulse(12, 0.0);
    impulse[0] = 1.0;
    const auto zero = record(root / "impulse.npz", 0.1, impulse, 1, R"({"measurement":"impulse"})");
    const std::string linear = R"("dictionary":{"kind":"linear","constant":false})";
    const auto krom = post(zero, R"([{"name":"resdmd","settings":{)" + linear + "}}]", root).archives.front();
    const auto model = c::loadKoopmanModel(krom);
    check(model.spectrum().discreteMultipliers()[0] == Complex{} && !model.spectrum().continuousRate(0), "a zero multiplier is published");
    for (const auto& representation : model.representations())
        check(!representation.function->coordinates().isPhysicalState(), "measured values are not a state");
    refuses([&] { (void)post(zero, R"([{"name":"resdmd","settings":{)" + linear + R"(,"fixed_eigenvalues":{"krom":")"
                             + krom.generic_u8string() + R"("}}}])", root); }, "zero multiplier", "a zero multiplier has no rate to fix");

    std::vector<double> alternating;
    for (int k = 0; k < 30; ++k) alternating.push_back(std::pow(-0.9, k));
    const auto flip = record(root / "flip.npz", 0.1, alternating, 1, R"({"measurement":"flip"})");
    const auto free = post(flip, R"([{"name":"resdmd","settings":{)" + linear + "}}]", root).archives.front();
    const auto fixed = c::loadKoopmanModel(post(flip, R"([{"name":"resdmd","settings":{)" + linear + R"(,"fixed_eigenvalues":{"krom":")"
                                                + free.generic_u8string() + R"("}}}])", root).archives.front());
    check(fixed.liftedDimension() == 1 && std::abs(fixed.spectrum().discreteMultipliers()[0] + 0.9) < 1e-10 && stored(fixed, 0) < 1e-8,
          "a negative multiplier can be fixed, once");
    check(!fixed.compression()->operatorOfPairs
          && !c::koopmanCompressionFromJson(c::koopmanCompressionJson(*fixed.compression())).operatorOfPairs,
          "the operator says the pairs are not its own");

    // Pooled smooth-Birkhoff weights; specrkhs pools, and reads a lattice.
    const auto other = record(root / "flip2.npz", 0.1, [&] { auto v = alternating; for (auto& x : v) x *= 0.5; return v; }(), 1,
                              R"({"measurement":"flip"})");
    const std::string pool = R"("additional_sources":[")" + other.generic_u8string() + R"("])";
    const auto pooledKrom = post(flip, R"([{"name":"resdmd","settings":{"weight_policy":"smooth-birkhoff",)" + linear + "," + pool + "}}]", root).archives.front();
    const auto pooled = c::loadKoopmanModel(pooledKrom);
    check(std::abs(pooled.spectrum().discreteMultipliers()[0] + 0.9) < 1e-10 && pooled.samples().samples() == 2 * 29, "pooled records keep the weight policy");
    check(meta(pooledKrom).at("dataset_references").at("references").array().size() == 2, "every pooled record is a training reference");
    const auto rkhs = c::readNpz(post(flip, R"([{"name":"specrkhs","settings":{"bandwidth":0.5,"residual_grid":{"real":[-1,1,3],"imag":[0,1,2]},)"
                                      + pool + "}}]", root).archives.front());
    const auto diagnostics = c::spectralDiagnosticsFromJson(json::parse(rkhs.at("spectral_diagnostics_json").string()));
    check(diagnostics.rkhsAdjoints.at(0).nodesCount == 2 * 29 && diagnostics.rkhsAdjoints.at(0).pseudospectrum.grid.size() == 6,
          "specrkhs pools its sections and reads a lattice");
    // save_matrix publishes a matrix object, which another fit reads back.
    const auto saved = post(flip, R"([{"name":"resdmd","settings":{"save_matrix":true,)" + linear + "}}]", root).archives;
    check(saved.size() == 2 && c::dataObjectKind(c::readNpz(saved.back()).metadataJson()) == c::object_kind::matrix
          && !c::readNpz(saved.front()).contains("hankel_matrix"), "the saved matrix is an object of its own");
    const auto again = c::loadKoopmanModel(post(flip, R"([{"name":"resdmd","settings":{)" + linear + R"(,"hankel_archive":")"
                                                + saved.back().generic_u8string() + R"("}}])", root).archives.front());
    check(again.spectrum().discreteMultipliers() == c::loadKoopmanModel(saved.front()).spectrum().discreteMultipliers(), "and gives the same fit");
}

void stochasticResidual() {
    c::KoopmanSnapshotPairs data;
    data.samples = 4; data.dimension = 1; data.x = {1, 2, 3, 4}; data.y = {.8, 1.6, 2.4, 3.2};
    data.replicateCount = 2; data.successorReplicates = {.9, 1.8, 2.7, 3.6, .7, 1.4, 2.1, 2.8};
    c::SpectralDictionary d; d.dimension = 1; d.constant = false;
    c::KoopmanSpectralOptions options; options.method = "stochastic_resdmd";
    const auto residual = c::fitKoopmanSpectral(data, d, options).spectrum().residual(0);
    check(residual && residual->definition == c::residual_definition::oneStepMean && residual->value < 1e-10,
          "a stochastic fit's residual is the expectation operator's, without the innovation");
}

// The stored H-DMD residual is the window map's own over the fit's pairs, whatever the spacing of its labels.
void hdmd(const fs::path& root) {
    const double dt = 0.05;
    auto values = rotation(200, dt, 0.03);
    const auto source = record(root / "hdmd.npz", dt, values, 2, kDuffing);
    const std::string window = R"("observables":[0,1],"channel_scales":[2.0,0.5],"rank":4,"window":{"delays":6,"sample_stride":2,"snapshot_stride":5})";
    const auto path = post(source, R"([{"name":"hdmd","settings":{)" + window + R"(,"time_window":[2.0,9.0],"save_matrix":true}}])", root).archives;
    const auto model = c::loadKoopmanModel(path.front());
    const auto& map = *model.representation("expansion").function;
    const auto& layout = *map.coordinates().window;
    const c::TimeSeries series(c::readNpz(source).at("time").doubles(), values, 2);
    const auto mu = model.spectrum().discreteMultipliers();
    const std::size_t m = mu.size(), pairs = model.samples().samples() - 1;
    std::vector<double> error(m), norm(m);
    for (std::size_t k = 0; k < pairs; ++k) {
        const auto label = model.samples().sampleIndices[k];
        check(std::abs(model.samples().time[k] - dt * double(label)) < 1e-12 && model.samples().time[k] >= 2.0, "labels are rows of the full record");
        const auto x = map.evaluate(layout.window_at(series, label).data()), y = map.evaluate(layout.window_at(series, label + 2).data());
        for (std::size_t j = 0; j < m; ++j) {
            check(std::abs(x[j] - model.samples().values[k * m + j]) < 1e-7 * (1 + std::abs(x[j])), "the window map gives the samples");
            error[j] += std::norm(y[j] - mu[j] * x[j]);
            norm[j] += std::norm(x[j]);
        }
    }
    for (std::size_t j = 0; j < m; ++j)
        check(std::abs(stored(model, j) - std::sqrt(error[j] / norm[j])) < 1e-6, "the residual is one step, over the pairs");
    // C on the sample values is in recorded units: its stored error is the channel's.
    const auto& readout = model.reconstructions().at("velocity");
    double misfit = 0, size = 0;
    for (std::size_t k = 0; k <= pairs; ++k) {
        Complex value{};
        for (std::size_t j = 0; j < m; ++j) value += readout.matrix[j] * model.samples().values[k * m + j];
        const double truth = values[2 * model.samples().sampleIndices[k] + 1];
        misfit += std::norm(value - truth); size += truth * truth;
    }
    check(std::abs(readout.relativeResidual - std::sqrt(misfit / size)) < 1e-10 && readout.relativeResidual < 0.5, "readouts carry their error");
    const auto described = meta(path.front());
    check(described.at("sampling_window").number() == 6 && described.at("delay_count").number() == 6, "the delays used are recorded");
    {   // the saved matrix of a windowed stretch reads back at the same labels
        const auto matrix = c::readNpz(path.back());
        const auto ends = matrix.at("hankel_end_samples").doubles(), time = matrix.at("time").doubles();
        for (std::size_t k = 0; k < ends.size(); ++k) check(std::abs(time[k] - dt * ends[k]) < 1e-12, "its ticks index the full record");
        const std::string stored_ = R"([{"name":"hdmd","settings":{"rank":4,"hankel_archive":")" + path.back().generic_u8string() + "\"";
        const auto again = c::loadKoopmanModel(post(source, stored_ + "}}]", root).archives.front());
        check(again.samples().time == model.samples().time, "and a fit on it labels the same times");
        refuses([&] { (void)post(source, stored_ + R"(,"time_window":[2.0,9.0]}}])", root); }, "time_window", "a stored matrix takes no window");
    }
    refuses([&] { (void)post(source, R"([{"name":"hdmd","settings":{"matrix_size":20,"sampling_window":10,"delay_stride":3}}])", root); },
            "delay_stride", "an unread legacy key is refused");
    refuses([&] { (void)post(source, R"([{"name":"hankel_svd","settings":{"matrix_size":10,"sampling_window":10}}])", root); },
            "sampling_window", "H-DMD's delay count is not hankel_svd's");

    // Pooled H-DMD reads what the single fit reads.
    const auto second = record(root / "hdmd2.npz", dt, rotation(150, dt, 0.03, 0.8), 2, kDuffing);
    const std::string pool = R"(,"additional_sources":[")" + second.generic_u8string() + R"("])";
    const auto pooled = post(source, R"([{"name":"hdmd","settings":{)" + window + pool + R"(,"representations":["expansion"],"save_matrix":true}}])", root).archives;
    const auto ensemble = c::loadKoopmanModel(pooled.front());
    check(ensemble.representationNames().size() == 1 && ensemble.coordinates().window != nullptr, "pooled fits read representations");
    check(pooled.size() == 3 && c::dataObjectKind(c::readNpz(pooled.back()).metadataJson()) == c::object_kind::matrix, "and save_matrix");
    check(c::readNpz(pooled.front()).contains("terminal_modal_amplitudes") && !meta(pooled.front()).at("krom").at("input_channels").array().empty(),
          "and carry the single fit's properties");
    refuses([&] { (void)post(source, R"([{"name":"hdmd","settings":{)" + window + pool + R"(,"rank_rule":"optimal"}}])", root); }, "rank_rule",
            "a misspelt rank rule is refused");
    refuses([&] { (void)post(source, R"([{"name":"hdmd","settings":{)" + window + pool + R"(,"additional_time_series":[")"
                             + source.generic_u8string() + R"("]}}])", root); }, "additional_time_series", "one record's channel joins no other record");
    const auto named = post(source, R"([{"name":"hdmd","settings":{"observables":[{"observable":"position","derivative_order":1}],"rank":2,
        "window":{"delays":6})" + pool + "}}]", root);
    const auto observed = std::find(named.methods.begin(), named.methods.end(), "hdmd") - named.methods.begin();
    check(meta(named.archives.at(std::size_t(observed))).at("pooled").at("trajectories").number() == 2, "named observables pool");
}

fs::path solve(const fs::path& root, const char* job) {
    return w::executeJob(json::parse(job), root).archives.front();
}

void controlledFits(const fs::path& root) {
    const auto forced = solve(root, R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"forced",
        "system":{"name":"duffing","parameters":{"alpha":-1,"beta":0,"delta":0.1}},"time":{"start":0,"stop":20,"output_step":0.05},
        "initial_conditions":{"mode":"explicit","count":1,"clusters":1,"values":[[1.0,0.0]]},
        "controller":{"kind":"random_pulse","settings":{"model_amplitude":0.2,"model_pulse_duration":0.5,"seed":3}},
        "solver":{"method":"RK45","rtol":1e-10,"atol":1e-12},"archive":{"enabled":true}})");
    for (const std::string method : {"dmdc", "edmdc"}) {
        const std::string degree = method == "edmdc" ? R"(,"polynomial_degree":2)" : "";
        const auto run = post(forced, "[{\"name\":\"" + method + R"(","settings":{"export_krom":true,"time_window":[2,18])" + degree + "}}]", root);
        check(run.archives.size() == 2 && c::dataObjectKind(c::readNpz(run.archives[1]).metadataJson()) == c::object_kind::dynamicalModel,
              method + " registers its fit beside the krom");
        const auto model = c::loadKoopmanModel(run.archives.front());
        const auto fit = c::readNpz(run.archives[1]);
        const auto& map = model.discreteInputMaps().at(method);
        check(map.matrix == fit.at("modal_input_matrix").complexDoubles() && std::abs(map.sampleInterval - 0.05) < 1e-12,
              method + " keeps its input matrix on the krom");
        check(model.samples().time.front() >= 2.0 - 1e-9 && std::abs(model.samples().time[1] - model.samples().time[0] - 0.05) < 1e-9
              && model.samples().sampleIndices.front() == 40, "samples have the record's times and rows");
        for (std::size_t j = 0; j < model.liftedDimension(); ++j)
            check(model.spectrum().residual(j) && model.spectrum().residual(j)->definition == "one-step-with-input", "pairs carry their residual with input");
        const auto states = c::readNpz(run.archives.front()).at("training_states").doubles();
        check(model.reconstructions().at("position").relativeResidual < 1e-6
              && std::abs(model.reconstruct("position", states.data() + 20)[0] - states[20]) < 1e-6, "and read the state out, its centre included");
    }
    // A dimensional record of a model that integrates without dimensions: the krom is of the model's state.
    const auto recorded = solve(root / "bubble", R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"bubble",
        "system":{"name":"rpe","preset":"air_water_20c","parameters":{}},
        "time":{"start":0,"stop":4e-6,"output_step":2e-8,"coordinate_system":"dimensional"},
        "initial_conditions":{"mode":"explicit","count":1,"values":[[1.05e-5,0]]},
        "controller":{"kind":"random_pulse","settings":{"model_amplitude":0.05,"model_pulse_duration":0.5,"seed":3}},
        "solver":{"method":"DOP853","rtol":1e-9,"atol":1e-15},"archive":{"enabled":true}})");
    auto declared = c::readNpz(recorded);  // a solve does not record its inputs' units; the conversion needs them
    auto description = meta(recorded);
    description.object()["control_history"] = json::parse(R"({"coordinate_system":"dimensionless","units":"p_control/p0"})");
    const double timeScale = 3.0123833037972492e-6;  // R0 sqrt(rho/p0) of the preset
    description.object()["nondimensionalization"] = json::Value::Object{{"time_scale_s", timeScale}};
    declared.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(description));
    const auto bubble = root / "bubble.npz";
    c::writeNpzAtomicNew(bubble, declared);
    if (meta(bubble).at("archive_coordinate_system").string() == "dimensional") {
        const auto path = post(bubble, R"([{"name":"edmdc","settings":{"export_krom":true,"polynomial_degree":2}}])", root).archives.front();
        const auto states = c::readNpz(path).at("training_states").doubles();
        check(states[0] > 0.5 && states[0] < 2.0, "the exported krom's state is dimensionless");
        check(std::abs(c::loadKoopmanModel(path).spectrum().sampleInterval() * timeScale / 2e-8 - 1.0) < 1e-9, "and so is its sample interval");
    } else {
        throw std::runtime_error("the dimensional record of the test is not dimensional");
    }
}

void havokClock(const fs::path& root) {
    std::vector<double> time, values;
    for (int k = 0; k < 60; ++k) { time.push_back(1e-6 * k + (k == 30 ? 4e-7 : 0.0)); values.push_back(std::sin(0.3 * k) + 0.2 * std::cos(0.9 * k)); }
    c::HAVOKOptions options; options.delays = 10; options.rank = 3;
    refuses([&] { (void)c::havokDecomposition(values, time, 60, 1, options); }, "uniform", "an irregular microsecond clock is irregular");
    const auto source = record(root / "havok.npz", 0.05, rotation(80, 0.05, 0.01), 2, kDuffing);
    const auto path = post(source, R"([{"name":"havok","settings":{"delays":10,"rank":3,"observable":1}}])", root).archives.front();
    check(meta(path).at("system").string() == "duffing" && std::abs(meta(path).at("delta_t").number() - 0.05) < 1e-12, "havok records its system and interval");
    refuses([&] { (void)post(source, R"([{"name":"havok","settings":{"delays":10,"rank":3,"time_window":[0,1]}}])", root); }, "time_window",
            "a setting havok does not read is refused");
}

// A fit of chosen stored columns keeps which ones they are: its readouts, their errors, its window map and
// its eigenfunctions' domain are those columns', whatever their order in the request.
void chosenColumns(const fs::path& root) {
    const auto values = rotation(400, 0.05, 0.0);
    const auto source = record(root / "columns.npz", 0.05, values, 2, kDuffing);
    const auto readoutError = [&](const c::KoopmanModel& model, const std::string& name, std::size_t column) {
        const auto& samples = model.samples();
        const auto* modes = model.spectrum().koopmanModes(name);
        check(modes != nullptr, name + " readout");
        double error = 0, size = 0;
        for (std::size_t k = 0; k < samples.samples(); ++k) {
            Complex value{};
            for (std::size_t j = 0; j < samples.modes; ++j) value += modes->matrix[j] * samples.values[k * samples.modes + j];
            const double exact = values[2 * samples.sampleIndices[k] + column];
            error += std::pow(value.real() - exact, 2); size += exact * exact;
        }
        return std::sqrt(error / size);
    };
    for (const char* columns : {R"(["velocity"])", "[1]"}) {
        const auto hdmd = post(source, std::string(R"([{"name":"hdmd","settings":{"window":{"delays":20},"rank":2,"representations":["expansion"],"observables":)")
            + columns + "}}]", root).archives.front();
        const auto model = c::loadKoopmanModel(hdmd);
        const std::string name = model.spectrum().koopmanModes("velocity") ? "velocity" : "state_1";  // an index may keep its own label
        check(readoutError(model, name, 1) < 1e-8, "H-DMD's readout of the second column");
        const auto record = c::readNpz(hdmd);
        check(record.at("reconstruction_error__" + name).doubles()[2] < 1e-8, "its stored error");
        check(record.at("eigenfunction_value_error").doubles()[0] < 1e-8, "its window map reads that column");
        const auto spectral = post(source, std::string(R"([{"name":"resdmd","settings":{"window":{"delays":4},"dictionary":{"kind":"linear","constant":false},"rank":2,"observables":)")
            + columns + "}}]", root).archives.front();
        check(readoutError(c::loadKoopmanModel(spectral), name, 1) < 1e-8, "ResDMD's readout of the second column");
    }
    // Both columns in the other order: functions of (velocity, position), not of the state (position, velocity).
    const auto swapped = post(source, R"([{"name":"resdmd","settings":{"dictionary":{"kind":"polynomial","degree":2},"observables":["velocity","position"]}}])", root).archives.front();
    const auto model = c::loadKoopmanModel(swapped);
    check(readoutError(model, "position", 0) < 1e-8 && readoutError(model, "velocity", 1) < 1e-8, "swapped readouts");
    const auto& samples = model.samples();
    const auto row = samples.sampleIndices[17];
    const auto psi = model.evaluate(values.data() + 2 * row);
    for (std::size_t j = 0; j < samples.modes; ++j)
        check(std::abs(psi[j] - samples.values[17 * samples.modes + j]) < 1e-8, "the evaluated functions are the samples' at the same state");
    // The same from a stored matrix, also one that recorded the place in the request.
    const auto matrix = post(source, R"([{"name":"hankel_matrix","settings":{"window":{"delays":20},"observables":["velocity"]}}])", root).archives.front();
    auto old = c::readNpz(matrix);
    auto oldMeta = json::parse(old.metadataJson());
    check(oldMeta.at("hankel_window").at("channels").array()[0].at("measurement_column").number() == 1.0, "the layout holds the series' column");
    oldMeta.at("hankel_window").at("channels").array()[0].at("measurement_column") = 0.0;
    old.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(oldMeta));
    const auto oldPath = root / "old-matrix.npz";
    c::writeNpzAtomic(oldPath, old);
    for (const auto& path : {matrix, oldPath})
        check(readoutError(c::loadKoopmanModel(post(source, R"([{"name":"hdmd","settings":{"rank":2,"hankel_archive":")" + path.generic_u8string()
            + "\"}}]", root).archives.front()), "velocity", 1) < 1e-8, "a stored matrix of the second column");
}

}  // namespace

int main() {
    fs::path root;
    try {
        root = fs::temp_directory_path() / ("dynsyslab-operator-fits-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        fs::create_directories(root);
        dmdLeftEigenvectors(root);
        edmd(root);
        channelScales(root);
        measuredSpectra(root);
        stochasticResidual();
        hdmd(root);
        controlledFits(root);
        havokClock(root);
        chosenColumns(root);
        std::error_code ignored;
        fs::remove_all(root, ignored);
        std::cout << "operator fit tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "operator fit tests failed: " << error.what() << '\n';
        std::error_code ignored;
        if (!root.empty()) fs::remove_all(root, ignored);
        return 1;
    }
}
