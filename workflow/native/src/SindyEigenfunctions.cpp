// The "sindy" post-processing method: polynomial Koopman eigenfunctions fitted to the generator
// equation grad(psi)·f = lambda psi over a monomial dictionary (SINDy: Brunton, Proctor & Kutz, PNAS
// 113:3932, 2016; Koopman eigenfunctions as its null vectors: Kaiser, Kutz & Brunton, Mach. Learn.:
// Sci. Technol. 2:035023, 2021). What it is given decides what it publishes (see
// docs/architecture/EIGENFUNCTION_OBJECTS.md, "Adding representations with SINDy"):
//   eigenvalues (settings), a spectrum, or training data alone -> new eigenfunctions objects;
//   eigenfunctions objects or a K-ROM -> the same eigenfunctions with a calibrated polynomial
//   representation added (an extension object; the input's own representations are kept by reference).
#include "PostprocessInternal.hpp"
#include "JobDefaults.hpp"
#include <dynsyslab/core/SpectrumArchive.hpp>
#include "CoordinateChangeKinds.hpp"
#include "ObjectPublishing.hpp"
#include "SampledDomain.hpp"
#include "SindyCalibration.hpp"
#include "SindyTraining.hpp"
#include "DictionaryTerms.hpp"
#include "TimeSeriesSource.hpp"

#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/LongPath.hpp>
#include <dynsyslab/core/SINDy.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <optional>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
namespace {
using Complex = std::complex<double>;

// What SINDy was given, in order of precedence: "eigenvalues" (a list, or "from_data"), "krom",
// "eigenfunctions", "spectrum_archive", the preceding method's object; nothing at all means from data.
struct Given {
    enum class Kind { eigenvalues, spectrum, krom, data } kind = Kind::data;
    std::filesystem::path path;            // the object read
    bool named = false;                    // by the settings; else the preceding stage published it
    std::vector<Complex> rates;            // eigenvalues/spectrum
    std::optional<c::Spectrum> spectrum;   // spectrum: the object read, with its domain, interval and branches
};

std::vector<std::size_t> indexList(const json::Value& values, const char* what) {
    std::vector<std::size_t> out;
    for (const auto& value : values.array()) {
        const double number = value.number(-1.0);
        if (!(number >= 0) || std::floor(number) != number) throw std::invalid_argument(std::string(what) + " must be nonnegative integers");
        out.push_back(std::size_t(number));
    }
    return out;
}

std::vector<std::size_t> selectModes(const json::Value& settings, std::size_t count) {
    std::vector<std::size_t> out;
    if (!settings.at("modes").isNull()) out = indexList(settings.at("modes"), "SINDy modes");
    else for (std::size_t j = 0; j < count; ++j) out.push_back(j);
    if (out.empty()) throw std::invalid_argument("SINDy modes is empty");
    for (const auto mode : out) if (mode >= count) throw std::invalid_argument("SINDy mode index out of range");
    return out;
}

// Each nonreal eigenvalue with its conjugate, added after it unless listed: the functions of a real system come in pairs.
std::vector<Complex> wholePairs(std::vector<Complex> rates) {
    std::vector<Complex> out;
    const auto listed = [](const std::vector<Complex>& values, Complex value) {
        return std::any_of(values.begin(), values.end(), [&](Complex v) { return std::abs(v - value) <= 1e-9 + 1e-7 * std::abs(value); });
    };
    for (const auto rate : rates) {
        out.push_back(rate);
        if (std::abs(rate.imag()) > 1e-12 * std::max(1.0, std::abs(rate)) && !listed(rates, std::conj(rate))) out.push_back(std::conj(rate));
    }
    return out;
}

Given resolveGiven(const json::Value& settings, const std::filesystem::path& preceding) {
    Given given;
    const auto& eigenvalues = settings.at("eigenvalues");
    std::size_t named = 0;
    for (const char* key : {"krom", "eigenfunctions", "spectrum_archive"}) named += settings.at(key).string().empty() ? 0 : 1;
    if (named + (eigenvalues.isNull() ? 0 : 1) > 1)
        throw std::invalid_argument("give SINDy one of eigenvalues, krom, eigenfunctions and spectrum_archive");
    if (!settings.at("modes").isNull() && (!eigenvalues.isNull() || (!named && preceding.empty())))
        throw std::invalid_argument("SINDy modes selects modes of a krom or spectrum");
    if (std::holds_alternative<std::string>(eigenvalues.storage())) {
        if (eigenvalues.string() != "from_data") throw std::invalid_argument("SINDy eigenvalues must be a list or \"from_data\"");
        return given;
    }
    if (!eigenvalues.isNull()) {
        given.kind = Given::Kind::eigenvalues;
        for (const auto& pair : eigenvalues.array()) {
            const auto& parts = pair.array();
            given.rates.emplace_back(parts.at(0).number(), parts.size() > 1 ? parts[1].number() : 0.0);
        }
        if (given.rates.empty()) throw std::invalid_argument("SINDy eigenvalues is empty");
        given.rates = wholePairs(std::move(given.rates));
        return given;
    }
    std::string path = preceding.u8string();
    for (const char* key : {"krom", "eigenfunctions", "spectrum_archive"})
        if (!settings.at(key).string().empty()) path = settings.at(key).string();
    if (path.empty()) return given;  // from data
    given.path = std::filesystem::u8path(path);
    given.named = named > 0;
    const auto archive = c::readNpz(given.path);
    if (c::isKrom(archive)) { given.kind = Given::Kind::krom; return given; }  // its spectrum and eigenfunctions
    given.kind = Given::Kind::spectrum;  // any archive with eigenvalues
    given.spectrum = c::readSpectrumArrays(archive);
    if (!settings.at("modes").isNull())
        given.spectrum = given.spectrum->extract(given.spectrum->withConjugates(selectModes(settings, given.spectrum->size())));
    given.rates = given.spectrum->continuousRates();
    return given;
}

const char* kindName(Given::Kind kind) {
    switch (kind) {
        case Given::Kind::eigenvalues: return "eigenvalues";
        case Given::Kind::spectrum: return "spectrum";
        case Given::Kind::krom: return "krom";
        default: return "data";
    }
}

// The records' common step, 0 when they have none.
double commonStep(const SourceData& source) {
    double dt = 0.0;
    for (std::size_t k = 1; k < source.samples(); ++k) {
        const double step = source.time()[k] - source.time()[k - 1];
        if (k == 1) dt = step;
        else if (std::abs(step - dt) > 1e-7 * std::abs(dt)) return 0.0;
    }
    return dt;
}

}  // namespace

std::filesystem::path runSindy(const SourceData& givenSource, const json::Value& givenSettings,
                               const std::filesystem::path& spectrumPath,
                               const std::filesystem::path& root, const std::string& label) {
    const auto input = analyticCoordinateInput(givenSource, givenSettings);
    const auto& fullSource = input.source;
    const auto& settings = input.settings;
    const auto selectedRows = sindyRows(fullSource, settings);
    const auto& source = selectedRows;
    const double dt = commonStep(fullSource);  // 0: no common step, so the eigenvalues stay continuous rates
    c::KoopmanSINDyOptions options;
    options.polynomialDegree = static_cast<std::size_t>(settings.at("polynomial_degree").number(jobDefault("sindy-eigenfunctions.polynomial_degree")));
    options.threshold = settings.at("threshold").number(jobDefault("sindy-eigenfunctions.threshold"));
    options.maximumIterations = static_cast<std::size_t>(settings.at("max_iterations").number(jobDefault("sindy-eigenfunctions.max_iterations")));
    options.normalizeStates = settings.at("normalize").boolean(true);
    options.includeConstant = settings.at("include_constant").boolean(true);
    options.reuseConjugateFits = settings.at("reuse_conjugate_fits").boolean(true);
    const bool trainingValues = settings.at("compute_training_values").boolean(false);
    const auto nullspace = settings.at("nullspace_solver").string("gram");
    if (nullspace != "gram" && nullspace != "svd") throw std::invalid_argument("SINDy nullspace_solver must be gram or svd");
    // Both names select the one QR/SVD solver (SindyLibrary.hpp).
    if (!settings.at("center").isNull()) {  // the point the polynomial library is written about
        const auto& value = settings.at("center");
        if (std::holds_alternative<std::string>(value.storage())) {
            if (value.string() != "mean") throw std::invalid_argument("SINDy center must be \"mean\" or a list of coordinates");
        } else for (const auto& item : value.array()) options.center.push_back(item.number());
    }
    // Options of the fit itself (core/SINDy.hpp KoopmanSINDyOptions).
    if (!settings.at("rescale").isNull()) {
        if (std::holds_alternative<double>(settings.at("rescale").storage())) options.rescale = {settings.at("rescale").number()};
        else for (const auto& value : settings.at("rescale").array()) options.rescale.push_back(value.number());
    }
    options.sparsification = settings.at("sparsification_policy").string("iterative-relative");
    options.directionalDerivative = settings.at("directional_derivative").string("analytic");
    options.directionalStep = settings.at("directional_step").number(jobDefault("sindy-eigenfunctions.directional_step"));
    auto given = resolveGiven(settings, spectrumPath);
    const auto sourceMetadata = source.metadataJson.empty() ? json::Value{} : json::parse(source.metadataJson);
    if (sourceMetadata.at("value_space").string() == "history-coordinates" || settings.at("input_space").string() == "coordinates") {
        if (given.kind == Given::Kind::krom)  // coordinate SINDy reads a spectrum
        {
            const auto model = c::loadKoopmanModel(given.path);
            given.spectrum = model.spectrum().extract(model.spectrum().withConjugates(selectModes(settings, model.liftedDimension())));
            given.rates = given.spectrum->continuousRates();
        }
        if (given.rates.empty()) throw std::invalid_argument("coordinate SINDy needs eigenvalues, a spectrum or eigenfunctions");
        return runCoordinateSindy(source, settings, given.path, given.rates, given.spectrum, options, root, label);
    }
    if (!isStateRecord(source) && settings.at("domain").isNull() && settings.at("domain_points").isNull())
        throw std::invalid_argument("SINDy reads states here, and " + source.path.filename().u8string() + " holds coordinates or "
            "measurements; give \"input_space\": \"coordinates\" to fit functions of its columns");
    for (const char* key : {"derivative_array", "input_dimension"})
        if (!settings.at(key).isNull())
            throw std::invalid_argument(std::string("SINDy ") + key + " is for coordinate records (input_space coordinates)");
    // The system's vector field and observables are written in integration coordinates.
    if (settings.at("analysis_coordinates").string() == "archive" && loadSource(givenSource.path).values() != givenSource.values())
        throw std::invalid_argument("SINDy on states uses the system, which is written in integration coordinates; "
                                    "analysis_coordinates archive gives other units here");
    const bool includeInputTerms = settings.at("include_input_terms").boolean(true);
    const auto gammaMethod = settings.at("gamma_method").string("system_rhs");
    if (gammaMethod != "system_rhs" && gammaMethod != "finite_difference")
        throw std::invalid_argument("SINDy gamma_method must be system_rhs or finite_difference");
    // One trajectory, several pooled with their boundaries kept, or a state-space domain (SindyTraining.hpp).
    auto training = sindyTraining(source, settings, gammaMethod == "system_rhs", includeInputTerms);
    if (!settings.at("derivative").isNull()) {
        if (gammaMethod == "system_rhs") throw std::invalid_argument("SINDy derivative goes with gamma_method finite_difference");
        training.velocities = trajectoryRates(training.states, training.time, training.dimension, training.segments,
                                              settings.at("derivative"));
    }
    const auto& velocities = training.velocities;
    if (!training.oneTrajectory()) options.segments = training.segments;
    auto system = c::createSystem(systemConfiguration(source));
    const auto catalog = system->observableCatalog();
    c::Observable coordinates = coordinateObservable(settings, catalog);
    // A dictionary other than the polynomial library, on the fit's coordinates.
    options.dictionary = jobDictionary(settings.at("dictionary"), coordinates.outputDimension(), coordinates.descriptor().outputNames);

    // The eigenvalues, and for eigenfunctions or a K-ROM the eigenfunctions themselves.
    json::Value::Object estimateRecord;
    std::optional<c::KoopmanModel> base;  // a krom: the SINDy krom is its child (its modes, one more representation)
    std::vector<std::size_t> modes;
    SampleStates anchors;
    std::vector<Complex> anchorValues;  // the eigenfunctions' values there (rows x modes)
    if (given.kind == Given::Kind::data) {
        // Kaiser, Kutz & Brunton (2021), Algorithm 1 (SINDy.hpp): eigenvalues from the library generator.
        c::KoopmanSINDyEigenvalueOptions estimate;
        estimate.validationTolerance = settings.at("validation_tolerance").number(jobDefault("sindy-eigenfunctions.validation_tolerance"));
        estimate.refinementIterations = std::size_t(settings.at("refinement_iterations").number(jobDefault("sindy-eigenfunctions.refinement_iterations")));
        if (!training.oneTrajectory()) throw std::invalid_argument("SINDy eigenvalues from data need one trajectory");
        if (options.dictionary) throw std::invalid_argument("SINDy eigenvalues from data use the polynomial library; give eigenvalues for a dictionary fit");
        const auto found = c::estimateKoopmanEigenvaluesInCoordinates(training.states, training.samples, training.dimension,
            training.time, coordinates, velocities, options, estimate);
        if (found.eigenvalues.empty())
            throw std::invalid_argument("SINDy found no eigenvalue that passes validation on this data ("
                + std::to_string(found.candidates) + " candidates); raise validation_tolerance or the polynomial degree");
        given.rates = wholePairs(found.eigenvalues);
        json::Value::Array initial, errors;
        for (const auto value : found.initial) initial.emplace_back(json::Value::Array{value.real(), value.imag()});
        for (const auto value : found.validationError) errors.emplace_back(value);
        estimateRecord = {{"algorithm", "Kaiser, Kutz & Brunton 2021, Algorithm 1 (library generator, null vectors, Rayleigh update)"},
                          {"candidates", double(found.candidates)}, {"rejected", double(found.rejected)},
                          {"initial", initial}, {"validation_error", errors}, {"validation_tolerance", estimate.validationTolerance}};
    } else if (given.kind == Given::Kind::krom) {
        const auto all = c::loadKoopmanModel(given.path);
        modes = all.spectrum().withConjugates(selectModes(settings, all.liftedDimension()));
        base.emplace(all.extract(modes));
        given.rates = base->spectrum().continuousRates();
        if (base->samples().samples()) {
            anchors = trainingStates(*base);  // the dynamical states at the eigenfunctions' samples
            anchorValues = base->samples().values;
        } else if (base->hasPhysicalSystem() && !base->requiresExternalCoordinates()) {
            // Eigenfunctions without samples: their values at the training states.
            anchors.dimension = training.dimension;
            anchors.values = training.states;
            for (std::size_t k = 0; k < training.samples; ++k) {
                const auto values = base->evaluate(training.states.data() + k * training.dimension);
                anchorValues.insert(anchorValues.end(), values.begin(), values.end());
            }
        }
        if (!anchorValues.empty() && anchors.dimension != training.dimension)
            throw std::invalid_argument("the eigenfunctions' samples are not states of this training series; "
                                        "give \"eigenvalues\" to fit new eigenfunctions instead");
        for (const auto& name : base->representationNames())
            if (name == "polynomial" && given.named && !settings.at("refit").boolean(false))
                throw std::invalid_argument("these eigenfunctions already have a polynomial representation; give \"refit\": true to fit another object");
    }
    const auto& continuous = given.rates;

    // Fit: the null space of the generator equation (default; Kaiser, Kutz & Brunton 2021), or, on
    // request, anchored to the eigenfunctions' own values. The anchored fit trades generator residual
    // for agreement with the references, so where the dictionary cannot represent them (H-DMD values
    // on a late window, say) its polynomial is no longer an eigenfunction; it is opt-in.
    const bool reference = base.has_value();
    const auto fitMode = settings.at("fit").string("nullspace");
    if (fitMode != "anchored" && fitMode != "nullspace") throw std::invalid_argument("SINDy fit must be anchored or nullspace");
    if (fitMode == "anchored" && !reference) throw std::invalid_argument("an anchored SINDy fit needs eigenfunctions to anchor to");
    const std::size_t anchorRows = reference ? anchorValues.size() / continuous.size() : 0;
    if (fitMode == "anchored") {
        if (!anchorRows) throw std::invalid_argument("an anchored SINDy fit needs the eigenfunctions' values");
        options.anchorStates = &anchors.values;
        options.anchorValues = &anchorValues;
        options.anchorWeight = settings.at("anchor_weight").number(1.0);
    }
    auto result = c::fitKoopmanEigenfunctionsInCoordinates(training.states, training.samples, training.dimension, training.time,
                                                           continuous, coordinates, velocities, options);
    // Calibrate the scale and phase to the reference values (anchored fits are already on them; their
    // scale is still the least-squares one), or normalize when there are none or they disagree.
    const double tolerance = settings.at("agreement_tolerance").number(jobDefault("sindy-eigenfunctions.agreement_tolerance"));
    Calibration calibration;
    {
        const std::size_t stride = std::max<std::size_t>(1, training.samples / 2000);
        std::vector<double> rows;
        for (std::size_t k = 0; k < training.samples; k += stride)
            rows.insert(rows.end(), training.states.begin() + k * training.dimension, training.states.begin() + (k + 1) * training.dimension);
        const std::size_t count = rows.size() / training.dimension;
        const auto q = polynomialValues(result, coordinates, rows, count);
        if (anchorRows) {
            const auto p = polynomialValues(result, coordinates, anchors.values, anchorRows);
            calibration = calibrate(result, p, &anchorValues, anchorRows, q, count, tolerance, fitMode == "nullspace");
        } else {
            calibration = calibrate(result, {}, nullptr, 0, q, count, tolerance, true);
        }
    }
    json::Value::Array flagged, calibrationKinds;
    for (std::size_t j = 0; j < calibration.mismatch.size(); ++j) {
        if (reference && !calibration.referenced[j]) flagged.emplace_back(double(j));
        calibrationKinds.emplace_back(fitMode == "anchored" ? "anchored" : calibration.referenced[j] ? "reference" : "normalized");
    }
    // The krom's C and B belong to its eigenfunctions: they carry over only where every polynomial agrees.
    const bool sameFunctions = reference && flagged.empty();

    c::NpzRecord archive;
    c::DataOrigin origin{"sindy", settings, {dataReference(fullSource.path, "time_series")}};
    for (std::size_t k = 1; k < training.sources.size(); ++k) origin.inputs.push_back(dataReference(training.sources[k], "time_series"));
    if (!given.path.empty()) origin.inputs.push_back(dataReference(given.path, reference ? "krom" : "spectrum"));
    std::shared_ptr<const c::FunctionRepresentation> polynomial = std::make_shared<const c::FunctionExpansion>(result.functions);
    const bool makeDefault = settings.at("make_default").boolean(true);
    std::optional<c::KoopmanModel> krom;
    json::Value::Array droppedMaps;
    if (trainingValues && !training.oneTrajectory())
        throw std::invalid_argument("SINDy compute_training_values needs one trajectory");
    if (reference) {  // the same eigenfunctions, one more representation; the base's by reference (its parent)
        krom.emplace(std::move(*base));
        const auto names = krom->representationNames();
        if (std::find(names.begin(), names.end(), c::representationName(*polynomial)) != names.end()) {
            krom->replaceRepresentation(polynomial);
            if (makeDefault) krom->useRepresentation(c::representationName(*polynomial));
        } else {
            krom->addRepresentation(polynomial, makeDefault);
        }
        // The origin locates the samples' series: the parent's stays while its samples do.
        if (!krom->samples().samples()) krom->setOrigin(origin);
        if (makeDefault && !sameFunctions)
            for (const auto& name : krom->dropInputMaps()) droppedMaps.emplace_back(name);
        // The pairs' residuals describe the evaluated eigenfunction: with the polynomial evaluated they
        // are this fit's generator residuals; with make_default false the parent's stay.
        if (makeDefault)
            for (std::size_t j = 0; j < krom->liftedDimension(); ++j) krom->setResidual(j, result.spectrum.residual(j));
    } else {
        c::EigenfunctionSamples samples;
        samples.modes = continuous.size();
        if (trainingValues && training.oneTrajectory()) {  // the calibrated eigenfunctions at the training rows
            samples.values = polynomialValues(result, coordinates, source.values(), source.samples());
            for (std::size_t k = 0; k < source.samples(); ++k) {  // rows of the input series, matched by time
                const auto found = std::lower_bound(fullSource.time().begin(), fullSource.time().end(), source.time()[k] - 1e-12);
                samples.sampleIndices.push_back(std::size_t(found - fullSource.time().begin()));
                samples.time.push_back(source.time()[k]);
            }
        }
        // A given spectrum keeps its domain, interval and branches; else rates with the record's step.
        std::vector<Complex> discrete;
        for (const auto value : continuous) discrete.push_back(std::exp(value * dt));
        auto spectrum = given.spectrum ? *given.spectrum
            : dt > 0 ? c::Spectrum::fromDiscrete(discrete, continuous, dt, origin) : c::Spectrum::fromContinuousRates(continuous);
        spectrum.adoptEvidence(result.spectrum);  // the pairs' generator residuals
        krom.emplace(std::move(spectrum), samples, origin,
                     std::vector<std::shared_ptr<const c::FunctionRepresentation>>{polynomial});
        krom->bindSystem(systemConfiguration(source));
        if (krom->spectrum().sampleInterval() > 0)
            archive.arrays["sample_interval"] = c::NpyArray::fromDoubles({1}, {krom->spectrum().sampleInterval()});
    }
    const std::size_t m = continuous.size();
    archive.arrays["training_residual_maximum"] = c::NpyArray::fromDoubles({m}, result.diagnostics.residualMaximum);
    archive.arrays["calibration_scale"] = c::NpyArray::fromComplex({m}, calibration.scale);
    if (reference) archive.arrays["agreement_mismatch"] = c::NpyArray::fromDoubles({m}, calibration.mismatch);
    const bool archiveDerivatives = settings.at("archive_coordinate_derivatives").boolean(false);
    if (archiveDerivatives && (velocities.empty() || !coordinates.hasAnalyticJacobian()))
        throw std::invalid_argument("coordinate derivative evidence requires system_rhs and an analytic coordinate Jacobian");
    if (archiveDerivatives) {  // requested evidence: the coordinates' exact rates and Jacobians at the samples
        archive.arrays["training_coordinate_velocities"] = c::NpyArray::fromDoubles({training.samples, coordinates.outputDimension()},
            coordinates.pushForwardRealBatch(training.states, velocities, training.samples, c::ObservableJacobianBackend::analytic));
        std::vector<double> gradients;
        gradients.reserve(training.samples * coordinates.outputDimension() * training.dimension);
        for (std::size_t row = 0; row < training.samples; ++row)
            for (const auto value : coordinates.jacobian(training.states.data() + row * training.dimension,
                                                         c::ObservableJacobianBackend::analytic))
                gradients.push_back(value.real());
        archive.arrays["training_coordinate_jacobians"] = c::NpyArray::fromDoubles(
            {training.samples, coordinates.outputDimension(), training.dimension}, gradients);
    }

    c::KoopmanModel fittedModel(result, systemConfiguration(source));
    std::vector<std::string> reconstructionNames;
    for (const auto& value : settings.at("reconstruction_observables").array()) reconstructionNames.push_back(value.string());
    // "reconstruction":"none" skips the all-mode least-squares C fit, which dominates SINDy runtime for
    // a full H-DMD spectrum and is unused by state-Jacobian/coordinate-target control.
    const bool skipReconstruction = settings.at("reconstruction").string() == "none";
    if (skipReconstruction && !reconstructionNames.empty())
        throw std::invalid_argument("reconstruction \"none\" conflicts with reconstruction_observables");
    // With make_default false the krom still evaluates its own eigenfunctions, whose readouts stay.
    if (reconstructionNames.empty() && !skipReconstruction && !(reference && !makeDefault && krom->hasReconstruction("state")))
        reconstructionNames.push_back("state");
    // Readouts of eigenfunctions the polynomial does not reproduce describe other functions: refit them.
    json::Value::Array keptReadouts;
    if (reference && makeDefault && !sameFunctions)
        for (const auto& [name, readout] : krom->reconstructions()) {
            (void)readout;
            if (std::find(reconstructionNames.begin(), reconstructionNames.end(), name) != reconstructionNames.end()) continue;
            if (catalog.contains(name) && !skipReconstruction) reconstructionNames.push_back(name);
            else keptReadouts.emplace_back(name);
        }
    // Readout transfer: given a krom, its readouts C apply to these same eigenfunctions once their scale
    // and phase are calibrated to its values (eigenfunctions are defined up to a factor; the anchored
    // calibration fixes it). The transfer is accepted when every mode agrees with its reference within
    // "readout_transfer" tolerance (default 0.2); then the inherited C are kept, else they are refitted.
    json::Value transferRecord;
    const auto& transferSetting = settings.at("readout_transfer");
    if (reference && (transferSetting.boolean(false) || std::holds_alternative<json::Value::Object>(transferSetting.storage()))) {
        const double transferTolerance = transferSetting.at("tolerance").number(jobDefault("sindy-eigenfunctions.tolerance"));
        double worst = 0;
        for (const double value : calibration.mismatch) worst = std::max(worst, value);
        const bool passed = sameFunctions && std::isfinite(worst) && worst <= transferTolerance;
        json::Value::Array transferred, refitted;
        for (const auto& [name, readout] : krom->reconstructions()) {
            (void)readout;
            if (passed) transferred.emplace_back(name);
            else if (std::find(reconstructionNames.begin(), reconstructionNames.end(), name) == reconstructionNames.end()
                     && catalog.contains(name)) { reconstructionNames.push_back(name); refitted.emplace_back(name); }
        }
        if (passed)  // the transferred readouts are the parent's; fit only those it lacks
            reconstructionNames.erase(std::remove_if(reconstructionNames.begin(), reconstructionNames.end(),
                [&](const std::string& name) { return krom->hasReconstruction(name); }), reconstructionNames.end());
        transferRecord = json::Value::Object{{"method", "eigenfunction-scale-aligned C transfer"}, {"passed", passed},
            {"tolerance", transferTolerance}, {"maximum_relative_alignment_residual", worst},
            {"transferred", transferred}, {"refitted", refitted}};
    }
    for (const auto& name : reconstructionNames)  // C of each named observable, on the evaluated eigenfunctions
        krom->setReconstruction(name, c::fitObservableReconstruction(reference && !makeDefault ? *krom : fittedModel, training.states, training.samples, catalog.at(name),
                                                                     settings.at("reconstruction_ridge").number(0.0)));
    const std::string gamma = gammaMethod;
    std::vector<double> multipliers(coordinates.outputDimension(), 1.0);  // rescale after normalization
    for (std::size_t i = 0; i < multipliers.size() && !options.rescale.empty(); ++i)
        multipliers[i] = options.rescale[options.rescale.size() == 1 ? 0 : i];
    auto sindyMeta = json::parse(metadata(source,
        "koopman-with-sindy", label, "\"eigenvalue_domain\":\"discrete-time\","
        "\"generator_eigenvalue_domain\":\"continuous-time\",\"generator_conversion\":"
        "\"lambda=log(mu)/delta_t\",\"delta_t\":" + jsonNumber(krom->spectrum().sampleInterval())
        + ",\"polynomial_degree\":" + std::to_string(options.polynomialDegree)
        + ",\"feature_count\":" + std::to_string(result.functions.dictionary().size())
        + ",\"threshold\":" + std::to_string(options.threshold)
        + ",\"sample_stride\":" + std::to_string(static_cast<long long>(settings.at("sample_stride").number(1)))
        + ",\"training_samples\":" + std::to_string(training.samples)
        + ",\"source_samples\":" + std::to_string(fullSource.samples())
        + ",\"gamma_method\":\"" + gamma + "\",\"state_preprocessing\":{\"center\":"
        + jsonArray(result.functions.monomial() ? result.functions.monomialTable().center : std::vector<double>{})
        + ",\"scale\":" + jsonArray(result.functions.monomial() ? result.functions.monomialTable().scale : std::vector<double>{})
        + ",\"multiplier\":" + jsonArray(multipliers)
        + "},\"eigenfunction_representation\":\"analytic-polynomial\","
        "\"coordinate_observables\":" + jsonStringArray(result.functions.coordinates().names) + ","
        "\"reconstruction_observables\":" + jsonStringArray(reconstructionNames) + ","
        "\"source_spectrum_archive\":\"" + escaped(given.path.generic_u8string()) + "\","
        "\"include_input_terms\":" + (includeInputTerms ? "true" : "false") + ","
        "\"coordinate_derivative_evidence\":\"" + (archiveDerivatives ? "analytic-push-forward/v1" : "none") + "\","
        "\"coordinate_gradient_backend\":\"" + (coordinates.hasAnalyticJacobian() ? "analytic" : "finite-difference") + "\","
        "\"analytic_gradient_available\":" + (coordinates.hasAnalyticJacobian() ? "true" : "false") + ",\"direct_eigenvalue_fits\":"
        + std::to_string(result.diagnostics.directFitCount)));
    sindyMeta.object()["sindy_input"] = json::Value::Object{{"kind", kindName(given.kind)}, {"fit", fitMode}};
    sindyMeta.object()["sindy_training"] = training.describe();
    if (!settings.at("derivative").isNull()) sindyMeta.object()["derivative"] = settings.at("derivative");
    if (!transferRecord.isNull()) sindyMeta.object()["readout_transfer"] = transferRecord;
    sindyMeta.object()["sindy_options"] = json::Value::Object{{"sparsification_policy", options.sparsification},
        {"directional_derivative", options.directionalDerivative}, {"rescale", json::parse(jsonArray(options.rescale))},
        {"dictionary", options.dictionary ? options.dictionary->describe() : json::Value("polynomial")}};
    if (!estimateRecord.empty()) sindyMeta.object()["eigenvalue_estimate"] = json::Value(estimateRecord);
    if (reference)
        sindyMeta.object()["agreement"] = json::Value::Object{{"reference", "eigenfunction_values (the eigenfunctions' sample values)"},
            {"tolerance", tolerance}, {"flagged_modes", flagged}, {"calibration", calibrationKinds},
            {"measure", "||c p_j - psi_j|| / ||psi_j|| at the eigenfunctions' samples"},
            {"reference_rows", double(anchorRows)}, {"dropped_input_maps", droppedMaps},
            {"readouts_of_the_reference", keptReadouts}};
    json::Value::Array perMode{"training_residual_maximum", "calibration_scale"};  // the residual RMS is the pairs' own
    if (reference) perMode.emplace_back("agreement_mismatch");
    sindyMeta.object()["object_properties"] = json::Value::Object{{"per_eigenfunction", perMode}};
    const auto published = publishKrom(root, source, *krom, "sindy-eigenfunctions", json::dump(sindyMeta),
                                       std::move(archive.arrays), fullSource.record.channels);
    if (!flagged.empty())
        std::fprintf(stderr, "SINDy: %zu eigenfunction(s) disagree with their reference values beyond %.3g "
                     "(agreement.flagged_modes)\n", flagged.size(), tolerance);
    return published;
}

}  // namespace dynsyslab::workflow::postprocess_detail
