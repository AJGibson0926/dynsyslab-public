#include <dynsyslab/workflow/EchoHistoryKoopman.hpp>

#include "PostprocessInternal.hpp"
#include "ObservationSource.hpp"
#include "KromDatasetSupport.hpp"
#include "TimeSeriesSource.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/HistoryKoopman.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/HistoryObservationArchive.hpp>
#include <dynsyslab/core/KoopmanValidation.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::workflow {
namespace {

using postprocess_detail::SourceData;

struct ObservationRun {
    SourceData source;
    std::vector<double> time;
    std::vector<double> observation;
};

std::size_t positiveInteger(const json::Value& settings, const char* name,
                            std::size_t fallback) {
    const double value = settings.at(name).number(static_cast<double>(fallback));
    if (!(value >= 1.0) || !std::isfinite(value) || std::floor(value) != value)
        throw std::invalid_argument(std::string(name) + " must be a positive integer");
    return static_cast<std::size_t>(value);
}

void requireUnforced(const SourceData& source, bool training) {
    if (source.metadataJson.empty())
        throw std::invalid_argument("echo-history data require provenance metadata");
    if (postprocess_detail::datasetDynamics(source) != "unforced")  // as every other history stage decides it
        throw std::invalid_argument(
            "echo-history representation data must be unforced and uncontrolled");
    // A record archived for validation or testing is never trained on.
    const auto role = json::parse(source.metadataJson).at("data_role").string();
    if (training && (role.find("validation") != std::string::npos || role.find("test") != std::string::npos))
        throw std::invalid_argument(
            "echo-history training source " + source.path.filename().u8string() + " is archived as data_role=" + role);
}

ObservationRun loadObservation(const std::filesystem::path& path,
                               const json::Value& settings,
                               bool training) {
    auto source = postprocess_detail::loadObservationSource(path,
        settings.at("observation_array").string("echo"),
        settings.at("observable").string());  // a catalog observable, needed only without a recorded array
    requireUnforced(source, training);
    if(source.dimension()!=1)throw std::invalid_argument("Echo-history observations must be scalar");
    auto time=source.time(),observation=source.values();
    return {std::move(source),std::move(time),std::move(observation)};
}

std::vector<double> decimate(const std::vector<double>& values,
                             std::size_t stride) {
    std::vector<double> result;
    result.reserve((values.size() + stride - 1) / stride);
    for (std::size_t index = 0; index < values.size(); index += stride)
        result.push_back(values[index]);
    return result;
}

struct CoordinateRun {
    std::vector<double> time;
    std::vector<double> values;
};

CoordinateRun fittedSuffix(const ObservationRun& run,
                           const dynsyslab::core::HistoryProjection& projection,
                           std::size_t decimation,
                           std::size_t delays,
                           std::size_t retainedRank,
                           double start,
                           double end) {
    const auto sampledTime = decimate(run.time, decimation);
    if (sampledTime.size() != projection.windows + delays - 1)
        throw std::runtime_error("history coordinate time alignment changed");
    CoordinateRun result;
    for (std::size_t window = 0; window < projection.windows; ++window) {
        const double time = sampledTime[window + delays - 1];
        if (time < start || time > end) continue;
        result.time.push_back(time);
        const auto begin = projection.coordinates.begin()
            + static_cast<std::ptrdiff_t>(window * projection.rank);
        result.values.insert(result.values.end(), begin,
            begin + static_cast<std::ptrdiff_t>(retainedRank));
    }
    if (result.time.size() < 3)
        throw std::invalid_argument("echo-history fit interval contains too few samples");
    return result;
}


std::vector<double> validationRow(
    const dynsyslab::core::EigenfunctionValidationResult& result) {
    const auto& statistics = result.modes.at(0).oneStep;
    return {statistics.absoluteRms, statistics.maximumAbsolute,
        statistics.relativeL2, statistics.medianPointwiseRelative,
        statistics.p95PointwiseRelative};
}

json::Value::Array pathsJson(const std::vector<std::filesystem::path>& paths) {
    json::Value::Array result;
    for (const auto& path : paths) result.emplace_back(path.generic_u8string());
    return result;
}

}  // namespace

std::filesystem::path runEchoHistoryKoopman(
    const std::vector<std::filesystem::path>& trainingSources,
    const json::Value& settings,
    const std::filesystem::path& archiveRoot,
    const std::string& label) {
    if (trainingSources.empty())
        throw std::invalid_argument("echo-history Koopman fitting needs training sources");
    const std::size_t decimation = positiveInteger(settings, "decimation", 1);
    const std::size_t delays = positiveInteger(settings, "delays", 100);
    const std::size_t hankelRank = positiveInteger(settings, "hankel_rank", 4);
    const std::size_t retainedRank = positiveInteger(settings, "coordinate_rank", 2);
    if (retainedRank > hankelRank)
        throw std::invalid_argument("coordinate_rank cannot exceed hankel_rank");
    const double fitStart = settings.at("fit_start").number(
        -std::numeric_limits<double>::infinity());
    const double fitEnd = settings.at("fit_end").number(
        std::numeric_limits<double>::infinity());
    if (!(fitEnd > fitStart))
        throw std::invalid_argument("echo-history fit_end must exceed fit_start");

    std::vector<ObservationRun> training;
    std::vector<std::vector<double>> sampledObservations;
    for (const auto& path : trainingSources) {
        training.push_back(loadObservation(path, settings, true));
        sampledObservations.push_back(decimate(training.back().observation, decimation));
    }
    const double sourceStep = postprocess_detail::uniformDeltaTime(training.front().source);
    for (const auto& run : training)
    {
        postprocess_detail::requireSameObservationSystem(training.front().source,run.source);
        if (std::abs(postprocess_detail::uniformDeltaTime(run.source) - sourceStep)
            > 1.0e-12 * std::max(1.0, std::abs(sourceStep)))
            throw std::invalid_argument(
                "all echo-history trajectories must share one output step");
    }

    dynsyslab::core::PooledHankelOptions hankelOptions;
    hankelOptions.delays = delays;
    hankelOptions.rank = hankelRank;
    hankelOptions.oversampling = positiveInteger(settings, "hankel_oversampling", 4);
    hankelOptions.subspaceIterations = positiveInteger(
        settings, "hankel_subspace_iterations", 8);
    hankelOptions.seed = positiveInteger(settings, "seed", 20261002);
    const auto basis = dynsyslab::core::fitPooledHankelBasis(
        sampledObservations, hankelOptions);
    std::vector<std::size_t> retained;for(std::size_t j=0;j<retainedRank;++j)retained.push_back(j);
    const dynsyslab::core::FrozenHistoryTransform transform(basis,sourceStep*double(decimation),retained,
        settings.at("observable").string(settings.at("observation_array").string("echo")),settings.at("time_units").string("model-time"),
        settings.at("observation_units").string("unspecified"));

    std::vector<CoordinateRun> fitRuns;
    std::vector<std::vector<double>> fitValues;
    for (std::size_t index = 0; index < training.size(); ++index) {
        const auto projection = dynsyslab::core::projectHistory(
            sampledObservations[index], basis);
        fitRuns.push_back(fittedSuffix(training[index], projection,
            decimation, delays, retainedRank, fitStart, fitEnd));
        fitValues.push_back(fitRuns.back().values);
    }
    dynsyslab::core::PooledPolynomialEDMDOptions edmdOptions;
    edmdOptions.degree = positiveInteger(settings, "polynomial_degree", 5);
    edmdOptions.pairStride = positiveInteger(settings, "pair_stride", 1);
    edmdOptions.sampleTime = sourceStep * static_cast<double>(decimation);
    edmdOptions.relativeRidge = settings.at("relative_ridge").number(1.0e-10);
    const auto edmd = dynsyslab::core::fitPooledPolynomialEDMD(
        fitValues, retainedRank, edmdOptions);
    // history_koopman searches every oscillating mode (with include_real_modes, real eigenvalues too) unless its
    // settings give a box; echo_history_koopman keeps the box of the echo-bubble study it was written for (Im lambda
    // in [4, 7]).
    dynsyslab::core::EDMDModeSearchOptions search;
    if (postprocess_detail::currentStageMethod() == "echo_history_koopman") {
        search.minimumDiscreteMagnitude = 0.90; search.maximumDiscreteMagnitude = 1.005;
        search.minimumContinuousReal = -1.0; search.maximumContinuousReal = 0.1;
        search.minimumContinuousImaginary = 4.0; search.maximumContinuousImaginary = 7.0;
    }
    search.realModes = settings.at("include_real_modes").boolean(false);
    const auto bound = [&](const char* key, double& value) { value = settings.at(key).number(value); };
    bound("minimum_discrete_magnitude", search.minimumDiscreteMagnitude);
    bound("maximum_discrete_magnitude", search.maximumDiscreteMagnitude);
    bound("minimum_continuous_real", search.minimumContinuousReal);
    bound("maximum_continuous_real", search.maximumContinuousReal);
    bound("minimum_continuous_imaginary", search.minimumContinuousImaginary);
    bound("maximum_continuous_imaginary", search.maximumContinuousImaginary);
    const auto candidates = dynsyslab::core::selectPolynomialEDMDModes(
        edmd, fitValues, search);
    if (candidates.empty())
        throw std::runtime_error("no admissible history Koopman mode was found among "
            + std::to_string(edmd.discreteEigenvalues.size()) + " eigenvalues; widen the minimum_/maximum_ settings, or set include_real_modes for a non-oscillating one");
    const auto eigenfunction = dynsyslab::core::selectedPolynomialEigenfunction(
        edmd, candidates.front());
    const auto& bank=eigenfunction;
    auto coordinateContract=bank.functions.coordinates();coordinateContract.physicalStateDimension.reset();
    coordinateContract.providerIdentity=transform.identity();
    // Preserve the same coefficients/rates, while retaining their discrete origin.
    const auto functions=bank.functions.withCoordinates(coordinateContract);
    auto spectrum=dynsyslab::core::Spectrum::fromStoredRates({candidates.front().continuousEigenvalue},edmd.pairTime,
            dynsyslab::core::EigenvalueDomain::discreteTime);
    spectrum.adoptEvidence(eigenfunction.spectrum);  // the pair's residual (one-step-successor-mean)
    dynsyslab::core::EigenfunctionFitDiagnostics diagnostics;
    diagnostics.algorithm="pooled-polynomial-edmd";diagnostics.sampleCount=eigenfunction.diagnostics.sampleCount;
    const auto physical=postprocess_detail::observationSystem(training.front().source);
    auto model=physical?dynsyslab::core::KoopmanModel(functions,spectrum,*physical,diagnostics):
        dynsyslab::core::KoopmanModel(functions,spectrum,positiveInteger(settings,"input_dimension",1),diagnostics);

    dynsyslab::core::DataOrigin origin{postprocess_detail::currentStageMethod(), settings, {}};
    if (origin.method.empty()) origin.method = "history_koopman";
    for (const auto& path : trainingSources) origin.inputs.push_back(postprocess_detail::dataReference(path, "time_series"));
    model.setOrigin(std::move(origin));

    std::vector<double> trainingCoordinates, trainingTime, offsets;
    std::vector<double> trainingValidation;
    for (const auto& run : fitRuns) {
        offsets.push_back(static_cast<double>(trainingTime.size()));
        trainingCoordinates.insert(trainingCoordinates.end(),
            run.values.begin(), run.values.end());
        trainingTime.insert(trainingTime.end(), run.time.begin(), run.time.end());
        const auto validation = dynsyslab::core::validateKoopmanSemigroup(
            model, run.time, run.values, run.time.size(), retainedRank,
            {0.01, 0.1, 0.5, 1.0, 2.0, 4.0});
        const auto row = validationRow(validation);
        trainingValidation.insert(trainingValidation.end(), row.begin(), row.end());
    }

    std::vector<std::filesystem::path> validationPaths;
    std::vector<double> heldoutValidation;
    for (const auto& value : settings.at("validation_sources").array()) {
        const auto path = std::filesystem::u8path(value.string());
        validationPaths.push_back(path);
        const auto run = loadObservation(path, settings, false);
        postprocess_detail::requireSameObservationSystem(training.front().source,run.source);
        if (std::abs(postprocess_detail::uniformDeltaTime(run.source) - sourceStep)
            > 1.0e-12 * std::max(1.0, std::abs(sourceStep)))
            throw std::invalid_argument("held-out echo history uses a different output step");
        const auto observation = decimate(run.observation, decimation);
        const auto projection = dynsyslab::core::projectHistory(observation, basis);
        const auto coordinates = fittedSuffix(run, projection, decimation,
            delays, retainedRank, fitStart, fitEnd);
        const auto validation = dynsyslab::core::validateKoopmanSemigroup(
            model, coordinates.time, coordinates.values, coordinates.time.size(),
            retainedRank, {0.01, 0.1, 0.5, 1.0, 2.0, 4.0});
        const auto row = validationRow(validation);
        heldoutValidation.insert(heldoutValidation.end(), row.begin(), row.end());
    }

    dynsyslab::core::NpzRecord archive;
    archive.arrays["history_decimation"] = dynsyslab::core::NpyArray::fromDoubles(
        {1}, {static_cast<double>(decimation)});
    archive.arrays["history_sample_time"] = dynsyslab::core::NpyArray::fromDoubles(
        {1}, {edmdOptions.sampleTime});
    archive.arrays["edmd_operator"] = dynsyslab::core::NpyArray::fromDoubles(
        {edmd.basis.featureCount(), edmd.basis.featureCount()},
        edmd.operatorMatrix);
    archive.arrays["edmd_feature_scale"] = dynsyslab::core::NpyArray::fromDoubles(
        {edmd.basis.featureCount()}, edmd.featureScale);
    // Every candidate of the search, best first: its eigenvalue and scores.
    std::vector<std::complex<double>> candidateEigenvalues;
    std::vector<double> candidateResiduals, candidatePhase;
    for (const auto& candidate : candidates) {
        candidateEigenvalues.push_back(candidate.discreteEigenvalue);
        candidateResiduals.push_back(candidate.meanPairResidual);
        candidatePhase.push_back(candidate.minimumPhaseRSquared);
    }
    archive.arrays["candidate_discrete_eigenvalues"] =
        dynsyslab::core::NpyArray::fromComplex({candidates.size()}, candidateEigenvalues);
    archive.arrays["candidate_mean_pair_residual"] =
        dynsyslab::core::NpyArray::fromDoubles({candidates.size()}, candidateResiduals);
    archive.arrays["candidate_minimum_phase_r_squared"] =
        dynsyslab::core::NpyArray::fromDoubles({candidates.size()}, candidatePhase);
    archive.arrays["training_states"] = dynsyslab::core::NpyArray::fromDoubles(
        {trainingTime.size(), retainedRank}, trainingCoordinates);
    archive.arrays["training_time"] = dynsyslab::core::NpyArray::fromDoubles(
        {trainingTime.size()}, trainingTime);
    archive.arrays["training_trajectory_offsets"] =
        dynsyslab::core::NpyArray::fromDoubles({offsets.size()}, offsets);
    archive.arrays["training_validation_metrics"] =
        dynsyslab::core::NpyArray::fromDoubles({fitRuns.size(), 5}, trainingValidation);
    if (!heldoutValidation.empty())
        archive.arrays["heldout_validation_metrics"] =
            dynsyslab::core::NpyArray::fromDoubles({validationPaths.size(), 5},
                heldoutValidation);

    auto metadata = json::parse(postprocess_detail::metadata(
        training.front().source, "echo-history-koopman", label,
        "\"eigenvalue_domain\":\"discrete-time\"" )).object();
    metadata["coordinate_provider"] = "causal-history";
    metadata["eigenfunction_representation"] = "analytic-polynomial";
    metadata["delta_t"] = edmd.pairTime;
    metadata["sample_time"] = edmd.pairTime;
    metadata["training_archives"] = pathsJson(trainingSources);
    metadata["validation_archives"] = pathsJson(validationPaths);
    std::vector<dynsyslab::core::KoopmanDatasetReference> datasetRefs;
    for(const auto& path:trainingSources) dynsyslab::core::mergeKoopmanDatasetReference(datasetRefs,
        {std::filesystem::absolute(path).lexically_normal().generic_u8string(),"training","unforced",{}});
    for(const auto& path:validationPaths) dynsyslab::core::mergeKoopmanDatasetReference(datasetRefs,
        {std::filesystem::absolute(path).lexically_normal().generic_u8string(),"validation","unforced",{}});
    metadata["dataset_references"]=dynsyslab::core::koopmanDatasetReferencesJson(datasetRefs);
    metadata["data_role"] = "reduced_order_model";
    metadata["history_observation"] = settings.at("observable").string();
    metadata["history_delays"] = static_cast<double>(delays);
    metadata["history_decimation"] = static_cast<double>(decimation);
    metadata["history_coordinate_rank"] = static_cast<double>(retainedRank);
    metadata["fit_start"] = std::isfinite(fitStart)?json::Value(fitStart):json::Value{};
    metadata["fit_end"] = std::isfinite(fitEnd)?json::Value(fitEnd):json::Value{};
    metadata["polynomial_degree"] = static_cast<double>(edmdOptions.degree);
    metadata["pair_stride"] = static_cast<double>(edmdOptions.pairStride);
    metadata["native_history_pipeline"] = true;
    metadata["selected_mean_pair_residual"]=candidates.front().meanPairResidual;
    metadata["selected_minimum_phase_r_squared"]=std::isfinite(candidates.front().minimumPhaseRSquared)
        ?json::Value(candidates.front().minimumPhaseRSquared):json::Value{};
    dynsyslab::core::writeFrozenHistoryTransform(archive,transform);
    return postprocess_detail::publishKrom(archiveRoot, training.front().source, model, "echo-history-koopman",
        json::dump(metadata), std::move(archive.arrays));
}

}  // namespace dynsyslab::workflow
