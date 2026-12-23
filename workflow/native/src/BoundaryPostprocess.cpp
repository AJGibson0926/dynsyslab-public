#include "PostprocessInternal.hpp"
#include "JobDefaults.hpp"
#include "SpectrumSource.hpp"
#include "TimeSeriesSource.hpp"
#include "KromDatasetSupport.hpp"

#include <dynsyslab/core/BoundaryEigenfunctions.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/Text.hpp>

#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

bool sameSystem(const dynsyslab::core::SystemConfiguration& left,
                const dynsyslab::core::SystemConfiguration& right) {
    return left.identifier==right.identifier&&left.parameters==right.parameters;
}

// The given eigenvalues alone, in their own time domain, with their sample interval and logarithm branches.
dynsyslab::core::Spectrum eigenvaluesOf(const dynsyslab::core::Spectrum& given,double recordInterval) {
    using dynsyslab::core::Spectrum;
    if(given.domain()==dynsyslab::core::EigenvalueDomain::discreteTime)
        return Spectrum::fromStoredDiscrete(given.values(),given.sampleInterval(),given.logarithmBranches(),
            given.continuousRates());
    return Spectrum::fromContinuousRates(given.continuousRates(),
        given.sampleInterval()>0.0?given.sampleInterval():recordInterval);
}

}  // namespace

std::filesystem::path runBoundaryEigenfunctions(
    const SourceData& primary,const json::Value& settings,
    const std::filesystem::path& precedingSpectrum,
    const std::filesystem::path& root,const std::string& label) {
    requireIntegrationStates(primary,"boundary_eigenfunctions");
    // The continuous rates carry the boundary values along the record, whatever interval the spectrum was
    // sampled at.
    const double deltaTime=uniformDeltaTime(primary);
    const auto given=givenSpectrum(settings,"spectrum",precedingSpectrum,deltaTime,"boundary_eigenfunctions");
    const auto& spectrumPath=given.path;
    const auto& spectralMetadata=given.metadata;
    const auto eigenvalues=given.spectrum.continuousRates();

    std::vector<SourceData> sources;sources.push_back(primary);
    for(const auto& path:settings.at("additional_sources").array())
        sources.push_back(loadSource(std::filesystem::u8path(path.string())));
    const auto configuration=systemConfiguration(primary);
    dynsyslab::core::KoopmanTrajectoryEnsemble ensemble;
    ensemble.time=primary.time();ensemble.samples=primary.samples();
    ensemble.trajectories=sources.size();ensemble.stateDimension=primary.dimension();
    json::Value::Array sourcePaths;
    for(const auto& source:sources){
        requireIntegrationStates(source,"boundary_eigenfunctions");
        if(source.samples()!=ensemble.samples||source.dimension()!=ensemble.stateDimension
            ||source.time()!=ensemble.time
            ||!sameSystem(configuration,systemConfiguration(source)))
            throw std::invalid_argument(
                "boundary fitting sources must share system and uniform sample grid");
        ensemble.states.insert(ensemble.states.end(),source.values().begin(),source.values().end());
        sourcePaths.emplace_back(source.path.generic_u8string());
    }
    auto system=dynsyslab::core::createSystem(configuration);
    const std::string observableName=settings.at("observable").string("state_0");
    const auto observableCatalog=system->observableCatalog();
    const auto& observable=observableCatalog.at(observableName);
    dynsyslab::core::BoundaryEigenfunctionOptions options;
    options.modeGroups=modeGroupSetting(settings,eigenvalues.size(),"boundary_eigenfunctions");
    options.interpolationNeighbors=static_cast<std::size_t>(
        settings.at("interpolation_neighbors").number(jobDefault("boundary-postprocess.interpolation_neighbors")));
    options.gradientRelativeStep=settings.at("gradient_relative_step").number(jobDefault("boundary-postprocess.gradient_relative_step"));
    options.singularValueTolerance=settings.at("svd_tolerance").number(jobDefault("boundary-postprocess.svd_tolerance"));
    options.recurrenceTolerance=settings.at("recurrence_tolerance").number(options.recurrenceTolerance);
    auto fit=dynsyslab::core::fitBoundaryEigenfunctions(
        eigenvalues,deltaTime,ensemble,observable,options);
    // The values at the samples: times restart with each trajectory, rows count the records in origin order.
    dynsyslab::core::EigenfunctionSamples samples;
    samples.modes=fit.continuousEigenvalues.size();samples.values=fit.eigenfunctions.trainingValues;
    for(std::size_t trajectory=0;trajectory<ensemble.trajectories;++trajectory)
        for(std::size_t sample=0;sample<ensemble.samples;++sample){
            samples.sampleIndices.push_back(samples.time.size());samples.time.push_back(ensemble.time[sample]);}
    dynsyslab::core::DataOrigin origin{"boundary_eigenfunctions",settings,{}};
    for(const auto& source:sources)origin.inputs.push_back(dataReference(source.path,"time_series"));
    origin.inputs.push_back(dataReference(spectrumPath,"spectrum"));
    dynsyslab::core::KoopmanModel model(eigenvaluesOf(given.spectrum,deltaTime),std::move(samples),std::move(origin),
        {std::make_shared<const dynsyslab::core::FunctionInterpolation>(std::move(fit.eigenfunctions))});
    model.bindSystem(configuration);
    for(const auto& source:sources)model.addDatasetReference({
        std::filesystem::absolute(source.path).lexically_normal().generic_u8string(),
        "training",datasetDynamics(source),{}});
    model.setReconstruction(observable.descriptor().name,
        std::move(fit.observableReconstruction));

    // psi obeys psi(x_k) = exp(lambda k dt) psi(x_0) at its samples by construction, so a one-step residual there
    // would be rounding error whatever the fit; the evidence is the fit of the observable below.
    std::map<std::string,dynsyslab::core::NpyArray> extra;
    extra["fit_relative_residual_by_output"]=
        dynsyslab::core::NpyArray::fromDoubles(
            {fit.relativeResidualByOutput.size()},fit.relativeResidualByOutput);
    const std::string details="\"source_spectrum\":\""
        +escaped(spectrumPath.generic_u8string())+"\",\"source_archives\":"
        +json::dump(json::Value(std::move(sourcePaths)))
        +",\"observable\":\""+escaped(observable.descriptor().name)
        +"\",\"trajectory_count\":"+std::to_string(ensemble.trajectories)
        +",\"delta_t\":"+jsonNumber(deltaTime)
        +",\"recurrent_initial_states\":"+std::to_string(fit.recurrences)
        +",\"recurrence_mismatch\":"+jsonNumber(fit.recurrenceMismatch)
        +",\"eigenvalue_algorithm\":\""
        +escaped(spectralMetadata.at("method").string("provided"))
        +"\",\"eigenfunction_representation\":\"scattered-interpolation\""
        +",\"gradient_backend\":\"finite-difference\"";
    return publishKrom(root,primary,model,"boundary-eigenfunctions",
        metadata(primary,"fitted-boundary-eigenfunctions",label,details),std::move(extra));
}

}  // namespace dynsyslab::workflow::postprocess_detail
