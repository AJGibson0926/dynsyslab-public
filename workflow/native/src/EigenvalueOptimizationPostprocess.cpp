#include "PostprocessInternal.hpp"
#include "JobDefaults.hpp"
#include "SpectrumSource.hpp"
#include <dynsyslab/core/SpectrumArchive.hpp>

#include <dynsyslab/core/EigenvalueOptimization.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <optional>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace {

bool sameSystem(const dynsyslab::core::SystemConfiguration& left,
                const dynsyslab::core::SystemConfiguration& right){
    return left.identifier==right.identifier&&left.parameters==right.parameters;
}

std::vector<std::vector<std::size_t>> groups(const json::Value& settings,
                                             std::size_t modes,
                                             std::size_t outputs){
    auto result=modeGroupSetting(settings,modes,"eigenvalue_optimization");
    if(result.empty()&&outputs==1){result.emplace_back();
        for(std::size_t index=0;index<modes;++index)result[0].push_back(index);}
    if(result.size()!=outputs)throw std::invalid_argument(
        "eigenvalue optimization needs one mode group per observable output");
    return result;
}

// The logarithm branch of an optimized multiplier whose rate is nearest the seed's: the seed's rate, not the
// principal logarithm, says which alias it is.
int branchNear(std::complex<double> multiplier,const std::optional<std::complex<double>>& seed,double dt){
    return seed?static_cast<int>(std::lround((seed->imag()*dt-std::arg(multiplier))/(2.0*std::acos(-1.0)))):0;
}

}  // namespace

std::filesystem::path runEigenvalueOptimization(
    const SourceData& primary,const json::Value& settings,
    const std::filesystem::path& precedingSpectrum,
    const std::filesystem::path& root,const std::string& label){
    requireIntegrationStates(primary,"eigenvalue_optimization");
    const double dt=uniformDeltaTime(primary);
    const auto seed=givenSpectrum(settings,"initial_spectrum",precedingSpectrum,dt,"eigenvalue_optimization");
    const auto& seedPath=seed.path;
    // The seed's multipliers at the record's sample interval, whatever interval the seed was fitted at.
    const auto initial=seed.spectrum.discreteMultipliers(dt);

    std::vector<SourceData> sources{primary};
    for(const auto& path:settings.at("additional_sources").array())
        sources.push_back(loadSource(std::filesystem::u8path(path.string())));
    const auto configuration=systemConfiguration(primary);
    dynsyslab::core::KoopmanTrajectoryEnsemble ensemble;
    ensemble.time=primary.time();ensemble.samples=primary.samples();
    ensemble.trajectories=sources.size();ensemble.stateDimension=primary.dimension();
    json::Value::Array sourcePaths;
    for(const auto& source:sources){
        requireIntegrationStates(source,"eigenvalue_optimization");
        if(source.samples()!=ensemble.samples||source.dimension()!=ensemble.stateDimension
            ||source.time()!=ensemble.time
            ||!sameSystem(configuration,systemConfiguration(source)))
            throw std::invalid_argument(
                "optimization sources must share system and uniform sample grid");
        ensemble.states.insert(ensemble.states.end(),source.values().begin(),source.values().end());
        sourcePaths.emplace_back(source.path.generic_u8string());
    }
    auto system=dynsyslab::core::createSystem(configuration);
    const auto catalog=system->observableCatalog();
    const auto& observable=catalog.at(settings.at("observable").string("state_0"));
    const auto modeGroups=groups(settings,initial.size(),observable.outputDimension());
    dynsyslab::core::EigenvalueOptimizationOptions options;
    for(const auto& group:modeGroups){options.initialDiscreteGroups.emplace_back();
        for(const auto index:group)options.initialDiscreteGroups.back().push_back(initial[index]);}
    options.lowerBound=settings.at("lower_bound").number(jobDefault("eigenvalue-optimization-postprocess.lower_bound"));
    options.upperBound=settings.at("upper_bound").number(jobDefault("eigenvalue-optimization-postprocess.upper_bound"));
    options.maximumIterations=static_cast<std::size_t>(
        settings.at("max_iterations").number(jobDefault("eigenvalue-optimization-postprocess.max_iterations")));
    options.memory=static_cast<std::size_t>(settings.at("memory").number(jobDefault("eigenvalue-optimization-postprocess.memory")));
    options.tolerance=settings.at("tolerance").number(jobDefault("eigenvalue-optimization-postprocess.tolerance"));
    options.preserveConjugatePairs=settings.at("preserve_conjugates").boolean(true);
    const auto fit=dynsyslab::core::optimizeTrajectoryEigenvalues(
        ensemble,observable,options);

    std::vector<std::complex<double>> selectedInitial;
    std::vector<double> sourceModeIndices;std::vector<int> branches;
    std::vector<double> metrics,offsets{0.0};std::string messages;
    for(std::size_t output=0;output<modeGroups.size();++output){
        for(const auto index:modeGroups[output]){
            selectedInitial.push_back(initial[index]);
            sourceModeIndices.push_back(static_cast<double>(index));
            branches.push_back(branchNear(fit.discreteEigenvalues.at(branches.size()),
                seed.spectrum.continuousRate(index),dt));
        }
        offsets.push_back(static_cast<double>(selectedInitial.size()));
        const auto& diagnostic=fit.diagnostics[output];
        metrics.insert(metrics.end(),{diagnostic.normalizedSquaredResidual,
            diagnostic.relativeResidual,static_cast<double>(diagnostic.iterations),
            static_cast<double>(diagnostic.functionEvaluations),
            diagnostic.converged?1.0:0.0});
        if(!messages.empty())messages.push_back('\n');messages+=diagnostic.message;
    }
    dynsyslab::core::NpzRecord archive;
    archive.arrays["initial_discrete_eigenvalues"]=
        dynsyslab::core::NpyArray::fromComplex({selectedInitial.size()},selectedInitial);
    dynsyslab::core::writeSpectrumArrays(archive,
        dynsyslab::core::Spectrum::fromDiscreteMultipliers(fit.discreteEigenvalues,dt,branches));
    archive.arrays["optimization_metrics"]=dynsyslab::core::NpyArray::fromDoubles(
        {fit.diagnostics.size(),5},metrics);
    archive.arrays["mode_group_offsets"]=dynsyslab::core::NpyArray::fromDoubles(
        {offsets.size()},offsets);
    archive.arrays["source_mode_indices"]=dynsyslab::core::NpyArray::fromDoubles(
        {sourceModeIndices.size()},sourceModeIndices);
    archive.arrays["optimization_messages"]=dynsyslab::core::NpyArray::fromString(messages);
    json::Value::Array encodedGroups;
    for(const auto& group:modeGroups){json::Value::Array row;
        for(const auto index:group)row.emplace_back(static_cast<double>(index));
        encodedGroups.emplace_back(json::Value(std::move(row)));}
    archive.arrays["metadata_json"]=dynsyslab::core::NpyArray::fromString(metadata(
        primary,"trajectory-eigenvalue-optimization",label,
        "\"stage_kind\":\"eigenvalue-extraction\",\"eigenfunctions_constructed\":false,"
        "\"source_spectrum\":\""+escaped(seedPath.generic_u8string())+"\","
        "\"source_archives\":"+json::dump(json::Value(std::move(sourcePaths)))+","
        "\"observable\":\""+escaped(observable.descriptor().name)+"\","
        "\"trajectory_count\":"+std::to_string(ensemble.trajectories)+","
        "\"mode_groups\":"+json::dump(json::Value(std::move(encodedGroups)))+","
        "\"delta_t\":"+jsonNumber(dt)+",\"eigenvalue_domain\":\"discrete-time\","
        "\"seed_sample_interval\":"+jsonNumber(seed.spectrum.sampleInterval())+","
        "\"optimization_metric_columns\":[\"normalized_squared_residual\",\"relative_residual\",\"iterations\","
        "\"function_evaluations\",\"converged\"],"
        "\"generator_conversion\":\"lambda=(log(mu)+2 pi i branch)/delta_t\""));
    return publishObject(root, primary, dynsyslab::core::object_kind::report, "koopman-eigenvalue-optimization",std::move(archive));
}

}  // namespace dynsyslab::workflow::postprocess_detail
