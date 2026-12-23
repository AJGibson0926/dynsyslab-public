#include "KromTools.hpp"
#include "TimeSeriesSource.hpp"
#include <dynsyslab/core/EigenfunctionFit.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/EstimationPostprocess.hpp>
#include <dynsyslab/workflow/EchoHistoryKoopman.hpp>
#include <dynsyslab/workflow/HistoryPostprocess.hpp>
#include "HankelShorthand.hpp"
#include "MethodCatalog.hpp"
#include "CoordinateChangeKinds.hpp"
#include "PostprocessInternal.hpp"
#include "KromDatasetSupport.hpp"
#include "HankelAnalysis.hpp"
#include "ObservationSource.hpp"
#include "KromEvidence.hpp"
#include "FieldModelPostprocess.hpp"
#include "PulseControlPostprocess.hpp"
#include "GeometryPostprocess.hpp"
#include "ReceiverPostprocess.hpp"
#include "TrajectoryKernelsPostprocess.hpp"
#include "DelayDiagnosticsPostprocess.hpp"

#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/numerics/Svd.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchivedDriver.hpp>
#include <dynsyslab/core/ControlRegression.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/Spectral.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>
#include <dynsyslab/core/SINDy.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <optional>

#ifdef _WIN32
#include <windows.h>
#endif

namespace dynsyslab::workflow {
namespace postprocess_detail {

std::string jsonNumber(double value) { return json::dump(json::Value(value)); }

std::string jsonArray(const std::vector<double>& values) {
    std::ostringstream out; out << '[';
    for (std::size_t index = 0; index < values.size(); ++index) {
        if (index) out << ','; out << jsonNumber(values[index]);
    }
    out << ']'; return out.str();
}

std::string jsonStringArray(const std::vector<std::string>& values) {
    std::ostringstream out; out << '[';
    for (std::size_t index=0;index<values.size();++index) {
        if (index) out << ','; out << '"' << escaped(values[index]) << '"';
    }
    out << ']'; return out.str();
}

std::string requiredText(const json::Value& settings, const std::string& key, const std::string& stage) {
    const auto value = settings.at(key).string();
    if (value.empty()) throw std::invalid_argument(stage + " needs settings \"" + key + "\" (no default)");
    return value;
}

std::string systemIdentifier(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char item) {
        return static_cast<char>(std::tolower(item));
    });
    if (value.find("rayleigh") != std::string::npos || value == "rpe") return "rpe";
    if (value.find("duffing") != std::string::npos) return "duffing";
    if (value.find("marmottant") != std::string::npos) return "marmottant";
    if (value.find("reddy") != std::string::npos) return "reddy_szeri";
    for (const auto& descriptor : dynsyslab::core::systemCatalog())
        if (value == descriptor.identifier) return value;
    return {};
}

dynsyslab::core::SystemConfiguration systemConfiguration(const SourceData& source) {
    if (source.metadataJson.empty()) throw std::invalid_argument(
        "source archive lacks the system identity required by this operation");
    const auto metadata = json::parse(source.metadataJson);
    const auto& encoded=metadata.at("system_configuration");
    dynsyslab::core::SystemConfiguration configuration;
    configuration.identifier=systemIdentifier(encoded.at("identifier").string(metadata.at("system").string()));
    configuration.preset=encoded.at("preset").string(metadata.at("system_preset").string(metadata.at("preset").string()));
    const auto copyNumbers=[&](const json::Value& values) {
        for(const auto& item:values.object())
            if(std::holds_alternative<double>(item.second.storage()))configuration.parameters[item.first]=item.second.number();
    };
    copyNumbers(metadata.at("system_parameters").at("preset"));
    copyNumbers(metadata.at("system_parameters"));
    copyNumbers(metadata.at("resolved_system_parameters"));
    copyNumbers(encoded.at("parameters"));
    configuration.driver=dynsyslab::core::archivedDriver(metadata);
    configuration.equationsVersion=encoded.at("equations_version").string(metadata.at("equations_version").string());
    if(configuration.identifier.empty())throw std::invalid_argument("source system is not native");
    return configuration;
}

std::vector<double> exactVelocities(const SourceData& source, bool includeInputTerms) {
    auto system=dynsyslab::core::createSystem(systemConfiguration(source));
    if(system->descriptor().stateDimension!=source.dimension())
        throw std::invalid_argument("source state dimension differs from model");
    std::vector<double> result(source.values().size());
    if(!source.inputs().empty()&&source.inputDimension()!=1)
        throw std::invalid_argument("system-RHS training currently requires scalar control input");
    for(std::size_t sample=0;sample<source.samples();++sample) {
        const auto x=source.values().data()+sample*source.dimension();
        const auto f=result.data()+sample*source.dimension();
        if(!includeInputTerms)system->rhsWithInput(source.time()[sample],x,0.,f);
        else if(source.inputs().empty())system->rhs(source.time()[sample],x,f);
        else system->rhsWithInput(source.time()[sample],x,
            source.inputs()[std::min(sample,source.inputs().size()-1)],f);
    }
    return result;
}

namespace {
// Methods that read all sources together (MethodCatalog.hpp).
bool pooledMethod(const std::string& name) { return methods::pooled(name); }

// True for a fit's or an edit's eigenvalues: a krom or an archive of spectrum arrays, not a report that quotes some.
bool publishesSpectrum(const std::string& method, const std::filesystem::path& path) {
    if (!methods::publishesSpectrum(method) || path.empty() || path.extension() != ".npz") return false;
    const auto archive = dynsyslab::core::readNpz(path);
    return dynsyslab::core::isKrom(archive) || dynsyslab::core::hasSpectrumArrays(archive);
}
}  // namespace

}  // namespace postprocess_detail

std::vector<std::string> postprocessMethods() { return methods::names(); }

std::wstring PostprocessResult::summary() const {
    std::wostringstream out; out << L"Native post-processing completed\r\n\r\nStages: ";
    for (std::size_t index = 0; index < methods.size(); ++index) {
        if (index) out << L", "; out << dynsyslab::core::wide(methods[index]);
    }
    out << L"\r\n\r\nDerived archives:";
    for (const auto& path : archives) out << L"\r\n" << path.wstring();
    return out.str();
}

namespace {
// A step's objects, primary first, each with its data-object envelope.
void addStepObjects(PostprocessResult& result, const std::filesystem::path& primary, const std::string& method) {
    for (const auto& path : postprocess_detail::collectStepObjects(primary, method)) {
        result.archives.push_back(path);
        result.methods.push_back(method);
    }
}
}  // namespace

PostprocessResult executePostprocess(const json::Value& submitted,
    const std::filesystem::path& archiveRoot, const std::filesystem::path& progressPath,
    const dynsyslab::core::ExecutionContext* execution) {
    using namespace postprocess_detail;
    if (const auto pooled = pooledSourcesJob(submitted)) return executePostprocess(*pooled, archiveRoot, progressPath, execution);
    // Observables named in a Hankel method become an explicit coordinate change.
    const auto job = expandHankelCoordinateShorthand(submitted);
    if (execution) execution->report({"postprocess", "Loading source archives", 0.0, 0, 1});
    std::vector<std::filesystem::path> sources;
    for (const auto& value : job.at("sources").array())
        sources.emplace_back(dynsyslab::core::wide(value.string()));
    std::vector<const json::Value*> stages;
    for (const auto& stage : job.at("methods").array()) if (stage.at("enabled").boolean(true)) stages.push_back(&stage);
    if (sources.empty() && !job.at("system").isNull() && !stages.empty()) {   // a system's own library, without a record
        PostprocessResult result;
        for (const auto* stage : stages) {
            if (stage->at("name").string() == "controller_loops") {   // a control law on its plant, before any run
                methods::checkSettings("controller_loops", stage->at("settings"));
                auto settings = stage->at("settings");
                if (settings.at("system").isNull()) settings.object()["system"] = job.at("system");
                addStepObjects(result, runControllerLoops({}, settings, archiveRoot, job.at("label").string("native-postprocess") + " / controller_loops"), "controller_loops");
                continue;
            }
            if (stage->at("name").string() != "eigenfunction_expansion")
                throw std::invalid_argument("without sources only eigenfunction_expansion (\"library\") and controller_loops run on a named system");
            methods::checkSettings("eigenfunction_expansion", stage->at("settings"));
            const auto output = runSystemEigenfunctionExpansion(job.at("system"), stage->at("settings"), archiveRoot,
                                                                job.at("label").string("native-postprocess") + " / eigenfunction_expansion");
            addStepObjects(result, output, "eigenfunction_expansion");
        }
        return result;
    }
    if (sources.empty() && !stages.empty() && std::all_of(stages.begin(), stages.end(),
            [](const json::Value* stage) { return stage->at("name").string() == "loop_analysis"; })) {
        PostprocessResult result;   // loops that state their own plants: the job's settings are the record
        for (const auto* stage : stages) {
            methods::checkSettings("loop_analysis", stage->at("settings"));
            const auto output = runInlineLoopAnalysis(stage->at("settings"), archiveRoot,
                                                      job.at("label").string("native-postprocess") + " / loop_analysis");
            addStepObjects(result, output, "loop_analysis");
        }
        return result;
    }
    if (sources.empty() || stages.empty()) throw std::invalid_argument("post-processing needs sources and enabled stages");
    for (const auto* stage : stages) {  // before anything is computed or published
        const auto name = stage->at("name").string();
        if (!stage->at("extension").string().empty()) continue;
        if (!methods::supported(name)) throw std::invalid_argument("post-processing method is not native: " + name);
        methods::checkSettings(name, stage->at("settings"));
        if (!methods::readsArchiveCoordinates(name) && stage->at("settings").at("analysis_coordinates").string("integration") != "integration")
            throw std::invalid_argument(name + " reads its sources in integration coordinates; analysis_coordinates does not apply to it");
    }
    const auto pooledStageCount = static_cast<std::size_t>(std::count_if(
        stages.begin(), stages.end(), [](const json::Value* stage) {
            const auto name=stage->at("name").string();
            return pooledMethod(name);
        }));
    const std::size_t ordinaryStageCount = stages.size() - pooledStageCount;
    PostprocessResult result; const std::size_t planned =
        sources.size() * ordinaryStageCount + pooledStageCount;
    std::size_t complete = 0; atomicProgress(progressPath, 0.0, 0, planned, "Starting native post-processing");
    // What earlier stages left for each source.
    struct Preceding {
        std::filesystem::path hankel, spectrum, coordinates;
        std::filesystem::path hankelInput;  // the series the stored matrix was built from
    };
    std::vector<Preceding> precedingOf(sources.size());
    const auto runPooled = [&](const json::Value* stage) {  // one stage over all sources
        const auto name=stage->at("name").string();
        auto inputs = sources;
        if (stage->at("settings").at("use_previous_output").boolean(false))
            for (std::size_t k = 0; k < inputs.size(); ++k) {
                if (precedingOf[k].coordinates.empty())
                    throw std::invalid_argument(name + " use_previous_output needs a preceding coordinate_transform");
                inputs[k] = precedingOf[k].coordinates;
            }
        for (const auto& path : inputs) requireTrainingDataRole(name, path, stage->at("settings"));
        const std::string label = job.at("label").string("native-postprocess")
            + " / " + name;
        const StageScope scope(name, stage->at("settings"), inputs);
        const dynsyslab::numerics::SvdDriverScope svdScope(dynsyslab::numerics::svdDriverFromName(stage->at("settings").at("svd_driver").string()));
        const auto output = name=="history_basis"?runHistoryBasis(inputs,stage->at("settings"),archiveRoot,label):
            name=="history_control_regression"?runHistoryControlRegression(inputs,stage->at("settings"),archiveRoot,label):
            name=="input_map"?runInputMap(inputs,stage->at("settings"),archiveRoot,label):
            name=="bilinear_certificate"?runBilinearCertificate(inputs,stage->at("settings"),archiveRoot,label):
            name=="control_target"?runControlTarget(inputs,stage->at("settings"),archiveRoot,label):
            name=="derivative_benchmark"?runDerivativeBenchmark(inputs,stage->at("settings"),archiveRoot,label):
            name=="mode_selection"?runModeSelection(inputs,stage->at("settings"),archiveRoot,label):
            name=="krom_recenter"?runKromRecenter(inputs,stage->at("settings"),archiveRoot,label):
            name=="krom_readout"?runKromReadout(inputs,stage->at("settings"),archiveRoot,label):
            name=="reference_signal"?runReferenceSignal(inputs,stage->at("settings"),archiveRoot,label):
            name=="control_score"?runControlScore(inputs,stage->at("settings"),archiveRoot,label):
            name=="figure_dataset"?runFigureDataset(inputs,stage->at("settings"),archiveRoot,label):
            name=="bifurcation_points"?runBifurcationPoints(inputs,stage->at("settings"),archiveRoot,label):
            name=="observable_spectrum_comparison"?runObservableSpectrumComparison(inputs,stage->at("settings"),archiveRoot,label):
            name=="animation"?runAnimation(inputs,stage->at("settings"),archiveRoot,label):
            name=="io_delay_model"?runIoDelayModel(inputs,stage->at("settings"),archiveRoot,label):
            name=="ssm"?runSsm(inputs,stage->at("settings"),archiveRoot,label):
            name=="orbit_geometry"?runOrbitGeometry(inputs,stage->at("settings"),archiveRoot,label):
            name=="history_linearity"?runHistoryLinearity(inputs,stage->at("settings"),archiveRoot,label):
            name=="run_invariant"?runRunInvariant(inputs,stage->at("settings"),archiveRoot,label):
            name=="field_model"?runFieldModel(inputs,stage->at("settings"),archiveRoot,label):
            name=="pulse_response"?runPulseResponse(inputs,stage->at("settings"),archiveRoot,label):
            name=="tracking_prediction"?runTrackingPrediction(inputs,stage->at("settings"),archiveRoot,label):
            name=="controller_loops"?runControllerLoops(inputs,stage->at("settings"),archiveRoot,label):
            name=="controller_floquet"?runControllerFloquet(inputs,stage->at("settings"),archiveRoot,label):
            name=="control_map_audit"?runControlMapAudit(inputs,stage->at("settings"),archiveRoot,label):
            name=="band_projection"?runBandProjection(inputs,stage->at("settings"),archiveRoot,label):
            name=="packet_validation"?runPacketValidation(inputs,stage->at("settings"),archiveRoot,label):
            isKromToolMethod(name)?runKromTool(name,inputs,stage->at("settings"),archiveRoot,label):
            name=="history_koopman"||name=="echo_history_koopman"?runEchoHistoryKoopman(inputs, stage->at("settings"), archiveRoot, label):
            throw std::invalid_argument("pooled method has no runner: " + name);
        addStepObjects(result, output, name);
        if (publishesSpectrum(name, output)) for (auto& preceding : precedingOf) preceding.spectrum = output;
        ++complete;
        atomicProgress(progressPath, static_cast<double>(complete) / planned,
            complete, planned, "Completed "+name);
        if (execution) execution->report({"postprocess",
            "Completed "+name, static_cast<double>(complete) / planned,
            complete, planned});
    };
    // Stages run in the listed order: a stage over all sources once, the per-source stages between two of
    // them source by source.
    const auto runPerSource = [&](std::size_t index, std::size_t first, std::size_t last) {
      const auto& sourcePath = sources[index];
      std::optional<SourceData> loadedSource;
      auto& [precedingHankel, precedingSpectrum, precedingCoordinates, precedingHankelInput] = precedingOf[index];
      for (std::size_t position = first; position < last; ++position) {
        const auto* stage = stages[position];
        if (execution) execution->checkpoint();
        const std::string method = stage->at("name").string();
        const auto& originalSettings=stage->at("settings");
        std::optional<json::Value> inherited;
        if (originalSettings.at("use_previous_hankel").boolean()) {
            if (!methods::usesHankel(method))
                throw std::invalid_argument("use_previous_hankel requires a Hankel decomposition");
            if (precedingHankel.empty() || !originalSettings.at("hankel_archive").isNull())
                throw std::invalid_argument("select one preceding Hankel matrix for this trajectory");
            inherited=originalSettings;
            inherited->at("hankel_archive")=precedingHankel.generic_u8string();
        }
        const auto& requested=inherited?*inherited:originalSettings;
        const bool usesPrevious = requested.at("use_previous_output").boolean(false);
        if (usesPrevious && precedingCoordinates.empty())
            throw std::invalid_argument(method + " use_previous_output needs a preceding coordinate_transform");
        const auto inputPath = usesPrevious ? precedingCoordinates : sourcePath;
        {   // Eigenfunctions/spectra from unforced data only; B_psi regressions from forced data only.
            requireTrainingDataRole(method, inputPath, requested);
        }
        const std::string label = job.at("label").string("native-postprocess") + " / " + method;
        // Observables named in a pooled Hankel fit: the members' coordinate changes (HankelShorthand.hpp).
        const auto members = transformPooledMembers(requested, archiveRoot, label);
        for (const auto& object : members.objects) addStepObjects(result, object, "coordinate_transform");
        const auto& settings = members.settings;
        const StageScope scope(method, settings, {inputPath});
        const dynsyslab::numerics::SvdDriverScope svdScope(dynsyslab::numerics::svdDriverFromName(settings.at("svd_driver").string()));
        std::filesystem::path output;
        if (method == "linear_analysis" || method == "linear_systems" || method == "loop_analysis" || method == "controllability" || method == "observable_reconstruction" || method == "krom_extract" || method == "rigged_measure" || method == "dmdc" || method == "edmdc" || method=="history_projection" || method=="eigenfunction_expansion" || method=="eigenfunction_errors" || method=="domain_field" || method=="ftle"
            || method=="receiver_signals" || method=="state_readout" || method=="ring_errors"
            || method=="affine_dynamics" || method=="prehistory" || method=="clock_audit"
            || method=="delay_pairs" || method=="delay_consistency"
            || method=="klqe" || method=="observability" || method=="empirical_observability") {
            if(method=="history_projection")output=runHistoryProjection(inputPath,settings,archiveRoot,label);
            else if(method=="rigged_measure")output=runRiggedMeasure(inputPath,settings,archiveRoot,label);
            else if(method=="eigenfunction_expansion")output=runEigenfunctionExpansion(inputPath,settings,archiveRoot,label);
            else if(method=="domain_field")output=runDomainField(inputPath,settings,archiveRoot,label);
            else if(method=="ftle")output=runFtle(inputPath,settings,archiveRoot,label);
            else if(method=="receiver_signals")output=runReceiverSignals(inputPath,settings,archiveRoot,label);
            else if(method=="state_readout")output=runStateReadout(inputPath,settings,archiveRoot,label);
            else if(method=="ring_errors")output=runRingErrors(inputPath,settings,archiveRoot,label);
            else if(method=="affine_dynamics")output=runAffineDynamics(inputPath,settings,archiveRoot,label);
            else if(method=="prehistory")output=runPrehistory(inputPath,settings,archiveRoot,label);
            else if(method=="clock_audit")output=runClockAudit(inputPath,settings,archiveRoot,label);
            else if(method=="delay_pairs")output=runDelayPairs(inputPath,settings,archiveRoot,label);
            else if(method=="delay_consistency")output=runDelayConsistency(inputPath,settings,archiveRoot,label);
            else if(method=="eigenfunction_errors")output=runEigenfunctionErrors(inputPath,settings,archiveRoot,label);
            else if(method=="linear_analysis"||method=="controllability")output=runLinearAnalysis(inputPath,settings,archiveRoot,label);
            else if(method=="linear_systems")output=runLinearSystems(inputPath,settings,archiveRoot,label);
            else if(method=="loop_analysis")output=runLoopAnalysis(inputPath,settings,archiveRoot,label);
            else if(method=="empirical_observability")output=runEmpiricalObservability(inputPath,settings,archiveRoot,label);
            else if(method=="observable_reconstruction")output=runObservableReconstruction(inputPath,settings,archiveRoot,label);
            else if(method=="klqe"||method=="observability")output=runEstimationPostprocess(method,inputPath,settings,archiveRoot,label);
            else output = method != "krom_extract"
                ? runDmdControl(inputPath, settings, archiveRoot, label, method == "edmdc")
                : runKromExtraction(inputPath, settings, archiveRoot, label);
            addStepObjects(result, output, method); ++complete;
            if (publishesSpectrum(method, output)) precedingSpectrum = output;
            atomicProgress(progressPath, static_cast<double>(complete) / planned, complete, planned,
                           "Completed " + method);
            if (execution) execution->report({"postprocess", "Completed " + method,
                static_cast<double>(complete) / planned, complete, planned});
            continue;
        }
        if(method=="sindy_dynamics" || method=="coordinate_transform" || method=="dynamics_validation") {
            const auto input=method=="coordinate_transform"?loadCoordinateInput(inputPath,settings):loadSource(inputPath);
            output=method=="coordinate_transform"?runCoordinateTransform(input,settings,archiveRoot,label):
                method=="dynamics_validation"?runDynamicsValidation(input,settings,archiveRoot,label):
                runSindyDynamics(input,settings,archiveRoot,label);
            if(method=="coordinate_transform")precedingCoordinates=output;
            addStepObjects(result, output, method);++complete;
            atomicProgress(progressPath,double(complete)/planned,complete,planned,"Completed "+method);
            if(execution)execution->report({"postprocess","Completed "+method,double(complete)/planned,complete,planned});
            continue;
        }
        // A method may read the preceding coordinate change instead of the source.
        std::optional<SourceData> coordinateInput;
        if (usesPrevious) coordinateInput = loadSource(precedingCoordinates);
        else if (inherited && !precedingHankelInput.empty() && precedingHankelInput != sourcePath)
            coordinateInput = loadSource(precedingHankelInput);
        const bool readsCoordinates = coordinateInput.has_value();
        if (!readsCoordinates && !loadedSource) loadedSource = loadSource(sourcePath);
        // "analysis_coordinates": "archive" analyses the stored (dimensional) values instead.
        std::optional<SourceData> archiveSource;
        if (readsCoordinates && settings.at("analysis_coordinates").string("integration") != "integration")
            throw std::invalid_argument(method + " reads a preceding output here; analysis_coordinates is for a stored record");
        if (!readsCoordinates && settings.at("analysis_coordinates").string("integration") == "archive")
            archiveSource = loadSource(sourcePath, true);
        else if (settings.at("analysis_coordinates").string("integration") != "integration")
            throw std::invalid_argument("analysis_coordinates must be integration or archive");
        const auto& source = readsCoordinates ? *coordinateInput : archiveSource ? *archiveSource : *loadedSource;
        if (method=="hankel_matrix") {
            output=runHankelMatrix(source,settings,archiveRoot,label);
            precedingHankel=output;
            precedingHankelInput=inputPath;
        }
        else if(methods::spectralFit(method))
            output=runKoopmanSpectral(source,settings,archiveRoot,label,method);
        else if (method == "dmd") output = runDmd(source, settings, archiveRoot, label);
        else if (method == "hdmd" || method == "hankel_dmd") output = runHdmd(source, settings, archiveRoot, label);
        else if (method == "sindy") output = runSindy(source, settings, precedingSpectrum, archiveRoot, label);
        else if (method == "control_regression")
            output = runControlRegression(source, settings, archiveRoot, label);
        else if (method == "koopman_validation")
            output = runKromValidation(source, settings, archiveRoot, label);
        else if (method == "principal_eigenfunctions")
            output = runPrincipalEigenfunctions(source, settings, archiveRoot, label);
        else if (method == "boundary_eigenfunctions")
            output = runBoundaryEigenfunctions(
                source,settings,precedingSpectrum,archiveRoot,label);
        else if (method == "eigenvalue_optimization")
            output = runEigenvalueOptimization(
                source,settings,precedingSpectrum,archiveRoot,label);
        else if (method == "edmd" || method == "havok")
            output = runDecompositionPostprocess(method, source, settings, archiveRoot, label);
        else if (method == "hankel_pod" || method == "hankel_svd")
            output = runHankelSvd(method, source, settings, archiveRoot, label);
        else if (method == "svd" || method == "pca" || method == "pod"
                 || method == "bagged_pca" || method == "robust_pca")
            output = runPcaPostprocess(method, source, settings, archiveRoot, label);
        else {
            const std::string extension = stage->at("extension").string();
            if (extension.empty())
                throw std::runtime_error(method
                    + " has not yet been ported to the native post-processing core");
            output = runExtensionPostprocess(
                source, settings, archiveRoot, label, method, extension);
        }
        addStepObjects(result, output, method);
        // The eigenvalues a later sindy, boundary_eigenfunctions or eigenvalue_optimization takes when it
        // names none. Another sindy fit's are not passed on: two sindy stages are two fits of one spectrum.
        if (method != "sindy" && publishesSpectrum(method, output)) precedingSpectrum = output;
        ++complete;
        atomicProgress(progressPath, static_cast<double>(complete) / planned, complete, planned,
                       "Completed " + method);
        if (execution) execution->report({"postprocess", "Completed " + method,
            static_cast<double>(complete) / planned, complete, planned});
      }
    };
    for (std::size_t first = 0; first < stages.size();) {
        if (pooledMethod(stages[first]->at("name").string())) { runPooled(stages[first++]); continue; }
        std::size_t last = first;
        while (last < stages.size() && !pooledMethod(stages[last]->at("name").string())) ++last;
        for (std::size_t index = 0; index < sources.size(); ++index) runPerSource(index, first, last);
        first = last;
    }
    return result;
}

}  // namespace dynsyslab::workflow
