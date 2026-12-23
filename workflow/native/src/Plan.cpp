#include <dynsyslab/workflow/Plan.hpp>

#include <dynsyslab/core/Delay.hpp>
#include <dynsyslab/core/Lattice.hpp>
#include <dynsyslab/core/PDE.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/Campaign.hpp>
#include <dynsyslab/workflow/CurveCluster.hpp>
#include <dynsyslab/workflow/DelaySolve.hpp>
#include <dynsyslab/workflow/LatticeSolve.hpp>
#include <dynsyslab/workflow/KromControlSearch.hpp>
#include <dynsyslab/workflow/PDESolve.hpp>
#include <dynsyslab/workflow/Experiment.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/workflow/SystemResolution.hpp>

#include <dynsyslab/workflow/JobGroup.hpp>

#include "AnalyticJob.hpp"
#include "ReferenceLearningJob.hpp"
#include "ViewerFigureJob.hpp"
#include "RiemannSurfaceJob.hpp"
#include "WorkflowExtensions.hpp"
#include "TrainingPreflight.hpp"
#include "CampaignDesign.hpp"
#include "SweepDesign.hpp"
#include "PostprocessGeometry.hpp"
#include "MethodCatalog.hpp"
#include "PostprocessInternal.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
namespace {

std::size_t positiveInteger(const json::Value& value, std::size_t fallback,
                            const char* field) {
    const double number = value.number(static_cast<double>(fallback));
    if (number < 1.0 || number != std::floor(number))
        throw std::invalid_argument(std::string(field) + " must be a positive integer");
    return static_cast<std::size_t>(number);
}

dynsyslab::core::SystemConfiguration configuration(const json::Value& job) {
    const auto& source = job.at("system");
    dynsyslab::core::SystemConfiguration result;
    result.identifier = source.at("name").string();
    result.preset = source.at("preset").string();
    if (result.identifier.empty()) throw std::invalid_argument("solve requires system.name");
    for (const auto& parameter : source.at("parameters").object())
        result.parameters.emplace(parameter.first, parameter.second.number());
    return result;
}

struct PlannedSystem {
    dynsyslab::core::SystemDescriptor descriptor;
    dynsyslab::core::CoordinateScaling scaling;
};

PlannedSystem plannedSystem(const json::Value& job,
                            const dynsyslab::core::SystemConfiguration& requested) {
    (void)job;
    const auto resolved=resolveSystemDefinition(requested);
    return {resolved.descriptor,resolved.scaling};
}

void validateController(const json::Value& job) {
    static const std::set<std::string> supported{
        "none", "waveform", "random_pulse", "tabulated", "command_tape",
        "telegraph_multisine", "symmetric_pulse", "pulse_branches", "pid", "lqr", "sdre",
        "mpc", "klqr", "kpid", "kmpc", "io_delay_lqr",
    };
    const std::string kind = job.at("controller").at("kind").string("none");
    if(!job.at("controller").at("settings").at("estimator").isNull()&&kind!="klqr")
        throw std::invalid_argument("Online KLQE composition requires KLQR");
    if (!supported.count(kind))
        throw std::invalid_argument("unknown native controller kind: " + kind);
    if (kind == "io_delay_lqr") {
        const auto& controller = job.at("controller");
        if (controller.at("settings").at("model").string().empty()
            || controller.at("settings").at("final_time").isNull())
            throw std::invalid_argument("io_delay_lqr needs settings.model and settings.final_time");
        if (controller.at("target").at("space").string() != "observable"
            || controller.at("target").at("kind").string() != "from_state")
            throw std::invalid_argument("io_delay_lqr target must be an observable from_state target");
        if (job.at("solver").at("control_evaluation").string("sampled") != "sampled")
            throw std::invalid_argument("io_delay_lqr requires sampled control evaluation");
    }
    if (!job.at("controller").at("settings").at("applied_controller").isNull()
        && (kind != "klqr" || (job.at("controller").at("settings").at("feedback").string() != "estimate"
                               && job.at("controller").at("settings").at("estimator").isNull())))
        throw std::invalid_argument("applied_controller (shadow KLQR) requires KLQR with estimate feedback");
    const auto& estimator = job.at("estimator");
    if (estimator.isNull() && job.at("controller").at("settings").at("feedback").string() == "estimated_state")
        throw std::invalid_argument("estimated_state feedback needs an estimator");
    if (!estimator.isNull()) {
        const auto estimatorKind = estimator.at("kind").string("klqe");
        if (estimatorKind != "klqe" && estimatorKind != "lqe" && estimatorKind != "luenberger"
            && estimatorKind != "static_map")
            throw std::invalid_argument("unknown native estimator kind: " + estimatorKind);
        if (job.at("controller").at("settings").at("feedback").string() == "estimate" && kind != "klqr")
            throw std::invalid_argument("estimate feedback (KLQE -> controller) requires KLQR");
        if (job.at("controller").at("settings").at("feedback").string() == "estimated_state"
            && estimatorKind == "klqe" && estimator.at("output").string().empty())
            throw std::invalid_argument("estimated_state feedback needs an estimator output reconstruction (e.g. state)");
    }
}

bool supportedMethod(const json::Value& stage) {
    return methods::supported(stage.at("name").string()) || !stage.at("extension").string().empty();
}

json::Value solvePlan(const json::Value& job) {
    const auto requested = configuration(job);
    const auto system = plannedSystem(job, requested);
    const auto& time = job.at("time");
    // time.output_times (an arbitrary output clock) replaces the uniform output_step grid.
    const auto& outputTimes = time.at("output_times").array();
    const double start = time.at("start").number(outputTimes.empty() ? 0.0 : outputTimes.front().number());
    const double stop = time.at("stop").number(outputTimes.empty() ? 0.0 : outputTimes.back().number());
    const double step = outputTimes.size() > 1
        ? time.at("output_step").number((stop - start) / static_cast<double>(outputTimes.size() - 1))
        : time.at("output_step").number();
    if (!(start < stop) || !(step > 0.0))
        throw std::invalid_argument("solve time requires start < stop and positive output_step");
    const double intervals = outputTimes.size() > 1 ? static_cast<double>(outputTimes.size() - 1) : (stop - start) / step;
    if (outputTimes.empty() && std::abs(intervals - std::round(intervals))
        > 1e-9 * std::max(1.0, std::abs(intervals)))
        throw std::invalid_argument("solve interval must be an integer multiple of output_step");
    const std::string coordinates = time.at("coordinate_system").string("automatic");
    const bool dimensional = coordinates == "dimensional"
        && system.descriptor.preferredCoordinates == "dimensionless"
        && system.scaling.physicalTimeAvailable
        && system.scaling.physicalStatePerModelState.size() == system.descriptor.stateDimension;
    if (coordinates != "automatic" && !dimensional
        && coordinates != system.descriptor.preferredCoordinates)
        throw std::invalid_argument("requested coordinate system is unavailable for this model");
    detail::validateTrainingPreflightPlan(
        job, system.descriptor.stateDimension,
        system.descriptor.preferredCoordinates);
    const auto& initial = job.at("initial_conditions");
    const std::size_t trajectories = positiveInteger(initial.at("count"), 1,
        "initial_conditions.count");
    const std::size_t clusters = positiveInteger(initial.at("clusters"), 1,
        "initial_conditions.clusters");
    if (clusters > trajectories)
        throw std::invalid_argument("initial_conditions.clusters exceeds trajectory count");
    (void)clusterSizes(initial, trajectories);
    const std::string initialMode = initial.at("mode").string("default");
    static const std::set<std::string> continuousModes{
        "default", "explicit", "uniform", "normal", "sphere", "ellipsoid",
        "stratified", "grid", "target_tube", "concatenate", "continue_from", "archive_states", "file", "curve"};
    static const std::set<std::string> latticeModes{"default", "explicit", "uniform"};
    static const std::set<std::string> mapModes{"default", "explicit", "uniform", "random"};
    const auto& modes = system.descriptor.family == "lattice" ? latticeModes
        : system.descriptor.family == "map" ? mapModes : continuousModes;
    if (!modes.count(initialMode))
        throw std::invalid_argument("unknown initial-condition mode");
    validateController(job);
    if (system.descriptor.family != "ode"
        && job.at("controller").at("kind").string("none") != "none")
        throw std::invalid_argument("controllers currently require an ODE system");
    const std::size_t systems = campaignPointCount(job);
    const std::size_t samples = static_cast<std::size_t>(std::llround(intervals)) + 1;
    const std::size_t dimension = system.descriptor.stateDimension;
    const std::string controllerKind =
        job.at("controller").at("kind").string("none");
    const bool controlled = controllerKind != "none";
    const bool hasTarget = controlled && controllerKind != "waveform"
        && controllerKind != "random_pulse" && controllerKind != "tabulated"
        && controllerKind != "command_tape" && controllerKind != "telegraph_multisine"
        && controllerKind != "symmetric_pulse" && controllerKind != "pulse_branches";
    const std::size_t scalarsPerSample = 1 + dimension
        + (controlled ? 1 : 0) + (hasTarget ? dimension : 0);
    const double perSystemBytes = static_cast<double>(samples) * trajectories
        * scalarsPerSample * sizeof(double);

    json::Value::Object result;
    result["schema"] = "dynsyslab.workflow-plan/v1";
    result["status"] = "planned";
    result["kind"] = "solve";
    result["system"] = system.descriptor.identifier;
    result["system_family"] = system.descriptor.family;
    result["coordinate_system"] = dimensional ? std::string("dimensional") : system.descriptor.preferredCoordinates;
    result["model_time_units"] = system.scaling.modelTimeUnits;
    result["controller"] = controllerKind;
    result["has_control_target"] = hasTarget;
    result["training_preflight"] =
        job.at("preflight").at("enabled").boolean(false);
    result["campaign"] = systems > 1;
    result["system_count"] = static_cast<double>(systems);
    result["trajectory_count"] = static_cast<double>(systems * trajectories);
    result["cluster_count"] = static_cast<double>(systems * clusters);
    result["clusters_per_system"] = static_cast<double>(clusters);
    result["state_dimension"] = static_cast<double>(dimension);
    result["output_samples_per_trajectory"] = static_cast<double>(samples);
    result["estimated_peak_solution_bytes"] = perSystemBytes;
    result["estimated_total_solution_bytes"] = perSystemBytes * systems;
    if (systems > 1) {
        const std::size_t chunk = detail::campaignSystemsPerJob(job);
        result["systems_per_job"] = static_cast<double>(chunk);
        result["queue_tasks"] = static_cast<double>(chunk ? (systems + chunk - 1) / chunk : 1);
    }
    if (!time.at("retained_start").isNull()) result["retained_start"] = time.at("retained_start");
    result["archive_policy"] = "immutable native NPZ plus hierarchy manifest";
    if (detail::isSweepJob(job)) {
        // A sweep keeps only section samples: one small chunk archive per queue task.
        const auto settings = detail::sweepSettings(job);
        const double retained = time.at("retained_cycles").number(1.0);
        const double perCycle = time.at("samples_per_cycle").number(1.0);
        const double axes = static_cast<double>(job.at("campaign").at("axes").array().size());
        const double perPoint = retained * (static_cast<double>(dimension) + 3.0 + axes) * sizeof(double);
        const std::size_t chunk = std::max<std::size_t>(1, detail::campaignSystemsPerJob(job));
        result["sweep"] = detail::sweepDescription(job);
        result["estimated_peak_solution_bytes"] = (static_cast<double>(settings.cyclesPerBlock) * perCycle + 1.0)
            * static_cast<double>(dimension) * sizeof(double);
        result["estimated_total_solution_bytes"] = perPoint * static_cast<double>(systems);
        result["queue_tasks"] = static_cast<double>(detail::sweepChunkPlan(job, systems, chunk).size());
        result["archive_policy"] = "one immutable section-sample archive per chunk under sweeps/<id>/chunks";
    }
    return json::Value(std::move(result));
}

json::Value solveSetPlan(const json::Value& job) {
    const auto& batches = job.at("batches").array();
    if (batches.empty()) throw std::invalid_argument("solve_set requires at least one batch");
    std::size_t configuredSystems = 0, expandedSystems = 0, trajectories = 0, clusters = 0;
    double peakBytes = 0.0, totalBytes = 0.0;
    json::Value::Array plans;
    for (const auto& batch : batches) {
        const auto& systems = batch.at("systems").array();
        if (systems.empty()) throw std::invalid_argument("Every solve_set batch requires a system");
        for (const auto& child : systems) {
            if (child.at("kind").string() != "solve")
                throw std::invalid_argument("solve_set systems must contain solve jobs");
            const auto plan = solvePlan(child);
            ++configuredSystems;
            expandedSystems += static_cast<std::size_t>(plan.at("system_count").number());
            trajectories += static_cast<std::size_t>(plan.at("trajectory_count").number());
            clusters += static_cast<std::size_t>(plan.at("cluster_count").number());
            peakBytes = std::max(peakBytes, plan.at("estimated_peak_solution_bytes").number());
            totalBytes += plan.at("estimated_total_solution_bytes").number();
            plans.push_back(plan);
        }
    }
    json::Value::Object result;
    result["schema"] = "dynsyslab.workflow-plan/v1";
    result["status"] = "planned";
    result["kind"] = "solve_set";
    result["batch_count"] = static_cast<double>(batches.size());
    result["configured_system_count"] = static_cast<double>(configuredSystems);
    result["system_count"] = static_cast<double>(expandedSystems);
    result["trajectory_count"] = static_cast<double>(trajectories);
    result["cluster_count"] = static_cast<double>(clusters);
    result["estimated_peak_solution_bytes"] = peakBytes;
    result["estimated_total_solution_bytes"] = totalBytes;
    result["systems"] = json::Value(std::move(plans));
    result["archive_policy"] = "one hierarchy manifest per proposed batch";
    return json::Value(std::move(result));
}

json::Value postprocessPlan(const json::Value& job) {
    if (const auto pooledJob = postprocess_detail::pooledSourcesJob(job)) return postprocessPlan(*pooledJob);
    const auto& sources = job.at("sources").array();
    if (sources.empty() && !job.at("system").isNull()) {   // a system's own library (runSystemEigenfunctionExpansion)
        json::Value::Array methods;
        for (const auto& stage : job.at("methods").array()) {
            if (!stage.at("enabled").boolean(true)) continue;
            const auto name = stage.at("name").string();
            if (name != "controller_loops" && (name != "eigenfunction_expansion" || stage.at("settings").at("library").isNull()))
                throw std::invalid_argument("without sources only eigenfunction_expansion with \"library\" and controller_loops run on a named system");
            methods::checkSettings(name, stage.at("settings"));
            methods.emplace_back(name);
        }
        if (methods.empty()) throw std::invalid_argument("post-processing needs enabled stages");
        json::Value::Object result;
        result["schema"] = "dynsyslab.workflow-plan/v1"; result["status"] = "planned"; result["kind"] = "postprocess";
        result["source_count"] = 0.0; result["system"] = job.at("system");
        result["methods"] = json::Value(methods); result["stage_count"] = double(methods.size());
        result["execution_order"] = json::Value(methods); result["archive_policy"] = "immutable native derived archive";
        return json::Value(std::move(result));
    }
    bool inlineLoops = sources.empty() && !job.at("methods").array().empty();
    for (const auto& stage : job.at("methods").array())
        inlineLoops = inlineLoops && stage.at("name").string() == "loop_analysis";
    if (sources.empty() && !inlineLoops) throw std::invalid_argument("post-processing requires a source");
    json::Value::Array methods;
    bool matrixAvailable=false,coordinatesAvailable=false;
    for (const auto& stage : job.at("methods").array()) {
        if (!stage.at("enabled").boolean(true)) continue;
        if (!supportedMethod(stage))
            throw std::invalid_argument("post-processing method is not native: "
                                        + stage.at("name").string());
        const auto name=stage.at("name").string();
        const auto& opts=stage.at("settings");
        if (stage.at("extension").string().empty()) methods::checkSettings(name, opts);
        if (opts.at("use_previous_hankel").boolean()) {
            if (!matrixAvailable || !opts.at("hankel_archive").isNull() ||
                !methods::usesHankel(name))
                throw std::invalid_argument("use_previous_hankel needs a preceding matrix stage and one Hankel decomposition");
        }
        if (name=="hankel_matrix") matrixAvailable=true;
        if (opts.at("use_previous_output").boolean(false) && !coordinatesAvailable && stage.at("extension").string().empty())
            throw std::invalid_argument(name+" use_previous_output needs a preceding coordinate_transform");
        if (name=="coordinate_transform") coordinatesAvailable=true;
        methods.emplace_back(name);
    }
    if (methods.empty()) throw std::invalid_argument("post-processing requires an enabled method");
    json::Value::Object result;
    result["schema"] = "dynsyslab.workflow-plan/v1";
    result["status"] = "planned";
    result["kind"] = "postprocess";
    result["source_count"] = static_cast<double>(sources.size());
    result["methods"] = json::Value(methods);
    const auto pooled = static_cast<std::size_t>(std::count_if(
        methods.begin(), methods.end(), [](const json::Value& method) { return methods::pooled(method.string()); }));
    result["stage_count"] = static_cast<double>(
        sources.size() * (methods.size() - pooled) + pooled);
    result["execution_order"] = json::Value(methods);  // the listed order
    result["archive_policy"] = "immutable native derived archive";
    result["geometry"] = detail::postprocessGeometry(job);  // shapes and memory, nothing computed
    return json::Value(std::move(result));
}

}  // namespace

json::Value planJob(const json::Value& submitted) {
    validateJob(submitted);
    const auto job=detail::resolveJobDesign(submitted);  // campaign axes, profiles, cycle time
    const auto kind=job.at("kind").string();
    if(kind=="experiment"){  // its "extensions" (system libraries) serve every stage
        detail::loadExtensions(expandExperiment(job));
        return planExperiment(job);
    }
    if(kind=="job_group")return planJobGroup(job);
    if(kind=="viewer_figure")return detail::planViewerFigure(job);
    if(kind=="analytic")return detail::planAnalyticJob(job);
    if(kind=="riemann_surface")return detail::planRiemannSurface(job);
    if(kind=="sweep_labels")  // label sidecars of published sweep chunks (Sweep.hpp labelSweeps)
        return json::Value::Object{{"kind","sweep_labels"},{"sweep_labels",job.at("sweep_labels")}};
    detail::loadExtensions(job);
    if(kind=="krom_control_search")return planKromControlSearch(job);
    if(kind=="solve_set")return solveSetPlan(job);
    if (kind == "reference_learning") return detail::planReferenceLearning(job);
    return kind == "solve" ? solvePlan(job) : postprocessPlan(job);
}

}  // namespace dynsyslab::workflow
