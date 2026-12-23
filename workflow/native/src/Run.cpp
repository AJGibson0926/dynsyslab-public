#include <dynsyslab/workflow/Run.hpp>

#include "ReferenceLearningJob.hpp"

#include <dynsyslab/workflow/Campaign.hpp>
#include <dynsyslab/workflow/KromControlSearch.hpp>
#include <dynsyslab/workflow/Experiment.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <dynsyslab/core/ArchiveIndex.hpp>
#include <dynsyslab/core/BuildInfo.hpp>
#include <dynsyslab/workflow/JobGroup.hpp>

#include "AnalyticJob.hpp"
#include "CampaignDesign.hpp"
#include "PostprocessGeometry.hpp"
#include "SolveDispatch.hpp"
#include "SolveSet.hpp"
#include "ViewerFigureJob.hpp"
#include "RiemannSurfaceJob.hpp"

#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow {
namespace {

RunResult indexed(RunResult result, const std::filesystem::path& archiveRoot) {
    auto paths = result.archives;
    if (!result.manifest.empty()) paths.push_back(result.manifest);
    // Index maintenance is part of archive publication. A later explicit
    // reconcile can repair the summary if an external writer was interrupted.
    (void)dynsyslab::core::indexArchiveFiles(archiveRoot, paths);
    return result;
}

}  // namespace

void validateJob(const json::Value& job) {
    if (job.at("schema").string() != "dynsyslab.compute-job/v1")
        throw std::invalid_argument("job must use dynsyslab.compute-job/v1");
    const std::string kind = job.at("kind").string();
    if (kind == "pipeline")  // renamed in 0.9.1: the pipeline is the suite; a staged study is an experiment
        throw std::invalid_argument("job kind \"pipeline\" is now \"experiment\"; rename the kind in the job file");
    if (kind != "solve" && kind != "solve_set" && kind != "postprocess"
        && kind != "krom_control_search" && kind != "experiment"
        && kind != "job_group" && kind != "viewer_figure" && kind != "riemann_surface" && kind != "sweep_labels"
        && kind != "analytic" && kind != "reference_learning")
        throw std::invalid_argument(
            "job kind must be solve, solve_set, postprocess, krom_control_search, experiment, job_group, viewer_figure, riemann_surface, sweep_labels, analytic, or reference_learning");
}

RunResult executeJob(const json::Value& submitted,
                     const std::filesystem::path& requestedArchiveRoot,
                     const std::filesystem::path& progressPath,
                     const dynsyslab::core::ExecutionContext* execution) {
    if (submitted.at("kind").string() == "sweep_labels") {  // label sidecars of sweep chunks (Sweep.hpp)
        std::vector<std::string> sweeps, runs;
        for (const auto& sweep : submitted.at("sweep_labels").at("sweeps").array()) sweeps.push_back(sweep.string());
        for (const auto& run : submitted.at("sweep_labels").at("runs").array()) runs.push_back(run.string());
        const auto threads = submitted.at("sweep_labels").at("threads").number(1.0);
        const auto summary = labelSweeps(requestedArchiveRoot, sweeps, runs, threads >= 1 ? static_cast<std::size_t>(threads) : 1);
        const auto text = json::dump(summary);
        return {"sweep_labels", std::wstring(text.begin(), text.end()), {}, {}};
    }
    const auto job=detail::resolveJobDesign(submitted);  // campaign axes, profiles, cycle time
    // Resolve once for writers and indexers: relative published paths must not
    // be interpreted a second time beneath the archive root.
    const auto archiveRoot=std::filesystem::absolute(requestedArchiveRoot).lexically_normal();
    if(job.at("kind").string()=="experiment")  // stages index their own outputs
        return executeExperiment(job,archiveRoot,progressPath,execution);
    if(job.at("kind").string()=="job_group")  // its leaf jobs index and record themselves
        return executeJobGroup(job,archiveRoot,progressPath,execution);
    (void)planJob(job);
    // Every archive this job publishes records the resolved job and the build that ran it.
    json::Value::Object runProvenance{{"schema",json::Value("dynsyslab.run-provenance/v1")},
        {"build",json::parse(dynsyslab::core::buildIdentityJson())},{"resolved_job",job}};
    // A remote worker's record of the computing host (REMOTE_WORKERS.md) is kept.
    if(const auto& outer=dynsyslab::core::activeRunProvenance(); outer.find("\"computed_by\"")!=std::string::npos)
        runProvenance["computed_by"]=json::parse(outer).at("computed_by");
    const dynsyslab::core::ScopedRunProvenance provenance(json::dump(json::Value(std::move(runProvenance))));
    if (job.at("kind").string() == "reference_learning")  // repeated controlled solves (ReferenceLearningJob.hpp)
        return indexed(detail::executeReferenceLearning(job, archiveRoot, progressPath, execution), archiveRoot);
    if(job.at("kind").string()=="viewer_figure")
        return detail::executeViewerFigure(job,archiveRoot);
    if(job.at("kind").string()=="analytic")  // a CLI query with a result record (AnalyticJob.hpp)
        return detail::executeAnalyticJob(job,archiveRoot);
    if(job.at("kind").string()=="riemann_surface")
        return indexed(detail::executeRiemannSurface(job,archiveRoot),archiveRoot);
    if(job.at("kind").string()=="solve_set")
        return indexed(detail::executeSolveSet(job,archiveRoot,progressPath,execution),
                       archiveRoot);
    if(job.at("kind").string()=="krom_control_search")
        return indexed(executeKromControlSearch(job,archiveRoot,progressPath,execution),
                       archiveRoot);
    if (job.at("kind").string() == "postprocess") {
        detail::requirePostprocessMemory(job, execution ? execution->limits
                                                        : dynsyslab::core::ExecutionLimits{});
        auto result = executePostprocess(job, archiveRoot, progressPath, execution);
        return indexed({"postprocess", result.summary(), std::move(result.archives), {},
                        std::move(result.methods)}, archiveRoot);
    }
    if (hasEnabledCampaign(job)) {
        auto result = executeCampaign(job, archiveRoot, progressPath, execution);
        std::vector<std::filesystem::path> archives;
        for (const auto& point : result.points)
            archives.insert(archives.end(), point.solve.archives.begin(),
                            point.solve.archives.end());
        return indexed({"campaign", result.summary(), std::move(archives),
                        std::move(result.manifest)}, archiveRoot);
    }
    auto result = detail::executeSingleSolve(
        job, archiveRoot, progressPath, execution);
    return indexed({"solve", result.summary(), std::move(result.archives),
                    std::move(result.hierarchyManifest)}, archiveRoot);
}

}  // namespace dynsyslab::workflow
