#include <algorithm>
#include "JobDefaults.hpp"
#include <vector>
#include <dynsyslab/workflow_c_api.h>

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/QueueControl.hpp>
#include <dynsyslab/workflow/ObservableQuery.hpp>
#include <dynsyslab/workflow/KoopmanSpectralQuery.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include <dynsyslab/workflow/LieAlgebraQuery.hpp>
#include <dynsyslab/workflow/KromAuditQuery.hpp>
#include <dynsyslab/workflow/PhaseSpaceQuery.hpp>
#include <dynsyslab/workflow/SystemKnowledge.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/workflow/Solve.hpp>
#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepCurveSearch.hpp>

#include <cstring>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <string>

struct dsl_workflow_result_handle { std::string json; };

namespace {
thread_local std::string lastError;

dsl_status copyText(const std::string& value, char* buffer, size_t capacity,
                    size_t* required) {
    const size_t needed = value.size() + 1;
    if (required) *required = needed;
    if (!buffer || capacity < needed) return DSL_STATUS_BUFFER_TOO_SMALL;
    std::memcpy(buffer, value.c_str(), needed);
    return DSL_STATUS_OK;
}

dynsyslab::core::json::Value paths(const std::vector<std::filesystem::path>& values) {
    dynsyslab::core::json::Value::Array result;
    for (const auto& value : values) result.emplace_back(value.generic_u8string());
    return dynsyslab::core::json::Value(std::move(result));
}

dynsyslab::core::ExecutionContext context(const dsl_execution_callbacks* callbacks) {
    dynsyslab::core::ExecutionContext result;
    if (!callbacks) return result;
    result.limits.maximumThreads = callbacks->maximum_threads;
    result.limits.maximumMemoryBytes = callbacks->maximum_memory_bytes;
    if (callbacks->cancellation) {
        result.cancellation = [callbacks] {
            return callbacks->cancellation(callbacks->user_data) != 0;
        };
    }
    if (callbacks->progress) {
        result.progress = [callbacks](const dynsyslab::core::ExecutionProgress& event) {
            callbacks->progress(event.stage.c_str(), event.message.c_str(), event.fraction,
                                event.completed, event.planned, callbacks->user_data);
        };
    }
    return result;
}

dsl_status failed(dsl_status status, const std::string& message) {
    lastError = message;
    return status;
}

// Runs `compute` and hands its JSON to *output, which is null whenever the status is not OK.
template <class Compute>
dsl_status answer(dsl_workflow_result_handle** output, std::initializer_list<const void*> required, Compute compute) {
    if (!output) return failed(DSL_STATUS_INVALID_ARGUMENT, "the output handle is null");
    *output = nullptr;
    for (const void* argument : required)
        if (!argument) return failed(DSL_STATUS_INVALID_ARGUMENT, "a required argument is null");
    try {
        auto result = std::make_unique<dsl_workflow_result_handle>();
        result->json = dynsyslab::core::json::dump(compute());
        *output = result.release();
        lastError.clear();
        return DSL_STATUS_OK;
    } catch (const dynsyslab::core::ExecutionCancelled& error) {
        return failed(DSL_STATUS_CANCELLED, error.what());
    } catch (const dynsyslab::core::ExecutionLimitExceeded& error) {
        return failed(DSL_STATUS_RESOURCE_LIMIT, error.what());
    } catch (const std::invalid_argument& error) {
        return failed(DSL_STATUS_INVALID_ARGUMENT, error.what());
    } catch (const std::exception& error) {
        return failed(DSL_STATUS_RUNTIME_ERROR, error.what());
    } catch (...) {
        return failed(DSL_STATUS_RUNTIME_ERROR, "unknown native exception");
    }
}

using dynsyslab::core::json::parse;
std::filesystem::path utf8Path(const char* text) {
    return text ? std::filesystem::path(dynsyslab::core::wide(text)) : std::filesystem::path{};
}
}  // namespace

extern "C" {

uint32_t dsl_workflow_abi_version(void) { return DSL_WORKFLOW_ABI_VERSION; }

dsl_status dsl_workflow_koopman_spectral_json(const char* query_json, dsl_workflow_result_handle** output) {
    return answer(output, {query_json}, [&] { return dynsyslab::workflow::evaluateKoopmanSpectralQuery(parse(query_json)); });
}

dsl_status dsl_workflow_observable_json(const char* query_json, dsl_workflow_result_handle** output) {
    return answer(output, {query_json}, [&] { return dynsyslab::workflow::evaluateObservableQuery(parse(query_json)); });
}

dsl_status dsl_workflow_krom_audit_json(const char* query_json, dsl_workflow_result_handle** output) {
    return answer(output, {query_json}, [&] { return dynsyslab::workflow::evaluateKromAuditQuery(parse(query_json)); });
}

dsl_status dsl_workflow_lie_algebra_json(const char* query_json, dsl_workflow_result_handle** output) {
    return answer(output, {query_json}, [&] { return dynsyslab::workflow::evaluateLieAlgebraQuery(parse(query_json)); });
}

dsl_status dsl_workflow_analytic_json(const char* query_json, dsl_workflow_result_handle** output) {
    return answer(output, {query_json}, [&] { return dynsyslab::workflow::evaluateAnalyticQuery(parse(query_json)); });
}

dsl_status dsl_workflow_special_function_json(const char* query_json, dsl_workflow_result_handle** output) {
    return answer(output, {query_json}, [&] { return dynsyslab::workflow::evaluateSpecialFunctionQuery(parse(query_json)); });
}

dsl_status dsl_workflow_research_json(const char* query_json, const char* archive_root_utf8,
                                      dsl_workflow_result_handle** output) {
    return answer(output, {query_json, archive_root_utf8}, [&] {
        return dynsyslab::workflow::evaluateResearchCatalogueQuery(parse(query_json), utf8Path(archive_root_utf8));
    });
}

dsl_status dsl_workflow_sweep_find_curves_json(const char* request_json, const char* archive_root_utf8,
                                             dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        return dynsyslab::workflow::findSweepCurves(utf8Path(archive_root_utf8), parse(request_json));
    });
}

dsl_status dsl_workflow_sweep_find_curves_ex_json(const char* request_json, const char* archive_root_utf8,
                                                const dsl_execution_callbacks* callbacks,
                                                dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        return dynsyslab::workflow::findSweepCurves(utf8Path(archive_root_utf8), parse(request_json), context(callbacks));
    });
}

dsl_status dsl_workflow_sweep_consolidate_json(const char* request_json, const char* archive_root_utf8,
                                               const dsl_execution_callbacks* callbacks, dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        return dynsyslab::workflow::consolidateSweeps(utf8Path(archive_root_utf8), parse(request_json), context(callbacks));
    });
}

dsl_status dsl_workflow_sweep_trajectory_json(const char* request_json, const char* archive_root_utf8,
                                            dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        return dynsyslab::workflow::sweepTrajectory(utf8Path(archive_root_utf8), parse(request_json));
    });
}

dsl_status dsl_workflow_submit_sweep_refinement_json(const char* request_json, const char* archive_root_utf8,
                                                     dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        return dynsyslab::workflow::submitSweepRefinement(utf8Path(archive_root_utf8), parse(request_json));
    });
}

dsl_status dsl_workflow_submit_sweep_labels_json(const char* request_json, const char* archive_root_utf8,
                                                 dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        const auto request = parse(request_json);
        std::vector<std::string> sweeps;
        for (const auto& id : request.at("sweeps").array()) sweeps.push_back(id.string());
        const auto every = static_cast<std::size_t>(request.at("every").number(dynsyslab::workflow::jobDefault("workflow-capi.every")));
        const auto priority = static_cast<int>(std::min(0.0, request.at("priority").number(dynsyslab::workflow::jobDefault("workflow-capi.priority"))));   // never ahead of the sweeps
        return dynsyslab::workflow::submitSweepLabels(utf8Path(archive_root_utf8), sweeps, {}, every, priority);
    });
}

dsl_status dsl_workflow_campaign_control_json(const char* request_json, const char* archive_root_utf8,
                                              dsl_workflow_result_handle** output) {
    return answer(output, {request_json, archive_root_utf8}, [&] {
        const auto request = parse(request_json);
        return dynsyslab::workflow::campaignControl(utf8Path(archive_root_utf8), request.at("campaign_id").string(),
                                                    request.at("action").string());
    });
}

dsl_status dsl_workflow_phase_space_json(const char* query_json, const char* archive_root_utf8,
                                         const dsl_execution_callbacks* callbacks, dsl_workflow_result_handle** output) {
    return answer(output, {query_json, archive_root_utf8}, [&] {
        auto execution = context(callbacks);
        return dynsyslab::workflow::evaluatePhaseSpaceQuery(parse(query_json), utf8Path(archive_root_utf8), &execution);
    });
}

dsl_status dsl_workflow_plan_json(const char* job_json, dsl_workflow_result_handle** output) {
    return answer(output, {job_json}, [&] { return dynsyslab::workflow::planJob(parse(job_json)); });
}

dsl_status dsl_workflow_generate_initial_conditions_json(const char* solve_job_json, dsl_workflow_result_handle** output) {
    return answer(output, {solve_job_json}, [&] {
        const auto job = parse(solve_job_json);
        if (job.at("kind").string() != "solve")
            throw std::invalid_argument("initial-condition generation requires a solve job");
        return dynsyslab::workflow::odeInitialConditionSetJson(dynsyslab::workflow::resolveOdeInitialConditions(job));
    });
}

dsl_status dsl_workflow_run_json(const char* job_json, const char* archive_root_utf8, const char* progress_path_utf8,
                                 const dsl_execution_callbacks* callbacks, dsl_workflow_result_handle** output) {
    return answer(output, {job_json, archive_root_utf8}, [&] {
        auto execution = context(callbacks);
        const auto run = dynsyslab::workflow::executeJob(parse(job_json), utf8Path(archive_root_utf8),
                                                         utf8Path(progress_path_utf8), &execution);
        dynsyslab::core::json::Value::Object result;
        result["schema"] = "dynsyslab.workflow-result/v1";
        result["kind"] = run.kind;
        result["archives"] = paths(run.archives);
        if (!run.manifest.empty())
            result[run.kind == "campaign" ? "manifest" : "hierarchy_manifest"] = run.manifest.generic_u8string();
        return dynsyslab::core::json::Value(std::move(result));
    });
}

void dsl_workflow_result_destroy(dsl_workflow_result_handle* result) { delete result; }

dsl_status dsl_workflow_result_json(const dsl_workflow_result_handle* result,
                                    char* buffer, size_t capacity, size_t* required) {
    if (!result) return failed(DSL_STATUS_INVALID_ARGUMENT, "result handle is null");
    return copyText(result->json, buffer, capacity, required);
}

dsl_status dsl_workflow_last_error(char* buffer, size_t capacity, size_t* required) {
    return copyText(lastError, buffer, capacity, required);
}

}  // extern "C"
