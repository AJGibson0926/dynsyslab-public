// `sweep submit` (Sweep.hpp): a sweep spec becomes a campaign job array on the native queue.
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>

#include "SweepDesign.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow {

json::Value configuredSweepWorkers(const std::filesystem::path& archiveRoot) {
    const auto file = archiveRoot / "job_manager" / "sweep-workers.json";
    if (!std::filesystem::is_regular_file(file)) return json::Value::Array{"local"};
    const auto settings = json::load(file.wstring());
    const auto& targets = settings.at("default_workers").array();
    if (targets.empty()) throw std::invalid_argument("The sweep worker preferences contain no default workers");
    return targets;
}

namespace {

void configureRefinement(json::Value& job, const std::string& strategy) {
    if (strategy == "grid") return;
    auto& campaign = job.at("campaign");
    auto& sweep = campaign.at("sweep");
    auto& time = job.at("time");
    if (strategy == "attractors") {
        const auto& system = std::as_const(job).at("system");
        auto& starts = job.at("initial_conditions");
        if (system.at("name").string() == "nonlinear_pendulum") {
            const auto& parameters = system.at("parameters");
            const auto rate = time.at("coordinate_system").string() == "dimensionless" ? 1.0 :
                std::sqrt(parameters.at("gravity_m_s2").number(9.81) / parameters.at("length_m").number(1.0));
            if (!std::isfinite(rate) || rate <= 0.0)
                throw std::invalid_argument("Pendulum attractor search needs positive gravity and length");
            // One full angle period without sampling the same periodic endpoint twice.
            constexpr double angle = 2.748893571891069;  // 7π/8
            auto grid = json::Value::Object{{"mode", "grid"}, {"count", 24.0},
                {"points", json::Value::Array{8.0, 3.0}},
                {"ranges", json::Value::Array{json::Value::Array{-angle, angle},
                                             json::Value::Array{-2.0 * rate, 2.0 * rate}}}};
            starts = std::move(grid);
        } else if (starts.at("count").number(1.0) < 2.0 || starts.at("mode").string("default") == "default") {
            throw std::invalid_argument("Attractor search for this system needs an existing sweep with multiple initial conditions");
        }
        sweep.at("continuation") = false;
        sweep.object().erase("segments");
        sweep.object().erase("transient");
        time.at("transient_cycles") = std::max(750.0, time.at("transient_cycles").number(0.0));
        time.at("retained_cycles") = std::min(256.0, time.at("retained_cycles").number(1.0));
        campaign.at("systems_per_job") = 1.0;
    } else if (strategy == "density") {
        // Keep the initial conditions and branch direction. Strobe for longer.
        time.at("retained_cycles") = std::max(2048.0, 2.0 * time.at("retained_cycles").number(1.0));
        campaign.at("systems_per_job") = std::min(4.0, std::as_const(campaign).at("systems_per_job").number(4.0));
    } else if (strategy == "cascade" || strategy == "reverse") {
        sweep.at("continuation") = true;
        sweep.object().erase("segments");
        if (strategy == "cascade") {
            sweep.object().erase("transient");
            time.at("transient_cycles") = std::max(1500.0, time.at("transient_cycles").number(0.0));
            time.at("retained_cycles") = std::max(256.0, time.at("retained_cycles").number(1.0));
        }
    } else {
        throw std::invalid_argument("Unknown sweep refinement strategy");
    }
}

}  // namespace

json::Value submitSweep(const std::filesystem::path& archiveRoot, const json::Value& submitted) {
    json::Value job = submitted;
    if (!detail::isSweepJob(job))
        throw std::invalid_argument("a sweep spec is a solve job with campaign.enabled and a campaign.sweep block");
    // Chunks of 8 points unless the spec says otherwise: small enough to publish often.
    if (std::as_const(job).at("queue").at("worker_targets").isNull())
        job.at("queue").at("worker_targets") = configuredSweepWorkers(archiveRoot);
    if (std::as_const(job).at("campaign").at("systems_per_job").isNull()
        && std::as_const(job).at("campaign").at("quality").isNull())
        job.at("campaign").at("systems_per_job") = 8.0;
    // A failed chunk is retried twice, after 60 s and 120 s, before its continuation chain gives up
    // (`sweep resume` requeues it later). Explicit queue settings and execution profiles win.
    if (std::as_const(job).at("campaign").at("execution_profile").isNull()) {
        if (std::as_const(job).at("queue").at("retry_limit").isNull()) job.at("queue").at("retry_limit") = 2.0;
        if (std::as_const(job).at("queue").at("retry_backoff_seconds").isNull())
            job.at("queue").at("retry_backoff_seconds") = 60.0;
    }
    JobQueue queue(archiveRoot);
    const auto submitted_ = queue.submitDetailed(job);
    json::Value::Array ids;
    for (const auto& id : submitted_.jobIds) ids.emplace_back(id);
    const auto status = refreshSweepStatus(archiveRoot, submitted_.campaignId, true);
    return json::Value::Object{{"schema", "dynsyslab.sweep-submit/v1"}, {"sweep_id", submitted_.campaignId},
        {"campaign_id", submitted_.campaignId}, {"array_id", submitted_.arrayId},
        {"status_file", core::sweepStatusPath(archiveRoot, submitted_.campaignId).generic_u8string()},
        {"point_count", status.at("points").at("total")},
        {"chunk_count", static_cast<double>(submitted_.jobIds.size())},
        {"orbit_count", static_cast<double>(submitted_.orbitCount)},
        {"reused_orbits", static_cast<double>(submitted_.reusedOrbits)},
        {"orbits_to_compute", static_cast<double>(submitted_.orbitCount - submitted_.reusedOrbits)},
        {"job_ids", json::Value(std::move(ids))}, {"existing", submitted_.existingCampaign}};
}

json::Value submitSweepRefinement(const std::filesystem::path& archiveRoot, const json::Value& request) {
    if (request.at("schema").string() != "dynsyslab.sweep-refinement/v1")
        throw std::invalid_argument("Invalid sweep refinement request schema");
    const auto id = request.at("source").string();
    const double missing = std::numeric_limits<double>::quiet_NaN();
    const auto first = request.at("first").number(missing), last = request.at("last").number(missing);
    const auto points = request.at("points").number();
    if (id.empty() || !std::isfinite(first) || !std::isfinite(last) || !(first < last)
        || !(points >= 2 && points <= 100000) || points != std::floor(points))
        throw std::invalid_argument("Select a finite increasing range and 2 to 100,000 parameter values");
    const auto database = archiveRoot / L"job_manager" / L"state.sqlite";
    if (!std::filesystem::is_regular_file(database))
        throw std::invalid_argument("This archive has no scheduler campaign registry");
    const core::CampaignRegistry registry(database);
    const auto plan = registry.plan(id);
    if (!plan || plan->kind != "bifurcation_sweep")
        throw std::invalid_argument("The selected sweep has no registered scheduler plan");
    const auto strategy = request.at("strategy").string("grid");
    const auto& orderSetting = request.at("order");
    const auto order = orderSetting.string("sequential");
    const bool progressive = order == "progressive";
    if (order != "sequential" && !progressive)
        throw std::invalid_argument("Unknown sweep sampling order");
    if (progressive && (strategy == "cascade" || strategy == "reverse"))
        throw std::invalid_argument("Continuation strategies need sequential sampling");
    auto job = json::parse(plan->planJson);
    configureRefinement(job, strategy);
    job.at("queue").at("worker_targets") = request.at("worker_targets").isNull()
        ? configuredSweepWorkers(archiveRoot) : request.at("worker_targets");
    auto& campaign = job.at("campaign");
    campaign.object().erase("id");
    campaign.at("sweep").object().erase("origins");
    auto& axes = campaign.at("axes").array();
    if (axes.empty() || axes.size() > 2)
        throw std::invalid_argument("Sweep refinement requires one horizontal parameter and at most one slice parameter");
    const auto& sourceValues = std::as_const(axes.front()).at("values").array();
    if (sourceValues.empty())
        throw std::invalid_argument("The registered sweep has no parameter coordinates");
    const bool sourceDecreases = sourceValues.front().number() > sourceValues.back().number();
    const bool decreasing = sourceDecreases != (strategy == "reverse");
    const auto start = decreasing ? last : first;
    const auto stop = decreasing ? first : last;
    auto values = json::Value::Array{};
    const auto count = static_cast<std::size_t>(points);
    values.reserve(count);
    for (std::size_t index = 0; index < count; ++index) {
        const double fraction = static_cast<double>(index) / (count - 1);
        const double value = index + 1 == count ? stop : (1.0 - fraction) * start + fraction * stop;
        if (!values.empty() && (decreasing ? value >= values.back().number() : value <= values.back().number()))
            throw std::invalid_argument("Fewer parameter values are needed to keep coordinates distinct at this zoom");
        values.emplace_back(value);
    }
    const auto replaceGrid = [](json::Value& axis, json::Value::Array newValues) {
        for (const char* key : {"linspace", "start", "stop", "points", "count"}) axis.object().erase(key);
        axis.at("values") = std::move(newValues);
    };
    if (axes.size() == 2) {
        const auto slice = request.at("slice").number(missing);
        const auto& known = std::as_const(axes[1]).at("values").array();
        if (std::none_of(known.begin(), known.end(), [&](const auto& value) { return value.number() == slice; }))
            throw std::invalid_argument("The selected sweep slice does not match the registered plan");
        replaceGrid(axes[1], {slice});
    }
    job.at("label") = plan->label + (strategy == "grid" ? " refinement" : " " + strategy);
    if (!progressive) {
        if (!orderSetting.isNull()) campaign.at("sweep").object().erase("segments");
        replaceGrid(axes.front(), std::move(values));
        return submitSweep(archiveRoot, job);
    }

    // Interleave three regular subgrids of the exact requested grid. The scheduler
    // dispatches coarse work before fine work, with independent starts at each value.
    auto& sweep = campaign.at("sweep");
    sweep.at("continuation") = false;
    sweep.object().erase("segments");
    const auto label = job.at("label").string();
    const double priority = std::min(job.at("queue").at("priority").number(0.0), 999998.0);
    json::Value::Array passResults;
    json::Value::Object totals{{"schema", "dynsyslab.sweep-submit/v1"}, {"point_count", points}};
    json::Value::Array jobs;
    bool existing = true;
    for (int pass = 0; pass < 3; ++pass) {
        if (count <= 4 && pass > 0) break;
        const std::size_t start = pass == 0 ? 0 : pass == 1 ? 2 : 1;
        const std::size_t stride = count <= 4 ? 1 : pass == 2 ? 2 : 4;
        json::Value::Array subset;
        for (std::size_t i = start; i < count; i += stride) subset.push_back(values[i]);
        if (subset.empty()) continue;
        replaceGrid(axes.front(), std::move(subset));
        job.at("label") = label + " · Pass " + std::to_string(passResults.size() + 1);
        job.at("queue").at("priority") = priority + (2 - pass);
        auto result = submitSweep(archiveRoot, job);
        for (const char* key : {"chunk_count", "orbit_count", "reused_orbits", "orbits_to_compute"})
            totals[key] = totals[key].number() + result.at(key).number();
        jobs.insert(jobs.end(), result.at("job_ids").array().begin(), result.at("job_ids").array().end());
        existing &= result.at("existing").boolean();
        passResults.push_back(std::move(result));
    }
    for (const char* key : {"sweep_id", "campaign_id", "array_id", "status_file"})
        totals[key] = passResults.front().at(key);
    totals["existing"] = existing;
    totals["job_ids"] = std::move(jobs);
    totals["passes"] = std::move(passResults);
    return totals;
}

}  // namespace dynsyslab::workflow
