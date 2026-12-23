#include "SweepPointJob.hpp"
#include "SolveSettings.hpp"
#include "SweepDesign.hpp"

#include <dynsyslab/core/CampaignRegistry.hpp>

#include <cmath>
#include <deque>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow::detail {
namespace fs = std::filesystem;

namespace {
// Plans are immutable once registered. The last few are kept: a drag over the diagram asks for one again and again.
struct Plan { json::Value job; std::string settingsKey; double span{}; };
std::shared_ptr<const Plan> registeredPlan(const fs::path& database, const std::string& id) {
    static std::mutex lock;
    static std::deque<std::pair<std::string, std::shared_ptr<const Plan>>> kept;
    const auto key = database.generic_u8string() + "|" + id;
    const std::lock_guard guard(lock);
    for (const auto& [name, plan] : kept) if (name == key) return plan;
    const auto plan = core::CampaignRegistry(database).plan(id);
    if (!plan || plan->kind != "bifurcation_sweep") throw std::invalid_argument("The selected sweep has no registered plan.");
    auto parsed = std::make_shared<Plan>();
    parsed->job = json::parse(plan->planJson);
    parsed->settingsKey = sweepKeyContext(parsed->job).settingsKey;
    const auto& axes = std::as_const(parsed->job).at("campaign").at("axes").array();
    if (!axes.empty()) if (const auto& values = axes[0].at("values").array(); !values.empty())
        parsed->span = std::abs(values.front().number() - values.back().number());
    kept.emplace_back(key, parsed);
    if (kept.size() > 4) kept.pop_front();
    return parsed;
}
}  // namespace

SweepPointJob sweepPointJob(const fs::path& archiveRoot, const json::Value& request) {
    const auto parameter = request.at("parameter").number(std::numeric_limits<double>::quiet_NaN());
    const auto angle = request.at("ordinate").number(std::numeric_limits<double>::quiet_NaN());
    if (!std::isfinite(parameter) || !std::isfinite(angle)) throw std::invalid_argument("Select a finite parameter and angle.");
    const auto database = archiveRoot / "job_manager" / "state.sqlite";
    if (!fs::is_regular_file(database)) throw std::invalid_argument("The selected sweep has no registered archive.");
    SweepPointJob result;
    result.sweepId = request.at("source").string();
    const auto plan = registeredPlan(database, result.sweepId);
    result.source = std::shared_ptr<const json::Value>(plan, &plan->job);
    result.settingsKey = plan->settingsKey;
    result.span = plan->span;
    const auto& campaign = result.source->at("campaign");
    const auto& axes = campaign.at("axes").array();
    const auto& section = campaign.at("sweep");
    result.wrap = section.at("wrap_period").number();
    result.component = static_cast<std::size_t>(section.at("value_component").number());
    result.stroboscopic = section.at("sampling").string("stroboscopic") == "stroboscopic";
    if (axes.empty() || axes.size() > 2 || !(result.wrap > 0))
        throw std::invalid_argument("The torus view requires a wrapped coordinate and one or two parameter axes.");
    json::Value::Object job;
    for (const auto& [name, value] : result.source->object()) if (name != "campaign") job.emplace(name, value);
    result.job = std::move(job);
    json::setPath(result.job, axes[0].at("path").string(), parameter * axes[0].at("scale").number(1.0));
    if (axes.size() == 2) {
        const auto slice = request.at("slice").number(std::numeric_limits<double>::quiet_NaN());
        if (!std::isfinite(slice)) throw std::invalid_argument("Select a parameter slice first.");
        json::setPath(result.job, axes[1].at("path").string(), slice * axes[1].at("scale").number(1.0));
    }
    return result;
}

core::DrivenFamily pointFamily(const SweepPointJob& point) {
    using Member = std::pair<std::shared_ptr<const core::ODESystem>, core::SinusoidalDriver>;
    struct Made { std::map<double, Member> members; std::shared_ptr<const core::ODESystem> last; };   // solvers ask for a value again and again
    const auto& axis = point.source->at("campaign").at("axes").array().front();
    return [job = point.job, path = axis.at("path").string(), scale = axis.at("scale").number(1.0), made = std::make_shared<Made>()](double value) {
        if (const auto known = made->members.find(value); known != made->members.end()) return known->second;
        auto changed = job;
        json::setPath(changed, path, value * scale);
        const auto configuration = jobSystemConfiguration(changed);
        if (!made->last || made->last->configuration().parameters != configuration.parameters) made->last = core::createSystem(configuration);
        if (made->members.size() > 64) made->members.clear();
        return made->members[value] = Member{made->last, configuration.driver};
    };
}

}  // namespace dynsyslab::workflow::detail
