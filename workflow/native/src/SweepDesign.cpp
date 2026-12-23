// Parameter-sweep settings and chunk plans (SweepDesign.hpp).
#include "SweepDesign.hpp"
#include "JobDefaults.hpp"

#include "CampaignDesign.hpp"
#include "ExtensionModelSolve.hpp"
#include "SolveSettings.hpp"

#include <dynsyslab/workflow/DelaySolve.hpp>
#include <dynsyslab/workflow/LatticeSolve.hpp>
#include <dynsyslab/workflow/MapSolve.hpp>
#include <dynsyslab/workflow/PDESolve.hpp>

#include <cmath>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow::detail {
namespace {

std::size_t whole(const json::Value& value, double fallback, const char* name, double minimum) {
    const double number = value.number(fallback);
    if (!(number >= minimum) || number != std::floor(number))
        throw std::invalid_argument(std::string("campaign.sweep.") + name + " must be a whole number >= "
                                    + std::to_string(static_cast<int>(minimum)));
    return static_cast<std::size_t>(number);
}

std::string defaultValueLabel(const json::Value& job, std::size_t component) {
    try {
        const auto system = core::createSystem(jobSystemConfiguration(job));
        const auto& names = system->descriptor().stateNames;
        if (component < names.size()) return names[component];
    } catch (const std::exception&) { /* an unknown system is reported when the sweep runs */ }
    return "state " + std::to_string(component);
}

}  // namespace

bool isSweepJob(const json::Value& job) {
    return job.at("kind").string() == "solve" && job.at("campaign").at("enabled").boolean(false)
        && std::holds_alternative<json::Value::Object>(job.at("campaign").at("sweep").storage());
}

SweepSettings sweepSettings(const json::Value& job) {
    if (!isSweepJob(job)) throw std::invalid_argument("not a sweep: campaign.enabled with a campaign.sweep object");
    const auto& sweep = job.at("campaign").at("sweep");
    if (isDelaySolve(job) || isLatticeSolve(job) || isMapSolve(job) || isPDESolve(job) || isExtensionModelSolve(job))
        throw std::invalid_argument("sweeps integrate native ODE systems");
    if (job.at("controller").at("kind").string("none") != "none")
        throw std::invalid_argument("a sweep drives its system through system.driver; set controller.kind none");
    if (job.at("time").at("retained_cycles").isNull())
        throw std::invalid_argument("a sweep needs cycle-based time: time.transient_cycles, retained_cycles, samples_per_cycle");
    SweepSettings result;
    const auto sampling = sweep.at("sampling").string("stroboscopic");
    if (sampling == "poincare") {
        result.mode = core::SectionMode::poincare;
        const auto& section = sweep.at("section");
        result.sectionComponent = whole(section.at("component"), -1.0, "section.component", 0.0);
        result.sectionValue = section.at("value").number(0.0);
        const double direction = section.at("direction").number(1.0);
        if (direction != 1.0 && direction != -1.0 && direction != 0.0)
            throw std::invalid_argument("campaign.sweep.section.direction must be 1, -1 or 0");
        result.sectionDirection = static_cast<int>(direction);
        if (job.at("time").at("samples_per_cycle").number(0.0) < 4.0)
            throw std::invalid_argument("a Poincare sweep needs time.samples_per_cycle >= 4 to see each crossing");
    } else if (sampling != "stroboscopic") {
        throw std::invalid_argument("campaign.sweep.sampling must be stroboscopic or poincare");
    }
    result.valueComponent = whole(sweep.at("value_component"), 0.0, "value_component", 0.0);
    result.wrapPeriod = sweep.at("wrap_period").number(0.0);
    if (!(result.wrapPeriod >= 0.0) || !std::isfinite(result.wrapPeriod))
        throw std::invalid_argument("campaign.sweep.wrap_period must be a nonnegative number");
    result.valueLabel = sweep.at("value_label").string();
    if (result.valueLabel.empty()) {
        result.valueLabel = defaultValueLabel(job, result.valueComponent);
        if (result.wrapPeriod > 0.0) result.valueLabel += " (wrapped)";
    }
    result.continuation = sweep.at("continuation").boolean(false);
    result.segments = whole(sweep.at("segments"), 1.0, "segments", 1.0);
    if (result.segments > 1 && !result.continuation)
        throw std::invalid_argument("campaign.sweep.segments needs continuation: true");
    if (const auto& transient = sweep.at("transient"); !transient.isNull()) {
        if (!std::holds_alternative<json::Value::Object>(transient.storage()))
            throw std::invalid_argument("campaign.sweep.transient must be an object");
        auto& rule = result.transient;
        rule.enabled = transient.at("adaptive").boolean(true);
        rule.tolerance = transient.at("tolerance").number(jobDefault("sweep-design.tolerance"));
        if (!(rule.tolerance > 0.0) || !std::isfinite(rule.tolerance))
            throw std::invalid_argument("campaign.sweep.transient.tolerance must be positive");
        rule.minimumCycles = whole(transient.at("minimum_cycles"), 50.0, "transient.minimum_cycles", 0.0);
        rule.maximumPeriod = whole(transient.at("max_period"), 16.0, "transient.max_period", 1.0);
        rule.confirmCycles = whole(transient.at("confirm_cycles"), 8.0, "transient.confirm_cycles", 1.0);
        rule.checkBlockCycles = whole(transient.at("check_block_cycles"), 16.0, "transient.check_block_cycles", 1.0);
        rule.wrapPeriods.assign(result.valueComponent + 1, 0.0);
        rule.wrapPeriods[result.valueComponent] = result.wrapPeriod;
    }
    result.cyclesPerBlock = whole(sweep.at("cycles_per_block"), 256.0, "cycles_per_block", 1.0);
    result.statusIntervalSeconds = sweep.at("status_interval_seconds").number(jobDefault("sweep-design.status_interval_seconds"));
    if (const auto& labels = sweep.at("labels"); !labels.isNull()) {
        const auto mode = labels.at("lyapunov").string("rk4");
        if (mode != "rk4" && mode != "period_map")
            throw std::invalid_argument("campaign.sweep.labels.lyapunov must be \"rk4\" or \"period_map\"");
        auto& e = result.labelExponent;
        e.periodMap = mode == "period_map";
        e.transient = whole(labels.at("transient"), 3000.0, "labels.transient", 0.0);
        e.blocks = whole(labels.at("blocks"), 8.0, "labels.blocks", 1.0);
        e.blockLength = whole(labels.at("block_length"), 2000.0, "labels.block_length", 1.0);
        e.taylorOrder = whole(labels.at("taylor_order"), 16.0, "labels.taylor_order", 2.0);
        e.stepsPerPeriod = whole(labels.at("steps_per_period"), 40.0, "labels.steps_per_period", 1.0);
    }
    if (!(result.statusIntervalSeconds >= 1.0))
        throw std::invalid_argument("campaign.sweep.status_interval_seconds must be at least 1");
    return result;
}

json::Value transientDescription(const core::TransientConvergence& rule) {
    return json::Value::Object{{"adaptive", true}, {"tolerance", rule.tolerance},
        {"minimum_cycles", static_cast<double>(rule.minimumCycles)},
        {"max_period", static_cast<double>(rule.maximumPeriod)},
        {"confirm_cycles", static_cast<double>(rule.confirmCycles)},
        {"check_block_cycles", static_cast<double>(rule.checkBlockCycles)}};
}

json::Value sweepDescription(const json::Value& job) {
    const auto settings = sweepSettings(job);
    json::Value::Object result{
        {"sampling", settings.mode == core::SectionMode::poincare ? "poincare" : "stroboscopic"},
        {"value_component", static_cast<double>(settings.valueComponent)},
        {"value_label", settings.valueLabel}, {"wrap_period", settings.wrapPeriod},
        {"continuation", settings.continuation},
        {"transient_cycles", job.at("time").at("transient_cycles").number(0.0)},
        {"retained_cycles", job.at("time").at("retained_cycles").number(0.0)},
        {"samples_per_cycle", job.at("time").at("samples_per_cycle").number(1.0)}};
    if (settings.mode == core::SectionMode::poincare)
        result["section"] = json::Value::Object{{"component", static_cast<double>(settings.sectionComponent)},
            {"value", settings.sectionValue}, {"direction", static_cast<double>(settings.sectionDirection)}};
    if (settings.segments > 1) result["segments"] = static_cast<double>(settings.segments);
    if (settings.transient.enabled) result["transient"] = transientDescription(settings.transient);
    json::Value::Array axes;
    for (const auto& axis : job.at("campaign").at("axes").array()) {
        const auto& values = axis.at("values").array();
        json::Value::Object item{{"path", axis.at("path")}, {"label", axis.at("label").string(axis.at("path").string())},
            {"scale", axis.at("scale").number(1.0)}, {"points", static_cast<double>(values.size())}};
        if (!values.empty()) { item["first"] = values.front(); item["last"] = values.back(); }
        axes.emplace_back(std::move(item));
    }
    result["axes"] = json::Value(std::move(axes));
    return json::Value(std::move(result));
}

std::size_t sweepSegmentStart(std::size_t k, std::size_t line, std::size_t segments) {
    segments = std::max<std::size_t>(1, std::min(segments, line));
    return k * line / segments;  // floor: segments differ in length by at most one point
}

std::size_t sweepPreviousPoint(std::size_t point, std::size_t line, std::size_t segments) {
    const std::size_t local = point % line, base = point - local;
    if (local == 0) return point;
    const std::size_t count = std::max<std::size_t>(1, std::min(segments, line));
    for (std::size_t k = 1; k < count; ++k)
        if (sweepSegmentStart(k, line, count) == local) return base + sweepSegmentStart(k - 1, line, count);
    return point - 1;
}

std::vector<SweepChunkPlan> sweepChunkPlan(const json::Value& job, std::size_t total, std::size_t size,
                                           const std::vector<bool>& known) {
    if (!size) size = 1;
    const auto settings = isSweepJob(job) ? std::optional<SweepSettings>(sweepSettings(job)) : std::nullopt;
    const bool lines = settings && settings->continuation;
    const std::size_t line = lines ? campaignAxisSizes(job).front() : total;
    const std::size_t segments = lines ? std::max<std::size_t>(1, std::min(settings->segments, line)) : 1;
    // Every chunk of the full plan with the chunk it continues from; a chunk left out (all known)
    // passes its predecessor on, so a queued chunk waits for the nearest queued chunk on its path.
    struct Logical { std::size_t first, count; std::optional<std::size_t> after; };
    std::vector<Logical> all;
    const auto add = [&](std::size_t first, std::size_t end, std::optional<std::size_t> after) {
        for (std::size_t at = first; at < end; at += size) {
            all.push_back({at, std::min(size, end - at), after});
            after = all.size() - 1;
        }
        return after;
    };
    for (std::size_t start = 0; start < total; start += line) {
        const std::size_t end = std::min(total, start + line);
        if (!lines || segments == 1) { (void)add(start, end, std::nullopt); continue; }
        // Segmented: a coarse chain of one-point chunks at the segment starts, and each segment's
        // remaining points after its start, so the segments run at once.
        std::optional<std::size_t> coarse;
        for (std::size_t k = 0; k < segments; ++k) {
            const std::size_t first = start + sweepSegmentStart(k, line, segments);
            const std::size_t next = k + 1 < segments ? start + sweepSegmentStart(k + 1, line, segments) : end;
            if (first >= end) break;
            all.push_back({first, 1, coarse});
            coarse = all.size() - 1;
            (void)add(first + 1, std::min(next, end), coarse);
        }
    }
    std::vector<SweepChunkPlan> plan;
    std::vector<std::optional<std::size_t>> queuedAs(all.size());  // logical -> nearest queued on its path
    for (std::size_t index = 0; index < all.size(); ++index) {
        const auto& chunk = all[index];
        const std::optional<std::size_t> waits = lines && chunk.after ? queuedAs[*chunk.after] : std::nullopt;
        bool missing = known.size() < chunk.first + chunk.count;
        for (std::size_t point = chunk.first; !missing && point < chunk.first + chunk.count; ++point)
            missing = !known[point];
        if (!missing) { queuedAs[index] = waits; continue; }
        plan.push_back({chunk.first, chunk.count, waits});
        queuedAs[index] = plan.size() - 1;
    }
    return plan;
}

}  // namespace dynsyslab::workflow::detail
