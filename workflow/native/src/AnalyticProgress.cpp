// Optional "progress" field of every analytic query (core/Progress.hpp, docs/architecture/PROGRESS_AND_BUDGET.md):
//   "progress":{"file":"run.progress.jsonl","min_interval_s":5,"budget_s":3600,"budget_pieces":200000}
// "file" receives one JSON heartbeat line per min_interval_s; a budget makes the long loops stop cleanly with an unproved partial
// result. The result gains "progress":{"budget_exhausted","reason","stage","done","queued","pieces","lines","elapsed_s"} and, when a
// budget ran out, "budget_exhausted": true. Without the field nothing changes: the sink stays off and costs one atomic load.
#include <dynsyslab/core/Progress.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/workflow/AnalyticQuery.hpp>

namespace dynsyslab::workflow {
json::Value evaluateAnalyticOperation(const json::Value& request);   // AnalyticQuery.cpp

json::Value evaluateAnalyticQuery(const json::Value& request) {
    const json::Value& spec = request.at("progress");
    if (!std::holds_alternative<json::Value::Object>(spec.storage())) return evaluateAnalyticOperation(request);
    core::ProgressConfig config;
    config.file = spec.at("file").string();
    config.minSeconds = spec.at("min_interval_s").number(jobDefault("analytic-progress.min_interval_s"));
    config.budgetSeconds = spec.at("budget_s").number(0);
    config.budgetPieces = std::size_t(spec.at("budget_pieces").number(0));
    core::ProgressScope scope(config);
    json::Value result;
    try {
        result = evaluateAnalyticOperation(request);
    } catch (const core::BudgetExhausted&) {   // a loop that cannot return a partial result gave up: a normal unproved result
        result = json::Value::Object{{"proved", false}, {"note", "budget exhausted before a result existed"}};
    }
    if (!scope.owner() || !std::holds_alternative<json::Value::Object>(result.storage())) return result;
    const auto s = core::ProgressSink::get().summary();
    result.object()["progress"] = json::Value::Object{
        {"budget_exhausted", s.exhausted}, {"reason", s.reason}, {"stage", s.stage}, {"done", double(s.done)},
        {"queued", double(s.queued)}, {"pieces", double(s.pieces)}, {"lines", double(s.lines)}, {"elapsed_s", s.elapsedSeconds}};
    if (s.exhausted) {   // a partial run is never a proof
        result.object()["budget_exhausted"] = true;
        if (std::holds_alternative<bool>(result.at("proved").storage())) result.object()["proved"] = false;
    }
    return result;
}
}  // namespace dynsyslab::workflow
