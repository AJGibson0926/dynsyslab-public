// Job kind "analytic" (AnalyticJob.hpp): a CLI query run as a job, with a versioned result document.
// The queries themselves are the workflow library's evaluators; this file only dispatches, extracts
// named outputs and publishes the record.
#include <dynsyslab/core/LongPath.hpp>
#include "AnalyticJob.hpp"

#include "ResultPath.hpp"
#include "WorkflowSupport.hpp"

#include <dynsyslab/core/BuildInfo.hpp>
#include <dynsyslab/core/OutputPath.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/math/Query.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include <dynsyslab/workflow/CoordinateClosureQuery.hpp>
#include <dynsyslab/workflow/KoopmanSpectralQuery.hpp>
#include <dynsyslab/workflow/KromAuditQuery.hpp>
#include <dynsyslab/workflow/LieAlgebraQuery.hpp>
#include <dynsyslab/workflow/ObservableQuery.hpp>
#include <dynsyslab/workflow/PeriodicQuery.hpp>
#include <dynsyslab/workflow/PhaseSpaceQuery.hpp>
#include <dynsyslab/workflow/SystemKnowledge.hpp>

#include <chrono>
#include <fstream>
#include <functional>
#include <map>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow::detail {
namespace {

using J = json::Value;
using Evaluator = std::function<J(const J&, const std::filesystem::path&)>;

const std::map<std::string, Evaluator>& evaluators() {
    static const std::map<std::string, Evaluator> table{
        {"analytic", [](const J& q, const std::filesystem::path&) { return evaluateAnalyticQuery(q); }},
        {"special_function", [](const J& q, const std::filesystem::path&) { return evaluateSpecialFunctionQuery(q); }},
        {"koopman_spectral", [](const J& q, const std::filesystem::path&) { return evaluateKoopmanSpectralQuery(q); }},
        {"observable", [](const J& q, const std::filesystem::path&) { return evaluateObservableQuery(q); }},
        {"krom_audit", [](const J& q, const std::filesystem::path&) { return evaluateKromAuditQuery(q); }},
        {"periodic_analysis", [](const J& q, const std::filesystem::path&) { return evaluatePeriodicQuery(q); }},
        {"lie_algebra", [](const J& q, const std::filesystem::path&) { return evaluateLieAlgebraQuery(q); }},
        {"observable_closure", [](const J& q, const std::filesystem::path&) { return evaluateCoordinateClosureQuery(q); }},
        {"mathematics", [](const J& q, const std::filesystem::path&) { return dynsyslab::math::evaluateQuery(q); }},
        {"phase_space", [](const J& q, const std::filesystem::path& root) { return evaluatePhaseSpaceQuery(q, root); }},
        {"research", [](const J& q, const std::filesystem::path& root) { return evaluateResearchCatalogueQuery(q, root); }}};
    return table;
}

// The query schema each command checks; a query without "schema" gets its command's.
const std::map<std::string, std::string>& defaultSchemas() {
    static const std::map<std::string, std::string> table{
        {"analytic", "dynsyslab.analytic-query/v1"}, {"special_function", "dynsyslab.special-function-query/v1"},
        {"observable", "dynsyslab.observable-query/v1"}, {"krom_audit", "dynsyslab.krom-audit-query/v1"},
        {"periodic_analysis", "dynsyslab.periodic-query/v1"}, {"phase_space", "dynsyslab.phase-space-query/v1"},
        {"research", "dynsyslab.research-query/v1"}};
    return table;
}

std::string commandOf(const J& job) {
    auto command = job.at("command").string("analytic");
    for (auto& c : command) if (c == '-') c = '_';  // the CLI spelling (koopman-spectral) is accepted too
    if (!evaluators().count(command)) {
        std::string known;
        for (const auto& [name, unused] : evaluators()) { (void)unused; known += (known.empty() ? "" : ", ") + name; }
        throw std::invalid_argument("analytic job command '" + command + "' is not one of: " + known);
    }
    return command;
}

// "outputs" as {NAME: PATH} or [PATH, ...] (the path is the name).
std::vector<std::pair<std::string, std::string>> outputSpecs(const J& job) {
    std::vector<std::pair<std::string, std::string>> out;
    const auto& outputs = job.at("outputs");
    if (outputs.isNull()) return out;
    if (const auto* list = std::get_if<J::Array>(&outputs.storage())) {
        for (const auto& item : *list) out.emplace_back(item.string(), item.string());
    } else if (const auto* named = std::get_if<J::Object>(&outputs.storage())) {
        for (const auto& [name, path] : *named) out.emplace_back(name, path.string());
    } else {
        throw std::invalid_argument("analytic job outputs must be an object of NAME: path or a list of paths");
    }
    for (const auto& [name, path] : out)
        if (name.empty() || path.empty()) throw std::invalid_argument("analytic job outputs need nonempty names and paths");
    return out;
}

void writeDocument(const std::filesystem::path& path, const J& document) {
    (void)dynsyslab::core::prepareOutputFile(path, "analytic result");
    if (!atomicTextFile(path, json::dump(document) + "\n"))
        throw std::runtime_error("unable to write the analytic result " + path.u8string());
}

}  // namespace

J planAnalyticJob(const J& job) {
    const auto command = commandOf(job);
    if (!std::holds_alternative<J::Object>(job.at("query").storage()))
        throw std::invalid_argument("analytic job needs a \"query\" object");
    const auto outputs = outputSpecs(job);
    const auto onError = job.at("on_error").string("fail");
    if (onError != "fail" && onError != "record") throw std::invalid_argument("analytic job on_error is fail or record");
    J::Array names;
    for (const auto& [name, path] : outputs) { (void)path; names.emplace_back(name); }
    return J::Object{{"schema", J("dynsyslab.workflow-plan/v1")}, {"kind", J("analytic")}, {"command", J(command)},
                     {"operation", job.at("query").at("operation")}, {"outputs", J(std::move(names))},
                     {"on_error", J(onError)}, {"result_schema", J("dynsyslab.analytic-result/v1")}};
}

RunResult executeAnalyticJob(const J& job, const std::filesystem::path& archiveRoot, const std::string& inputError) {
    (void)planAnalyticJob(job);
    const auto command = commandOf(job);
    auto query = job.at("query");
    if (query.at("schema").isNull() && defaultSchemas().count(command))
        query.at("schema") = J(defaultSchemas().at(command));
    const auto label = job.at("label").string(query.at("operation").string(command));
    const auto stamp = timestamp();
    J::Object document{{"schema", J("dynsyslab.analytic-result/v1")}, {"label", J(label)}, {"created_utc", J(stamp)},
                       {"command", J(command)}, {"query", query}, {"build", json::parse(dynsyslab::core::buildIdentityJson())}};
    const auto started = std::chrono::steady_clock::now();
    J result;
    std::string error;
    try {
        if (!inputError.empty()) throw std::invalid_argument("the query's inputs are unavailable: " + inputError);
        result = evaluators().at(command)(query, archiveRoot);
    } catch (const std::exception& failure) {
        if (job.at("on_error").string("fail") != "record") throw;
        error = failure.what();
    }
    document["seconds"] = J(std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
    J::Object outputs;
    J::Array missing;
    for (const auto& [name, path] : outputSpecs(job)) {
        J scratch;
        const auto* value = error.empty() ? experiment_detail::findResultPath(result, path, scratch) : nullptr;
        outputs[name] = value ? *value : J();
        if (!value && error.empty()) missing.emplace_back(path);
    }
    document["status"] = J(error.empty() ? "ok" : "failed");
    if (!error.empty()) document["error"] = J(error);
    document["outputs"] = J(std::move(outputs));
    if (!missing.empty()) document["missing_outputs"] = J(std::move(missing));
    document["result"] = std::move(result);
    const auto directory = archiveRoot / L"campaigns" / L"analytic";
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(directory));
    auto path = directory / dynsyslab::core::wide(safeName(label, "analytic") + "__" + stamp + ".analytic.json");
    for (int n = 2; std::filesystem::exists(path); ++n)  // one-second stamps: keep every record
        path = directory / dynsyslab::core::wide(safeName(label, "analytic") + "__" + stamp + "-" + std::to_string(n) + ".analytic.json");
    writeDocument(path, J(std::move(document)));
    std::wstring summary = L"Analytic " + dynsyslab::core::wide(command) + L" query "
        + (error.empty() ? L"completed" : L"failed (recorded): " + dynsyslab::core::wide(error));
    return {"analytic", summary + L"\r\nResult:\r\n" + path.wstring(), {}, path, {}};
}

}  // namespace dynsyslab::workflow::detail
