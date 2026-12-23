// Result tables (ExperimentStages.hpp, EXPERIMENTS.md "Analytic stages and result tables"): one row
// per sweep point (or listed stage), the point's variables and the stage's scalar results, written as
// JSON (dynsyslab.result-table/v1), CSV and a figure-kind NPZ the Viewer's time-series view plots.
#include <dynsyslab/core/LongPath.hpp>
#include "ExperimentStages.hpp"
#include "ExperimentJson.hpp"
#include "ObjectPublishing.hpp"
#include "ResultPath.hpp"
#include "WorkflowSupport.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/OutputPath.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::workflow::experiment_detail {
namespace {

using J = json::Value;

bool numeric(const J& value) {
    return std::holds_alternative<double>(value.storage()) || std::holds_alternative<bool>(value.storage());
}
double asNumber(const J& value) {
    if (const auto* x = std::get_if<double>(&value.storage())) return *x;
    if (const auto* b = std::get_if<bool>(&value.storage())) return *b ? 1.0 : 0.0;
    return std::numeric_limits<double>::quiet_NaN();
}

std::string csvCell(const J& value) {
    if (value.isNull()) return "";
    if (const auto* x = std::get_if<double>(&value.storage())) {
        std::ostringstream text; text.precision(17); text << *x; return text.str();
    }
    const auto text = std::holds_alternative<std::string>(value.storage()) ? value.string() : json::dump(value);
    if (text.find_first_of(",\"\n\r") == std::string::npos) return text;
    std::string quoted = "\"";
    for (const auto c : text) { if (c == '"') quoted += '"'; quoted += c; }
    return quoted + "\"";
}

// Object-valued sweep variables (one point = one set-up) become dotted columns: case.degree, case.terms.
void flatten(const J& value, const std::string& prefix, J::Object& out) {
    if (const auto* fields = std::get_if<J::Object>(&value.storage()); fields && !fields->empty()) {
        for (const auto& [key, item] : *fields) flatten(item, prefix.empty() ? key : prefix + "." + key, out);
        return;
    }
    if (!prefix.empty()) out[prefix] = value;
}

void writeText(const std::filesystem::path& path, const std::string& text, const char* what) {
    (void)dynsyslab::core::prepareOutputFile(path, what);
    if (!detail::atomicTextFile(path, text)) throw std::runtime_error(std::string("unable to write the ") + what);
}

}  // namespace

StageResult loadStageResult(const std::filesystem::path& path) {
    StageResult out;
    if (path.extension() == L".json") {
        const auto document = readJson(path);
        if (document.at("schema").string() == "dynsyslab.analytic-result/v1") {
            out.base = document.at("result");
            out.outputs = document.at("outputs");
            out.status = document.at("status").string("ok");
            out.error = document.at("error").string();
            return out;
        }
        out.base = document;
    } else {
        out.base = json::parse(dynsyslab::core::readNpzIndex(path).metadataJson);
    }
    out.status = "ok";
    return out;
}

J tableStageJob(const std::string& id, const J& spec, const J::Object& sweeps, const std::string& label) {
    J::Array rows;
    const auto from = spec.at("sweep").string();
    if (!from.empty()) {
        const auto found = sweeps.find(from);
        if (found == sweeps.end()) throw std::invalid_argument("table '" + id + "' names unknown or later sweep " + from);
        const auto inner = spec.at("stage").string();
        for (const auto& point : found->second.at("points").array()) {
            const auto member = point.at("stages").at(inner).string();
            if (member.empty()) throw std::invalid_argument("table '" + id + "': sweep " + from + " has no stage " + inner);
            rows.push_back(J::Object{{"stage", J(member)}, {"values", point.at("values")}, {"result", J("${" + member + ".result}")}});
        }
    } else {
        for (const auto& member : spec.at("candidates").array())
            rows.push_back(J::Object{{"stage", member}, {"values", J()}, {"result", J("${" + member.string() + ".result}")}});
    }
    if (rows.empty()) throw std::invalid_argument("table '" + id + "' has no rows (give a sweep and stage, or candidates)");
    return J::Object{{"schema", J("dynsyslab.compute-job/v1")}, {"kind", J("result_table")}, {"label", J(label + " / " + id)},
                     {"columns", spec.at("columns")}, {"rows", J(std::move(rows))}};
}

RunResult runResultTable(const J& job, const std::filesystem::path& archiveRoot, const std::filesystem::path& stem) {
    // Columns: the listed {NAME: path} (or [path]) into each row's result, else each row's named outputs.
    std::vector<std::pair<std::string, std::string>> listed;
    if (const auto* list = std::get_if<J::Array>(&job.at("columns").storage()))
        for (const auto& item : *list) listed.emplace_back(item.string(), item.string());
    else for (const auto& [name, path] : job.at("columns").object()) listed.emplace_back(name, path.string());
    std::vector<std::string> variables, columns;
    auto remember = [](std::vector<std::string>& names, const std::string& name) {
        if (std::find(names.begin(), names.end(), name) == names.end()) names.push_back(name);
    };
    for (const auto& [name, path] : listed) { (void)path; remember(columns, name); }
    J::Array rows;
    for (const auto& row : job.at("rows").array()) {
        const auto result = loadStageResult(std::filesystem::u8path(row.at("result").string()));
        J::Object cells;
        if (!listed.empty()) {
            for (const auto& [name, path] : listed) {
                J scratch;
                const auto* value = findResultPath(result.base, path, scratch);
                cells[name] = value ? *value : J();
            }
        } else {
            for (const auto& [name, value] : result.outputs.object()) { remember(columns, name); cells[name] = value; }
        }
        J::Object values;
        flatten(row.at("values"), {}, values);
        for (const auto& [name, value] : values) { (void)value; remember(variables, name); }
        J::Object entry{{"stage", row.at("stage")}, {"values", J(std::move(values))}, {"cells", J(std::move(cells))},
                        {"status", J(result.status)}, {"result", row.at("result")}};
        if (!result.error.empty()) entry["error"] = J(result.error);
        rows.push_back(J(std::move(entry)));
    }
    J::Array variableNames, columnNames;
    for (const auto& name : variables) variableNames.emplace_back(name);
    for (const auto& name : columns) columnNames.emplace_back(name);
    const auto label = job.at("label").string("result-table");

    // CSV: row, stage, status, the variables, the columns (arrays and objects as JSON text).
    std::string csv = "row,stage,status";
    for (const auto& name : variables) csv += "," + csvCell(J(name));
    for (const auto& name : columns) csv += "," + csvCell(J(name));
    csv += "\n";
    for (std::size_t k = 0; k < rows.size(); ++k) {
        const auto& row = rows[k];
        csv += std::to_string(k + 1) + "," + csvCell(row.at("stage")) + "," + csvCell(row.at("status"));
        for (const auto& name : variables) csv += "," + csvCell(row.at("values").at(name));
        for (const auto& name : columns) csv += "," + csvCell(row.at("cells").at(name));
        csv += "\n";
    }

    // NPZ (figure kind): "row" 1..n as the clock, then every variable or column whose cells are numbers
    // (null as NaN). Others are listed as not plotted.
    dynsyslab::core::NpzRecord table;
    std::vector<double> index;
    for (std::size_t k = 0; k < rows.size(); ++k) index.push_back(double(k + 1));
    table.arrays["row"] = dynsyslab::core::NpyArray::fromDoubles({rows.size()}, index);
    J::Array plotted, skipped;
    auto addColumn = [&](const std::string& name, const char* section) {
        std::vector<double> values;
        bool usable = false;
        for (const auto& row : rows) {
            const auto& cell = row.at(section).at(name);
            if (!cell.isNull() && !numeric(cell)) { usable = false; values.clear(); break; }
            usable = usable || !cell.isNull();
            values.push_back(asNumber(cell));
        }
        if (!usable || name == "row" || name == "metadata_json" || table.arrays.count(name)) { skipped.emplace_back(name); return; }
        table.arrays[name] = dynsyslab::core::NpyArray::fromDoubles({values.size()}, values);
        plotted.emplace_back(name);
    };
    for (const auto& name : variables) addColumn(name, "values");
    for (const auto& name : columns) addColumn(name, "cells");

    const auto jsonPath = std::filesystem::path(stem.wstring() + L".table.json");
    const auto csvPath = std::filesystem::path(stem.wstring() + L".table.csv");
    const auto folder = postprocess_detail::kindFolder(archiveRoot, dynsyslab::core::object_kind::figure);
    std::filesystem::create_directories(dynsyslab::core::extendedLengthPath(folder));
    const auto npzPath = folder / (stem.filename().wstring() + L".table.npz");
    const J document = J::Object{{"schema", J("dynsyslab.result-table/v1")}, {"label", J(label)},
        {"variables", J(variableNames)}, {"columns", J(columnNames)}, {"plotted", J(plotted)}, {"not_plotted", J(skipped)},
        {"rows", J(rows)}, {"csv", J(csvPath.generic_u8string())}, {"npz", J(npzPath.generic_u8string())}};
    table.arrays["metadata_json"] = dynsyslab::core::NpyArray::fromString(json::dump(J::Object{
        {"schema", J("dynsyslab.derived/v1")}, {"method", J("result_table")}, {"label", J(label)},
        {"table", J(jsonPath.generic_u8string())}, {"variables", J(variableNames)}, {"columns", J(columnNames)},
        {"plotted", J(plotted)}}));
    postprocess_detail::stampDataObject(table, dynsyslab::core::object_kind::figure, "result-table", {});
    writeText(jsonPath, json::dump(document) + "\n", "result table");
    writeText(csvPath, csv, "result table CSV");
    (void)dynsyslab::core::prepareOutputFile(npzPath, "result table archive");
    dynsyslab::core::writeNpzAtomic(npzPath, table);
    RunResult run{"result_table", L"Result table of " + std::to_wstring(rows.size()) + L" rows:\r\n" + jsonPath.wstring()
                  + L"\r\n" + csvPath.wstring(), {npzPath}, jsonPath, {"result_table"}};
    return run;
}

}  // namespace dynsyslab::workflow::experiment_detail
