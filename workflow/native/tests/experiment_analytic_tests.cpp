// Analytic stages and result tables in experiments (EXPERIMENTS.md, "Analytic stages and result
// tables"): a sweep of logistic-map orbit queries over r, a table of their Lyapunov exponents, a
// stage whose query is spliced from an earlier result (${id.result.PATH}), a failed query recorded
// with on_error "record", reuse of an identical analytic stage, and ${solve.archives} feeding a
// postprocess stage after a multi-trajectory solve.
#include <dynsyslab/core/LongPath.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/Experiment.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
namespace core = dynsyslab::core;
namespace json = core::json;
using O = json::Value::Object;
using A = json::Value::Array;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

json::Value readJson(const std::filesystem::path& path) {
    std::ifstream stream(path, std::ios::binary);
    std::stringstream text; text << stream.rdbuf();
    return json::parse(text.str());
}

std::string readText(const std::filesystem::path& path) {
    std::ifstream stream(path, std::ios::binary);
    std::stringstream text; text << stream.rdbuf();
    return text.str();
}

json::Value orbitQuery(json::Value r, json::Value start) {
    return O{{"operation", "interval_map_orbit"}, {"map", O{{"name", "logistic_map"}, {"parameters", O{{"r", r}}}}},
             {"start", start}, {"transient", 100.0}, {"count", 4000.0}, {"recurrence", O{{"size", 50.0}, {"cells", 20.0}}}};
}

json::Value experiment() {
    const json::Value orbit = O{{"kind", "analytic"}, {"query", orbitQuery("${sweep.r}", 0.2)},
        {"outputs", O{{"lyapunov", "lyapunov.mean"}, {"last", "orbit.-1"}, {"samples", "orbit.length"}}}};
    return O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "experiment"}, {"label", "analytic-test"},
        {"reuse_identical_stages", true},
        {"stages", A{
            O{{"id", "grid"}, {"sweep", O{{"variables", O{{"r", A{3.2, 3.5, 3.9}}}}, {"stages", A{O{{"id", "orbit"}, {"job", orbit}}}}}}},
            O{{"id", "lyapunov"}, {"table", O{{"sweep", "grid"}, {"stage", "orbit"}}}},
            O{{"id", "first"}, {"job", O{{"kind", "analytic"}, {"query", orbitQuery(3.9, 0.3)}, {"outputs", A{"orbit.-1"}}}}},
            O{{"id", "chained"}, {"job", O{{"kind", "analytic"}, {"query", orbitQuery(3.9, "${first.result.orbit.-1}")},
                {"outputs", O{{"start", "start"}}}}}},
            O{{"id", "broken"}, {"job", O{{"kind", "analytic"}, {"on_error", "record"},
                {"query", O{{"operation", "no_such_operation"}}}, {"outputs", A{"x"}}}}},
            O{{"id", "picked"}, {"table", O{{"candidates", A{"first", "broken"}},
                {"columns", O{{"lyapunov", "lyapunov.mean"}, {"r", "map.parameters.r"}}}}}},
            O{{"id", "downstream"}, {"job", O{{"kind", "analytic"}, {"on_error", "record"},
                {"query", orbitQuery(3.9, "${broken.result.x}")}}}}}}};
}

}  // namespace

int main() {
    std::filesystem::path root;
    try {
        root = std::filesystem::temp_directory_path()
             / ("dynsyslab-analytic-" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(root);

        // A standalone analytic job plans and runs like any other job.
        const json::Value single = O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "analytic"},
            {"command", "analytic"}, {"query", orbitQuery(3.9, 0.2)}, {"outputs", O{{"lyapunov", "lyapunov.mean"}}}};
        require(dynsyslab::workflow::planJob(single).at("command").string() == "analytic", "analytic plan");
        const auto alone = dynsyslab::workflow::executeJob(single, root);
        const auto record = readJson(alone.manifest);
        require(record.at("schema").string() == "dynsyslab.analytic-result/v1" && record.at("status").string() == "ok",
                "analytic result record");
        require(record.at("outputs").at("lyapunov").number() > 0.3, "the logistic map at r = 3.9 is chaotic");

        const auto plan = dynsyslab::workflow::planExperiment(experiment());
        require(plan.at("stage_count").number() == 9, "three sweep points, two tables and four stages");
        const auto run = dynsyslab::workflow::executeJob(experiment(), root);
        const auto manifest = readJson(run.manifest);
        const auto& stages = manifest.at("stages").array();
        require(stages.size() == 9 && stages[0].at("id").string() == "grid_1_orbit", "sweep stage ids");

        // The table: one row per r, Lyapunov exponent negative in the periodic windows, positive at 3.9.
        const auto& tableStage = stages[3];
        require(tableStage.at("kind").string() == "result_table", "table stage kind");
        const auto table = readJson(std::filesystem::u8path(tableStage.at("manifest").string()));
        require(table.at("schema").string() == "dynsyslab.result-table/v1", "table schema");
        const auto& rows = table.at("rows").array();
        require(rows.size() == 3, "three rows");
        require(rows[0].at("cells").at("lyapunov").number() < 0 && rows[2].at("cells").at("lyapunov").number() > 0.3,
                "Lyapunov exponents by r");
        require(rows[1].at("values").at("r").number() == 3.5 && rows[1].at("cells").at("samples").number() == 4000,
                "row variables and outputs");
        const auto csv = readText(std::filesystem::u8path(table.at("csv").string()));
        require(csv.rfind("row,stage,status,r,last,lyapunov,samples\n", 0) == 0, "CSV header: " + csv.substr(0, 60));
        const auto npz = core::readNpz(std::filesystem::u8path(tableStage.at("archives").array().front().string()));
        require(npz.at("r").doubles().size() == 3 && npz.at("lyapunov").doubles()[2] > 0.3 && npz.contains("row"),
                "table NPZ columns");

        // ${first.result.orbit.-1} became the number the chained query started from.
        const auto first = readJson(std::filesystem::u8path(stages[4].at("manifest").string()));
        const auto chained = readJson(std::filesystem::u8path(stages[5].at("manifest").string()));
        require(chained.at("query").at("start").number() == first.at("outputs").at("orbit.-1").number(),
                "result splicing keeps the JSON number");

        // The failed query is recorded, and the candidate table shows it.
        const auto broken = readJson(std::filesystem::u8path(stages[6].at("manifest").string()));
        require(broken.at("status").string() == "failed" && !broken.at("error").string().empty(), "recorded failure");
        const auto picked = readJson(std::filesystem::u8path(stages[7].at("manifest").string()));
        require(picked.at("rows").array()[0].at("cells").at("r").number() == 3.9
                    && picked.at("rows").array()[1].at("status").string() == "failed", "candidate table");

        // A recording stage whose input is a failed result records that failure instead of stopping.
        const auto downstream = readJson(std::filesystem::u8path(stages[8].at("manifest").string()));
        require(downstream.at("status").string() == "failed"
                    && downstream.at("error").string().find("inputs are unavailable") != std::string::npos,
                "failed input recorded downstream");

        // Rerunning reuses identical analytic stages.
        const auto again = readJson(dynsyslab::workflow::executeJob(experiment(), root).manifest);
        require(again.at("stages").array()[0].at("reused").boolean(), "identical analytic stage reused");

        // Reference errors are reported at plan time.
        bool rejected = false;
        try {
            (void)dynsyslab::workflow::planExperiment(O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "experiment"},
                {"stages", A{O{{"id", "a"}, {"job", O{{"kind", "analytic"}, {"query", orbitQuery("${later.result.x}", 0.2)}}}},
                             O{{"id", "later"}, {"job", single}}}}});
        } catch (const std::exception&) { rejected = true; }
        require(rejected, "forward result reference rejected");

        // ${solve.archives} as an entry of "sources" is spliced into the list (2026-12-02 it was nested
        // and the postprocess stage failed with "no archive path was given").
        const auto solve = json::parse(R"({"kind":"solve","system":{"name":"duffing","parameters":{"alpha":-1,"beta":1,"delta":0.2}},
          "time":{"start":0,"stop":1,"output_step":0.01},
          "initial_conditions":{"mode":"explicit","count":3,"clusters":1,"values":[[1.0,0.0],[0.5,0.0],[-1.0,0.2]]},
          "solver":{"method":"RK45","rtol":1e-8,"atol":1e-10},"archive":{"enabled":true}})");
        const json::Value spliced = O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "experiment"}, {"label", "splice-test"},
            {"stages", A{O{{"id", "solve"}, {"job", solve}},
                         O{{"id", "reduce"}, {"job", O{{"kind", "postprocess"}, {"sources", A{"${solve.archives}"}},
                             {"methods", A{O{{"name", "svd"}, {"settings", O{{"rank", 2.0}}}}}}}}}}}};
        const auto splicedRun = readJson(dynsyslab::workflow::executeJob(spliced, root).manifest);
        const auto& solved = splicedRun.at("stages").array()[0].at("archives").array();
        const auto& sources = splicedRun.at("stages").array()[1].at("job").at("sources").array();
        require(!solved.empty() && sources.size() == solved.size(), "[${solve.archives}] is spliced into the list of solve archives");

        // The same experiment in an archive so deep that its files lie beyond Windows' 260 characters. The folder itself is
        // 215 characters whatever the temporary folder is: SQLite opens its databases without the extended form.
        const auto shallow = root / std::string(60, 'd');
        const auto length = shallow.wstring().size() + 1;
        require(length < 214, "the temporary folder leaves room for a deep archive");
        const auto deep = shallow / std::string(215 - length, 'e');
        std::filesystem::create_directories(deep);
        json::Value reusing = spliced; reusing.at("reuse_identical_stages") = json::Value(true);
        const auto far = dynsyslab::workflow::executeJob(reusing, deep).manifest;
        require(core::json::load(far.wstring()).at("stages").array().size() == 2, "experiment in a deep archive");
        require(core::json::load(dynsyslab::workflow::executeJob(reusing, deep).manifest.wstring()).at("stages").array()[0].at("reused").boolean(),
                "stage of a deep archive reused");

        std::error_code ignored; std::filesystem::remove_all(core::extendedLengthPath(root), ignored);
        std::cout << "experiment analytic tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "experiment analytic tests failed: " << error.what() << '\n';
        std::cerr << "archive root kept: " << root.u8string() << '\n';
        return 1;
    }
}
