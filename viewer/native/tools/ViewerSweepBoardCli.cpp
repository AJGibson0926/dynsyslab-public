// `DynSysLabViewerCli sweep-board STATUS.json [--all]`: the Viewer's job board as JSON
// (dynsyslab.viewer.sweep-board/v1), so an agent reads what the GUI shows without it: per running sweep
// its overall %, ETA, planned range and status, and per running chunk its range, %, ETA, worker, host
// (empty: this machine) and failure text. --all covers every sweep under the status file's archive
// root with the same first axis, as the composite view does. Read-only: only status files are read.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "../src/SweepActivity.hpp"
#include "../src/SweepBoard.hpp"

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <iostream>
#include <string>

namespace json = dynsyslab::core::json;

namespace {
json::Value number(double value) { return value >= 0 || value < 0 ? json::Value(value) : json::Value(); }
}

int viewerSweepBoardCommand(int argc, wchar_t** argv) {
    if (argc < 3) { std::cerr << "sweep-board requires a sweep status.json\n"; return 2; }
    const bool all = argc > 3 && std::wstring(argv[3]) == L"--all";
    try {
        const auto status = json::load(std::filesystem::path(argv[2]).wstring());
        const auto root = std::filesystem::u8path(status.at("archive_root").string());
        dsl::Figure figure;
        dsl::addSweepActivity(figure, status, root, all);
        json::Value::Array runs;
        for (const auto& run : figure.sweep().sweepRuns) {
            json::Value::Array chunks;
            for (const auto& job : figure.sweep().sweepJobs) {
                if (job.sweepId != run.sweepId) continue;
                chunks.emplace_back(json::Value::Object{{"x0", job.x0}, {"x1", job.x1}, {"fraction", job.fraction},
                    {"eta_seconds", number(job.eta)}, {"worker", job.worker}, {"host", job.host}, {"alive", job.alive},
                    {"failed", job.failed}, {"status", job.status}});
            }
            runs.emplace_back(json::Value::Object{{"label", run.label}, {"fraction", run.fraction},
                {"eta_seconds", number(run.eta)}, {"x0", run.x0}, {"x1", run.x1}, {"status", run.status},
                {"chunk_count", static_cast<double>(run.chunks)}, {"worker_count", static_cast<double>(run.workers)},
                {"chunks", json::Value(chunks)}});
        }
        std::cout << json::dump(json::Value::Object{{"schema", "dynsyslab.viewer.sweep-board/v1"},
            {"summary", runs.empty() ? std::string() : dsl::sweepboard::runSummary(figure.sweep().sweepRuns, figure.sweep().sweepJobs.size())},
            {"hosts", dsl::sweepboard::hostsSummary(figure.sweep().sweepJobs)}, {"runs", json::Value(runs)}}) << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "sweep-board: " << error.what() << '\n';
        return 1;
    }
}
