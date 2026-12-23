// Live sweep view (SweepPayload.hpp): a status file and two chunk archives become one bifurcation
// page per value of the second axis; the catalog lists the sweep; the SVG renders.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "../src/DocumentPayload.hpp"
#include "../src/PlotSvg.hpp"
#include "../src/SweepActivity.hpp"
#include "../src/Sweep3D.hpp"
#include "../src/SweepBoard.hpp"
#include "../src/SweepColouring.hpp"
#include "../src/SweepPayload.hpp"
#include "../src/SweepPlot.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"
#include "dynsyslab_viewer/Backend.hpp"

#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>

#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
namespace fs = std::filesystem;
namespace json = dynsyslab::core::json;
void require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }

// Points (a, b) for a in {1, 2}, b in {10, 20}; two samples per orbit, value a + b / 100 (start 0)
// or a + b / 100 + 1 (start 1, at point 0 only).
void writeChunk(const fs::path& folder, std::size_t first) {
    dynsyslab::core::SweepChunkRecord record;
    record.sweepId = "sweep-test"; record.firstPoint = first; record.pointCount = 2; record.axisCount = 2;
    record.dimension = 1;
    for (std::size_t point = first; point < first + 2; ++point) {
        const double a = 1.0 + static_cast<double>(point % 2), b = 10.0 * static_cast<double>(1 + point / 2);
        for (std::size_t start = 0; start < (point == 0 ? 2u : 1u); ++start) {
            const double row = static_cast<double>(record.orbitCount());
            record.orbitPoints.push_back(static_cast<double>(point));
            record.orbitStarts.push_back(static_cast<double>(start));
            record.orbitCoordinates.insert(record.orbitCoordinates.end(), {a, b});
            record.initialStates.push_back(0.0); record.finalStates.push_back(0.0); record.sampleCounts.push_back(2.0);
            for (int sample = 0; sample < 2; ++sample) {
                record.sampleOrbits.push_back(row);
                record.sampleTimes.push_back(sample);
                record.sampleStates.push_back(a + b / 100.0 + static_cast<double>(start));
                record.values.push_back(a + b / 100.0 + static_cast<double>(start));
            }
        }
    }
    record.metadata = json::Value::Object{{"sweep_id", "sweep-test"}};
    dynsyslab::core::writeSweepChunk(folder / "chunks" / dynsyslab::core::sweepChunkFileName(first, first + 1), record);
}

}  // namespace

int main() {
    const auto root = fs::temp_directory_path() / ("dynsyslab-sweep-payload-test-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::error_code ignored;
    fs::remove_all(root, ignored);
    try {
        const auto folder = dynsyslab::core::sweepDirectory(root, "sweep-test");
        writeChunk(folder, 0);
        writeChunk(folder, 2);
        auto status = json::parse(R"({"schema":"dynsyslab.sweep-status/v1","sweep_id":"sweep-test","label":"demo","system":"nonlinear_pendulum",
          "state":"running","update_counter":3,"last_update_utc":"2026-12-10T12:00:00Z","eta_seconds":90,
          "points":{"total":6,"done":4},"workers":[{"job_id":"j","worker":"w","host":"h","alive":true,"chunk":[4,5],
          "points_done":1,"point_count":2,"current_point_fraction":0.5}],"results":["chunks/points-000000-000001.npz","chunks/points-000002-000003.npz"],
          "sweep":{"sampling":"stroboscopic","value_label":"theta",
                   "axes":[{"label":"gamma","points":2,"first":1,"last":2},{"label":"damping","points":3}]}})");
        const auto path = dynsyslab::core::sweepStatusPath(root, "sweep-test");
        std::ofstream(path, std::ios::binary) << json::dump(status);
        require(dsl::isDocumentPayloadFile(path), "status file recognized");
        const auto payload = dsl::buildDocumentPayload(path, "sweep_bifurcation");
        require(payload.view == "sweep_bifurcation" && payload.figures.size() == 2 && payload.pageLabels.size() == 2,
                "one page per value of the second axis");
        const auto& trace = payload.figures[0].traces.at(0);
        require(trace.marker && trace.x.size() == 4 && trace.x[0] == 1.0 && trace.y[0] == 1.1, "samples plotted");
        require(payload.figures[0].xLabel == "gamma" && payload.figures[0].yLabel == "theta", "axis labels");
        require(payload.figures[1].dashboardPage == 1 && payload.figures[0].title.find("running 4/6, ETA 1 min 30 s") != std::string::npos && trace.lineStyle == "none",
                "progress note");
        dsl::Catalog catalog;
        const int index = dsl::addDocument(catalog, path);
        require(index == 0 && catalog.items[0].kind == "sweep" && catalog.items[0].views.front() == "sweep_composite",
                "catalog item");
        require(catalog.items[0].category == "Bifurcations" && catalog.items[0].label == "Pendulum",
            "the tree labels the composite by system");
        {
            auto other = status;
            other.at("sweep_id") = "pendulum-second";
            other.at("points").at("done") = 2.0;
            const auto second = dynsyslab::core::sweepStatusPath(root, "pendulum-second");
            fs::create_directories(second.parent_path());
            std::ofstream(second, std::ios::binary) << json::dump(other);
            other.at("sweep_id") = "duffing-first";
            other.at("system") = "duffing";
            const auto duffing = dynsyslab::core::sweepStatusPath(root, "duffing-first");
            fs::create_directories(duffing.parent_path());
            std::ofstream(duffing, std::ios::binary) << json::dump(other);

            const auto hierarchy = root / "hierarchies" / "chunk.json";
            fs::create_directories(hierarchy.parent_path());
            std::ofstream(hierarchy, std::ios::binary) << R"({"schema":"dynsyslab.hierarchy/v2","id":"chunk-intermediate","campaign_id":"sweep-test","label":"Chunk intermediate","systems":[]})";
            const auto preview = root / "hierarchies" / "sweep-point-trajectory__fixture.hierarchy.json";
            std::ofstream(preview, std::ios::binary) << R"({"schema":"dynsyslab.hierarchy/v2","id":"point-cache","label":"sweep-point-trajectory","systems":[{"id":"preview-system","clusters":[{"id":"preview-cluster","trajectories":[{"id":"preview-ic","solution_archive":"solutions/sweep-point-trajectory__fixture.npz"}]}]}]})";
            const auto solution = root / "solutions" / "sweep-point-trajectory__fixture.npz";
            fs::create_directories(solution.parent_path());
            fs::copy_file(folder / "chunks" / "points-000000-000001.npz", solution);
            dsl::BackendConfig config;
            config.projectRoot = config.archiveRoot = root;
            config.cache = root / "cache";
            const auto grouped = dsl::Backend(config).loadCatalog();
            require(grouped.items.size() == 2, "two system entries and no sweep jobs, chunks or point previews");
            for (const auto& item : grouped.items) {
                require(item.category == "Bifurcations" && item.views.front() == "sweep_composite",
                    "system entries open the combined diagram");
                require(item.label == "Pendulum" || item.label == "Duffing", "use only the system name in the tree");
                if (item.label == "Pendulum")
                    require(fs::equivalent(fs::u8path(item.source), path), "the fuller sheet anchors the Pendulum composite");
            }
            require(dsl::addDocument(catalog, second) == index && catalog.items.size() == 1
                && fs::equivalent(fs::u8path(catalog.items.front().source), second),
                "an explicit sweep link opens its sheet in the existing system entry");
            fs::remove(second);
            fs::remove(duffing);
            fs::remove(hierarchy);
            fs::remove(preview);
            fs::remove(solution);
        }
        require(dsl::payloadSvg(payload, 1, 900, 600).find("<svg") != std::string::npos, "SVG renders");
        // Several starts: one colour each in the fixed palette order, legend below; or all in one colour.
        const auto& page0 = payload.figures[0];
        require(page0.traces.size() == 2 && page0.traces[1].x.size() == 2 && page0.traces[1].y[0] == 2.1
                && page0.traces[0].color == dsl::sweepPalette()[0] && page0.traces[1].color == dsl::sweepPalette()[1]
                && page0.traces[1].label == "start 1" && page0.legendPlacement == "bottom", "coloured by start");
        const auto mono = dsl::buildDocumentPayload(path, "sweep_bifurcation_mono");
        require(mono.figures[0].traces.size() == 1 && mono.figures[0].traces[0].x.size() == 6
                && mono.figures[0].legendPlacement == "none", "one colour");
        // Live refresh: a rewrite with a higher update_counter (and only that) triggers a reload.
        dsl::SweepRefresh refresh;
        require(dsl::sweepUpdateCounter(path).value_or(-1) == 3.0, "counter read");
        require(!refresh.observe(path.u8string(), 3.0), "first sight only records");
        require(!refresh.observe(path.u8string(), *dsl::sweepUpdateCounter(path)), "unchanged counter: no reload");
        status.at("update_counter") = 4.0;
        std::ofstream(path, std::ios::binary | std::ios::trunc) << json::dump(status);
        require(refresh.observe(path.u8string(), *dsl::sweepUpdateCounter(path)), "risen counter: reload");
        require(!refresh.observe(path.u8string(), 4.0), "reloaded once");
        require(refresh.due(100, 50, 0.25, 60), "the first redraw at once");
        require(!refresh.due(105, 52, 0.25, 60) && refresh.due(108, 52, 0.25, 60), "two seconds of work: eight between redraws");
        require(!refresh.due(160, 152, 0.25, 60) && refresh.due(168, 152, 0.25, 60), "never longer than a minute");
        require(!refresh.observe("other/status.json", 9.0), "another sweep starts over");
        require(refresh.due(169, 160, 0.25, 60), "whose first redraw does not wait");
        require(!dsl::sweepUpdateCounter(root / "missing.json"), "unreadable file waits");
        // Composite: orbits of another settings group of the same problem (another start) join, one colour per sweep,
        // named by the sweep's label; a group of another problem (other system parameters) stays out.
        {
            const auto database = root / "job_manager" / "state.sqlite";
            fs::create_directories(database.parent_path());
            dynsyslab::core::SweepPointIndex store(database);
            // A and B differ in start, time, solver and the swept amplitude's base value (older store
            // entries kept it); C has other damping.
            const auto group = [](const char* amplitude, const char* damping, const char* rest) {
                return std::string(R"({"system":{"name":"pendulum","driver":{"amplitude":)") + amplitude
                    + R"(},"parameters":{"damping":)" + damping
                    + R"(}},"axes":[["system.driver.amplitude",2.25]],"section":{"sampling":"stroboscopic","cycles_per_block":256})"
                    + rest + "}";
            };
            store.recordSettings("A", "pendulum", group("2.385", "0.75", R"(,"initial_conditions":{"values":[[0,0]]},"time":{"retained_cycles":128})"));
            store.recordSettings("B", "pendulum", group("2.3849999999999998", "0.75", R"(,"initial_conditions":{"values":[[1,0]]},"time":{"retained_cycles":1024},"solver":{"rtol":1e-8})"));
            store.recordSettings("C", "pendulum", group("null", "0.5", ""));
            const auto chunk = fs::relative(folder / "chunks" / dynsyslab::core::sweepChunkFileName(0, 1), root).generic_u8string();
            auto orbit = [&](std::string key, std::string settings, std::size_t row, std::string sweep, std::string when) {
                dynsyslab::core::SweepPointRecord r;
                r.orbitKey = std::move(key); r.settingsKey = std::move(settings); r.chunkPath = chunk; r.orbitRow = row;
                r.sweepId = std::move(sweep); r.createdUtc = std::move(when); r.coordinatesJson = "[1,10]"; r.sampleCount = 2;
                return r;
            };
            store.record({orbit("o1", "A", 0, "sweep-test", "20261210T100000Z"), orbit("o2", "A", 2, "sweep-test", "20261210T100001Z"),
                          orbit("o3", "B", 1, "sweep-other", "2026-12-10T11:00:00Z"), orbit("o4", "C", 1, "sweep-far", "2026-12-10T09:00:00Z")});
            auto composite = status;
            composite.object()["archive_root"] = root.generic_u8string();
            composite.object()["sweep"].object()["settings_key"] = "A";
            const auto shown = dsl::buildSweepPayload(composite, path.u8string(), "sweep_composite");
            const auto& c0 = shown.figures.at(0);
            require(shown.view == "sweep_composite" && c0.traces.size() == 2 && c0.traces[0].label == "demo"
                    && c0.traces[1].label == "sweep-other" && c0.traces[1].color == dsl::sweepPalette()[1]
                    && c0.traces[0].x.size() == 4 && c0.traces[1].x.size() == 2,
                    "composite preserves chronological colours across timestamp formats");
            require(c0.kind == "sweep_bifurcation" && c0.title.find("All sweeps of this problem") == 0, "composite title");
        }
        {
            using namespace dynsyslab::core;
            const auto sheetsRoot = root / "sheet-pages";
            const auto database = sheetsRoot / "job_manager" / "state.sqlite";
            fs::create_directories(database.parent_path());
            SweepPointIndex index(database);
            CampaignRegistry campaigns(database);
            const auto statusFor = [&](const char* id, double damping, double frequency, double counter, bool published) {
                auto document = json::parse(R"({"sweep":{"sampling":"stroboscopic","value_component":0,
                    "axes":[{"path":"system.driver.amplitude","scale":2.25,"points":10,"first":1,"last":1.5}]},
                    "points":{"done":0,"total":10},"state":"queued"})");
                document.at("sweep_id") = id;
                document.at("label") = id;
                document.at("update_counter") = counter;
                document.at("archive_root") = sheetsRoot.u8string();
                document.at("sweep").at("settings_key") = id;
                auto settings = json::parse(R"({"system":{"name":"nonlinear_pendulum",
                    "parameters":{"damping_n_m_s":0.75,"length_m":1,"mass_kg":1},
                    "driver":{"frequency_hz":0.16,"phase_rad":0,"amplitude":2.25}},
                    "section":{"sampling":"stroboscopic"},"axes":[["system.driver.amplitude",2.25]]})");
                settings.at("system").at("parameters").at("damping_n_m_s") = damping;
                settings.at("system").at("driver").at("frequency_hz") = frequency;
                if (published) index.recordSettings(id, "nonlinear_pendulum", json::dump(settings));
                else campaigns.registerPlan({id,id,"bifurcation_sweep",10,json::dump(settings),{}});
                const auto path = sweepStatusPath(sheetsRoot, id);
                fs::create_directories(path.parent_path());
                std::ofstream(path, std::ios::binary) << json::dump(document);
                return document;
            };
            const auto anchor = statusFor("anchor", 0.75, 0.16, 11, true);
            statusFor("same-sheet", 0.75, 0.16, 5, true);
            statusFor("other-damping", 0.60, 0.16, 19, false);
            statusFor("other-frequency", 0.75, 0.15, 21, true);
            statusFor("both-different", 0.66, 0.17, 32, true);
            const auto sheets = dsl::readSweepSheetCatalog(sheetsRoot, anchor);
            require(sheets.axes.size() == 2 && sheets.axes[0].choices.size() == 2
                && sheets.axes[0].choices[0].source == sweepStatusPath(sheetsRoot, "other-damping")
                && sheets.axes[1].choices.size() == 2 && sheets.axes[1].choices[0].value == 0.15,
                "2D pages vary one fixed parameter and include queued sheets");
            require(sheets.currentSweepIds == std::set<std::string>{"anchor", "same-sheet"},
                "job eligibility follows the fixed-parameter sheet");
            dsl::Figure sheetActivity;
            dsl::addSweepActivity(sheetActivity, anchor, sheetsRoot, true, "HERE", &sheets);
            require(sheetActivity.sweep().sweepRuns.size() == 2, "job board excludes other sheets");
            require(dsl::sweepGroupCounter(sweepStatusPath(sheetsRoot, "anchor"), &sheets).value_or(0) == 16,
                "a publication on an inactive sheet does not invalidate the current sheet");
        }
        require(dsl::sweepColor(0) == dsl::sweepPalette()[0] && dsl::sweepColor(8) != dsl::sweepColor(0)
                && dsl::sweepColor(16) != dsl::sweepColor(8) && dsl::sweepColor(8).size() == 7, "distinct colours past 8");
        {
            using namespace dynsyslab::core;
            std::vector<dsl::SweepOrbitRef> refs;
            const auto addLabels = [&](const std::string& key, const std::string& chain,
                                       double center, double first, std::size_t count) {
                SweepOrbitLabels sidecar;
                sidecar.source = key;
                sidecar.dimension = 1;
                for (std::size_t row = 0; row < count; ++row) {
                    SweepOrbitLabel point;
                    point.row = row;
                    point.coordinate = first + 0.1 * row;
                    point.bands = point.period = 1;
                    point.centroids = {center};
                    point.diameter = 0.1;
                    refs.push_back({key, row, chain, point.coordinate});
                    sidecar.orbits.push_back(std::move(point));
                }
                const auto sidecarPath = sweepLabelsPath(root, key);
                fs::create_directories(sidecarPath.parent_path());
                writeSweepLabels(sidecarPath, sidecar);
            };
            addLabels("branch-a.npz", "a", -0.6, 0.3, 4);
            addLabels("branch-b.npz", "b", 0.6, 0.3, 3);
            const auto readHues = [&] {
                std::vector<dsl::SweepFigure::SweepMode> modes(1);
                const auto colours = dsl::colourSweepOrbits(root, refs, modes);
                const auto& hues = modes[dsl::kModeAttractor].colors;
                require(colours[0].attractor > 1 && colours[4].attractor > 1, "both attractors were classified");
                return std::pair{hues.at(colours[0].attractor), hues.at(colours[4].attractor)};
            };
            {   // The background pass starts from an empty list: every mode still lands in its own place.
                std::vector<dsl::SweepFigure::SweepMode> modes, quick;
                const auto first = dsl::colourSweepOrbits(root, refs, quick, false);
                const auto colours = dsl::colourSweepOrbits(root, refs, modes);
                require(quick.size() == 5 && quick[4].name == "Ergodic component" && quick[4].labels.size() == 1
                        && first[4].attractor == colours[4].attractor && quick[3].colors == modes[3].colors, "the quick pass: four modes and a placeholder");
                std::vector<std::string> names;
                for (const auto& mode : modes) names.push_back(mode.name);
                require(names == std::vector<std::string>{"Address", "Band count", "Slowest resonance", "Attractor identity", "Ergodic component"},
                        "five modes, in order, from an empty list");
                require(modes[3].colors.size() > colours[0].attractor && modes[3].labels.size() == modes[3].colors.size(), "identity colours kept");
            }
            const auto original = readHues();
            require(original.first != original.second, "coexisting attractors use distinct hues");
            addLabels("branch-b-later.npz", "b", 0.6, 0.65, 3);
            require(readHues() == original, "changing the relative sizes of two attractors preserves their hues");
        }
        // Labels: Greek names become italic letters, parentheticals stay upright, TeX is kept; true minus signs.
        require(dsl::sweepMathLabel("gamma") == R"(\mathit{\gamma})", "gamma");
        require(dsl::sweepMathLabel("theta (wrapped)") == R"(\mathit{\theta} \text{(wrapped)})", "theta (wrapped)");
        require(dsl::sweepMathLabel("drive amplitude") == R"(\text{drive} \text{amplitude})", "words upright");
        require(dsl::sweepMathLabel(R"($\omega$ (rad/s))") == R"($\omega$ (rad/s))", "TeX kept");
        require(dsl::sweepMathSymbol("theta (wrapped)") == R"(\mathit{\theta})", "symbol");
        require(dsl::sweepNumberText(-0.5, 2) == L"\u22120.50" && dsl::sweepNumberText(-0.0001, 2) == L"0.00", "minus sign");
        require(dsl::sweepCountText(364464) == L"364,464" && dsl::sweepCountText(12) == L"12", "thousands");
        // The sweep plot: nice ticks, home view around the data, points counted in view, live update keeps the view.
        require(dsl::SweepPlot::niceStep(0.244, 5) == 0.05 && dsl::SweepPlot::niceStep(6.38, 8) == 1.0
                && dsl::SweepPlot::decimals(0.05) == 2 && dsl::SweepPlot::decimals(1.0) == 0, "nice ticks");
        dsl::SweepPlot plot;
        plot.load(page0, "s|v");
        require(plot.sampleCount() == 6 && plot.pointsInView() == 6 && plot.home().x0 < 1.0 && plot.home().x1 > 2.0, "home view");
        require(page0.sweep().sweepModes.size() == 6 && page0.sweep().sweepModes[0].name == "Sweep" && plot.modeCount() == 6, "six colour modes");
        require(page0.sweep().sweepModes[5].name == "Ergodic component" && page0.sweep().sweepModes[5].labels[0] == "No ergodic averages yet"
                && page0.sweep().sweepModes[5].key.back().text.rfind("0 / ", 0) == 0, "without sidecars no orbit has an ergodic label");
        // Running chunks: the range of points 4-5 (gamma 1 and 2) as a strip, three quarters done.
        require(page0.sweep().sweepJobs.size() == 1 && page0.sweep().sweepJobs[0].x0 == 0.5 && page0.sweep().sweepJobs[0].x1 == 2.5
                && page0.sweep().sweepJobs[0].fraction == 0.75 && page0.sweep().sweepRuns.size() == 1 && page0.sweep().sweepRuns[0].label == "demo"
                && page0.sweep().sweepRuns[0].chunks == 1 && page0.sweep().sweepRuns[0].workers == 1, "running chunk strip and run indicator");
        require(page0.sweep().sweepRuns[0].x0 == 0.5 && page0.sweep().sweepRuns[0].x1 == 2.5 && !page0.sweep().sweepJobs[0].failed, "planned range, healthy");
        {
            auto reversed = status;
            auto& axis = reversed.at("sweep").at("axes").array().front();
            axis.at("first") = 2.0;
            axis.at("last") = 1.0;
            reversed.at("points").at("total") = 4.0;
            reversed.at("results").array() = {"chunks/points-000000-000001.npz",
                                               "chunks/points-000003-000003.npz"};
            dsl::Figure figure;
            dsl::addSweepActivity(figure, reversed, {}, false, "HERE");
            const auto& published = figure.sweep().sweepRuns.at(0).published;
            require(published.size() == 1 && published.front() == std::make_pair(0.5, 1.5),
                "published coverage uses actual parameter order and requires all slices");
        }
        {   // Failure states from workers[]: stale heartbeat, process gone, retry, remote stale, remote healthy.
            auto failing = status;
            auto worker = [](const char* host, bool alive, double age, double attempts) {
                return json::Value(json::Value::Object{{"worker", std::string("w") + host + std::to_string(int(age))},
                    {"host", std::string(host)}, {"alive", alive}, {"chunk", json::Value(json::Value::Array{4.0, 5.0})},
                    {"points_done", 1.0}, {"point_count", 2.0}, {"heartbeat_age_seconds", age}, {"attempts", attempts}});
            };
            failing.at("workers") = json::Value(json::Value::Array{worker("here", true, 400, 1), worker("here", false, 5, 1),
                worker("here", true, 5, 2), worker("compute-worker", false, 200, 1), worker("compute-worker", true, 5, 1)});
            dsl::Figure figure;
            dsl::addSweepActivity(figure, failing, {}, false, "HERE");
            const auto& jobs = figure.sweep().sweepJobs;
            require(jobs.size() == 5 && jobs[0].status == "Heartbeat overdue (7 min)" && jobs[1].status == "Worker exited"
                    && jobs[2].status == "Attempt 2 of 3" && !jobs[2].failed && jobs[3].status == "Remote heartbeat overdue (3 min)" && jobs[3].host == "compute-worker"
                    && jobs[4].status.empty() && !jobs[4].failed && jobs[4].host == "compute-worker" && jobs[0].host.empty(),
                    "failure states");
            require(figure.sweep().sweepRuns.at(0).status == "3 chunks need attention", "run status");
            auto complete = failing;
            complete.at("state") = "completed";
            complete.at("points").at("done") = complete.at("points").at("total");
            dsl::Figure archived;
            dsl::addSweepActivitySnapshot(archived, complete, root);
            require(archived.sweep().sweepRuns.empty() && archived.sweep().sweepJobs.empty(),
                "stale attempts are suppressed for fully published sweeps");
            require(dsl::sweepboard::percentText(0.9999) == L"99%"
                    && dsl::sweepboard::percentText(1.0) == L"100%", "only completed work displays 100%");
            auto publishing = status;
            publishing.at("workers").array().front().at("points_done") = 2.0;
            publishing.at("workers").array().front().at("attempts") = 2.0;
            publishing.at("workers").array().front().at("job_id") = "retry-job";
            publishing.at("chunks").at("done") = 1.0;
            dsl::Figure finishing;
            dsl::SweepSchedulerSnapshot scheduler;
            dsl::addSweepActivity(finishing, publishing, {}, false, "HERE", nullptr, false, &scheduler);
            require(finishing.sweep().sweepJobs[0].status == "Publishing · Attempt 2 of 3"
                    && !finishing.sweep().sweepJobs[0].failed && finishing.sweep().sweepRuns[0].status.empty(),
                    "a healthy retry waiting to publish is not a failure");
            const auto id = publishing.at("sweep_id").string();
            const auto& activity = scheduler.sweeps.at(id);
            require(activity.running == 1 && activity.publishing == 1 && activity.publishedChunks == 1
                && activity.retryAttempts.at("retry-job") == 2,
                "status events use live attempts and distinguish publishing from published chunks");
            publishing.at("state") = "completed";
            publishing.at("points").at("done") = publishing.at("points").at("total");
            publishing.at("workers") = json::Value::Array{};
            publishing.at("chunks").at("done") = 2.0;
            dsl::Figure finished;
            dsl::SweepSchedulerSnapshot done;
            dsl::addSweepActivity(finished, publishing, {}, false, "HERE", nullptr, false, &done);
            require(finished.sweep().sweepRuns.empty() && done.sweeps.at(id).publishedChunks == 2,
                "publication remains observable after the completed job leaves the board");
            require(dsl::sweepboard::shortHost("compute-worker") == "compute"
                    && dsl::sweepboard::hostsSummary(jobs).find("compute-worker 1 worker (connected), 1 chunk with worker issues") != std::string::npos,
                    "hosts line");
        }
        {
            auto queued = status;
            queued.at("sweep_id") = "aaa-queued";
            queued.at("label") = "demo";
            queued.at("state") = "queued";
            queued.at("workers") = json::Value::Array{};
            const auto file = dynsyslab::core::sweepStatusPath(root, "aaa-queued");
            fs::create_directories(file.parent_path());
            std::ofstream(file, std::ios::binary) << json::dump(queued);
            dsl::Figure board;
            dsl::addSweepActivity(board, status, root, true, "HERE");
            require(board.sweep().sweepRuns.size() == 2 && board.sweep().sweepRuns[0].label == "demo"
                 && board.sweep().sweepRuns[1].status == "queued", "active sweep precedes queued sweep");
            require(board.sweep().sweepRuns[0].sweepId == board.sweep().sweepJobs[0].sweepId
                    && board.sweep().sweepRuns[1].sweepId != board.sweep().sweepJobs[0].sweepId,
                    "sweeps with matching labels keep their own chunks");
            queued.at("state") = "incomplete";
            std::ofstream(file, std::ios::binary) << json::dump(queued);
            dsl::Figure cut;
            dsl::addSweepActivity(cut, status, root, true, "HERE");
            require(cut.sweep().sweepRuns.size() == 2 && cut.sweep().sweepRuns[1].status.rfind("stopped: ", 0) == 0,
                    "a sweep whose submission was cut short says so instead of waiting for a worker");
            queued.at("state") = "queued";
            std::ofstream(file, std::ios::binary) << json::dump(queued);
            auto other = status;
            other.at("eta_seconds") = 210.0;
            other.at("state") = "queued";  // worker information can be newer than the summary state
            const auto addStatus = [&](const char* id, const char* system) {
                other.at("sweep_id") = id;
                other.at("system") = system;
                const auto file = dynsyslab::core::sweepStatusPath(root, id);
                fs::create_directories(file.parent_path());
                std::ofstream(file, std::ios::binary) << json::dump(other);
                return file;
            };
            const auto alternateSheet = addStatus("alternate-sheet", "nonlinear_pendulum");
            const auto differentSystem = addStatus("another-system", "duffing");
            dsl::SweepSheetCatalog sheet;
            sheet.currentSweepIds = {"sweep-test", "aaa-queued"};
            dsl::Figure eta;
            dsl::addSweepActivity(eta, status, root, true, "HERE", &sheet);
            require(eta.sweep().sweepPageEta.active == 1 && eta.sweep().sweepPageEta.estimated == 1
                && eta.sweep().sweepPageEta.seconds == 90.0, "page ETA uses the active work on this sheet");
            require(eta.sweep().sweepSystemEta.active == 2 && eta.sweep().sweepSystemEta.estimated == 2
                && eta.sweep().sweepSystemEta.seconds == 210.0, "system ETA uses the latest finish across active sheets");
            fs::remove(alternateSheet);
            fs::remove(differentSystem);
        }
        {
            auto stale = status;
            stale.at("sweep_id") = "lease-test";
            stale.at("state") = "queued";
            stale.at("workers") = json::Value::Array{};
            const auto database = root / "job_manager" / "state.sqlite";
            dynsyslab::core::JobStore jobs(database);
            dynsyslab::core::CampaignRegistry registry(database);
            dynsyslab::core::JobSubmission submission;
            submission.arrayId = "array-lease-test";
            submission.retryLimit = 2;
            const auto id = jobs.submit(submission);
            registry.registerPlan({"lease-test", "Live lease", "bifurcation_sweep", 6, "{}"});
            registry.recordChunk({"lease-test", 0, 2, id});
            require(jobs.claimNext("remote:compute-pc/0", {}, 0).has_value(), "remote job leased");
            jobs.markRemoteLease(id, "compute-pc");
            jobs.updateProgress(id, 1.0, "Uploading");
            dsl::Figure board;
            dsl::addSweepActivity(board, stale, root, false, "HERE");
            require(board.sweep().sweepRuns.size() == 1 && board.sweep().sweepRuns[0].workers == 1
                    && board.sweep().sweepJobs[0].status == "Publishing" && !board.sweep().sweepJobs[0].failed,
                    "live lease overrides a queued archive summary");
            jobs.complete(id, "{}");
            board = {};
            dsl::addSweepActivity(board, stale, root, false, "HERE");
            require(board.sweep().sweepJobs.empty() && board.sweep().sweepRuns[0].status == "queued",
                    "completed lease stops being displayed as active");
        }
        // Compact keys; without label sidecars every sample is "not labelled yet" (category 0).
        for (std::size_t m = 1; m < 6; ++m) require(!page0.sweep().sweepModes[m].key.empty(), "a compact key per mode");
        require(page0.sweep().sweepModes[1].name == "Address" && page0.traces[0].sweepCategories[1][0] == 0, "unlabelled address");
        require(page0.traces[0].sweepCategories.size() == 6 && page0.traces[0].sweepCategories[2].size() == page0.traces[0].x.size(),
                "a category per sample and mode");
        plot.setView({0.5, 1.5, 0.0, 10.0});
        require(plot.pointsInView() == 4, "points in view");
        plot.setMode(2);
        plot.load(page0, "s|v");
        require(plot.view().x1 == 1.5 && plot.mode() == 2 && plot.pointsInView() == 4, "live update keeps view and mode");
        plot.load(page0, "other|v");
        require(plot.view().x1 == plot.home().x1 && plot.mode() == 0, "another sweep starts at home");
        // The log axis needs an accumulation point; with one it maps the parameter about it.
        plot.setLogAxis(true);
        require(!plot.logAxis(), "no log axis without a clock");
        auto clocked = page0;
        clocked.sweep().sweepClock = {1.2, 1.4, 1.6};
        clocked.sweep().sweepAccumulation = 1.5;
        clocked.sweep().sweepLogAxis = true;
        plot.load(clocked, "clock|v");
        require(plot.logAxis() && plot.home().x0 < -5 && plot.home().x1 > 6, "log axis about the accumulation point");
        // Nothing published yet: the axes and the progress, no failure.
        status.at("results") = json::Value(json::Value::Array{});
        const auto empty = dsl::buildSweepPayload(status, path.u8string());
        require(empty.figures.size() == 1 && !empty.warnings.empty(), "empty sweep shows its progress");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        fs::remove_all(root, ignored);
        return 1;
    }
    fs::remove_all(root, ignored);
    std::cout << "sweep payload\n";
    return 0;
}
