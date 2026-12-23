// A job being solved (LiveSolvePayload.hpp): its tree, the trajectories of the place selected one over the other, and the
// archives that sweeps are looked for in (DocumentView.hpp).
#include "../src/LiveSolvePayload.hpp"
#include "dynsyslab_viewer/DocumentView.hpp"

#include <dynsyslab/core/SweepPointIndex.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
namespace fs = std::filesystem;
namespace json = dynsyslab::core::json;
void require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }

// LiveSolvePublisher's preview: rows and width, the whole run thinned (here all of it), then its end sample by sample.
void preview(const fs::path& path, double amplitude) {
    std::vector<double> values{400, 2}, rows;
    for (int k = 0; k < 400; ++k) for (const double v : {0.05 * k, amplitude * std::sin(0.1 * k), 2 * amplitude * std::cos(0.1 * k)}) rows.push_back(v);
    values.insert(values.end(), rows.begin(), rows.end());
    values.insert(values.end(), rows.begin(), rows.end());
    std::ofstream(path, std::ios::binary).write(reinterpret_cast<const char*>(values.data()), std::streamsize(values.size() * sizeof(double)));
}

json::Value run(const char* batch, const char* system, int trajectories, json::Value::Array clusters) {
    json::Value::Array previews;
    for (int k = 0; k < trajectories; ++k) previews.emplace_back(double(k));
    return json::Value::Object{{"label", system}, {"batch", batch}, {"system", system}, {"coordinate_system", "dimensionless"},
        {"trajectories", double(trajectories)}, {"finished", double(trajectories)}, {"clusters", std::move(clusters)},
        {"names", json::Value::Array{"x", "v"}}, {"previews", std::move(previews)}, {"archives", json::Value::Array{}}};
}
}  // namespace

int main() {
    const auto folder = fs::temp_directory_path() / "dynsyslab-live-solve-tests";
    try {
        fs::remove_all(folder);
        fs::create_directories(folder / "job");
        for (int k = 0; k < 3; ++k) preview(folder / "job" / ("trajectory-0-" + std::to_string(k) + ".f64"), 1.0 + k);
        preview(folder / "job" / "trajectory-1-0.f64", 1.0);
        const json::Value document = json::Value::Object{{"schema", dsl::kLiveSolveSchema}, {"title", "Two systems"}, {"state", "Complete"}, {"finished", true},
            {"system", "duffing"}, {"trajectory", 4.0}, {"trajectory_count", 4.0}, {"names", json::Value::Array{"x", "v"}},
            {"time", json::Value::Array{}}, {"samples", json::Value::Array{}},
            {"runs", json::Value::Array{run("Batch 1", "duffing", 3, {2.0, 1.0}), run("Batch 2", "van_der_pol", 1, json::Value::Array{json::Value(1.0)})}}};
        const auto source = folder / "job" / "progress.json";
        std::ofstream(source) << json::dump(document);

        dsl::Catalog catalog;
        dsl::CatalogItem job;
        job.id = "job"; job.kind = "live-solve"; job.category = "Live Solves"; job.source = source.u8string();
        catalog.items.push_back(job);
        dsl::addLiveSolveTree(catalog, job, document);
        std::size_t batches = 0, systems = 0, clusters = 0, trajectories = 0;
        for (const auto& item : catalog.items) {
            if (item.id == "job") continue;
            const auto node = dsl::liveSolveNode(item);
            if (node.trajectory != node.all) ++trajectories;
            else if (node.cluster != node.all) ++clusters;
            else if (node.run != node.all) ++systems;
            else ++batches;
        }
        require(batches == 2 && systems == 2 && clusters == 3 && trajectories == 4, "the tree has the job's batches, systems, clusters and trajectories");

        const auto drawn = [&](const dsl::LiveSolveNode& node) { return dsl::buildLiveSolvePayload(document, "document", source.u8string(), node); };
        const auto curves = [](const dsl::Payload& payload, const std::string& kind) {
            for (const auto& figure : payload.figures) if (figure.kind == kind) return figure.traces.size();
            return std::size_t{0};
        };
        dsl::LiveSolveNode node;
        node.run = 0;
        require(curves(drawn(node), "phase") == 3, "a system has all of its trajectories in one plot");
        {   // several initial conditions: still one time plot, the first state on the left in solid lines, the second on the right dashed
            const auto system = drawn(node);
            std::size_t plots = 0, dashed = 0;
            for (const auto& figure : system.figures) if (figure.kind == "time") {
                ++plots;
                require(figure.rightAxis.has_value() && figure.traces.size() == 6, "one plot with an ordinate for each state, a curve for each initial condition");
                for (const auto& trace : figure.traces) dashed += trace.rightAxis && trace.lineStyle == "dash";
            }
            require(plots == 1 && dashed == 3, "the second state is dashed, on the right");
        }
        node.cluster = 0;
        require(curves(drawn(node), "phase") == 2, "a cluster has its own");
        node.cluster = node.all; node.trajectory = 2;
        const auto one = drawn(node);
        require(curves(one, "phase") == 1 && curves(one, "time") == 2, "a trajectory has its states on one plot against time");
        for (const auto& figure : one.figures) if (figure.kind == "phase") {
            const auto& trace = figure.traces.front();
            require(trace.encoding == "time" && trace.colorValues.size() == trace.x.size() && trace.colorValues.front() == 0
                && !figure.colorLabel.empty(), "the phase curve is coloured by time, with a colour bar");
            require(figure.references.size() == 1 && figure.references.front().x == trace.x.front()
                && figure.references.front().y == trace.y.front(), "a dot where it starts");
        }
        for (const auto& figure : one.figures) {
            require(figure.title.find("Complete") == std::string::npos && figure.title.find("of") == std::string::npos, "no progress in the titles");
            if (figure.kind == "time") require(figure.rightAxis.has_value(), "two states have an ordinate each");
            if (figure.kind != "fourier") continue;
            require(figure.xLabel == "\\omega", "the amplitudes are against the angular frequency");
            std::size_t top = 0;
            for (std::size_t k = 0; k < figure.traces[0].y.size(); ++k) if (figure.traces[0].y[k] > figure.traces[0].y[top]) top = k;
            require(std::abs(figure.traces[0].x[top] - 2.0) < 0.2 && std::abs(figure.traces[0].y[top] - 3.0) < 0.3, "a sine of amplitude 3 stands 3 high at its frequency");
        }

        // Sweeps in another archive, found once it is listed.
        fs::create_directories(folder / "archive"); fs::create_directories(folder / "other" / "sweeps");
        require(dsl::sweepArchives(folder / "archive").size() == 1 && dsl::bifurcationDiagrams(folder / "archive").empty(), "an archive alone");
        dsl::addSweepArchive(folder / "archive", folder / "other" / "sweeps");
        dsl::addSweepArchive(folder / "archive", folder / "other");
        require(dsl::sweepArchives(folder / "archive").size() == 2, "the other is listed, once");
        bool refused = false;
        try { dsl::addSweepArchive(folder / "archive", folder / "job"); } catch (const std::exception&) { refused = true; }
        require(refused, "a folder without sweeps is refused");

        // The diagram of a system is the sweep made at its parameters; without any, the parameters with the most points.
        {
            const auto root = folder / "sweeps-by-parameters";
            fs::create_directories(root / "job_manager");
            dynsyslab::core::SweepPointIndex index(root / "job_manager" / "state.sqlite");
            const auto sweep = [&](const std::string& id, const std::string& settings, double damping, double points) {
                index.recordSettings(settings, "nonlinear_pendulum", R"({"system":{"name":"nonlinear_pendulum","driver":{"amplitude":2},"parameters":{"damping_n_m_s":)"
                    + json::dump(json::Value(damping)) + R"(,"gravity_m_s2":2.25}},"axes":[["system.driver.amplitude",2.25]],"section":{}})");
                const json::Value status = json::Value::Object{{"schema", "dynsyslab.sweep-status/v1"}, {"sweep_id", id}, {"points", json::Value::Object{{"done", points}}},
                    {"sweep", json::Value::Object{{"settings_key", settings}, {"axes", json::Value::Array{json::Value::Object{{"path", "system.driver.amplitude"}}}}}}};
                fs::create_directories(root / "sweeps" / id);
                std::ofstream(root / "sweeps" / id / "status.json") << json::dump(status);
            };
            sweep("a-undamped", "s0", 0, 24000);
            sweep("b-damped", "s1", 0.75, 24000);
            sweep("c-damped-other-start", "s2", 0.75, 9000);
            sweep("d-less-damped", "s3", 0.6, 2000);
            const auto chosen = [&](double damping, double gravity) {
                return dsl::bifurcationDiagrams(root, "nonlinear_pendulum", {{"damping_n_m_s", damping}, {"gravity_m_s2", gravity}, {"mass_kg", 1}})
                    .at("nonlinear_pendulum").parent_path().filename();
            };
            require(dsl::bifurcationDiagrams(root).at("nonlinear_pendulum").parent_path().filename() == "b-damped", "the most points at the same parameters");
            require(chosen(0.75, 2.25) == "b-damped" && chosen(0, 2.25) == "a-undamped" && chosen(0.6, 2.25) == "d-less-damped", "the sweep made at the system's parameters");
            require(chosen(0.02, 9.8) == "b-damped" && chosen(0, 9.8) == "a-undamped", "a damped system gets a damped sweep, an undamped one the undamped");
        }
        fs::remove_all(folder);
        std::cout << "Live solve tree and overlays verified\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
    return 0;
}
