#include <dynsyslab/workflow/SweepStarter.hpp>

#include <dynsyslab/core/BifurcationMarks.hpp>
#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace json = core::json;
namespace {
double setting(const std::string& name) { return core::settings::number("sweeps", "starter." + name); }

// 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8 or 9 times a power of ten: the first at or above x.
double roundedUp(double x) {
    const double unit = std::pow(10.0, std::floor(std::log10(x)));
    for (const double step : {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0}) if (step * unit >= x * (1 - 1e-12)) return step * unit;
    return 10 * unit;
}

std::string shortNumber(double value) {   // for a name: 0.3, not every digit of the stored value
    char text[32];
    std::snprintf(text, sizeof text, "%.6g", value);
    return text;
}
}  // namespace

json::Value submitStarterDiagram(const std::filesystem::path& archiveRoot, const json::Value& request) {
    if (request.at("schema").string() != "dynsyslab.sweep-starter/v1") throw std::invalid_argument("Invalid starter diagram request schema");
    const auto& system = request.at("system");
    const auto name = system.at("name").string();
    const double frequency = system.at("driver").at("frequency_hz").number(0.0), phase = system.at("driver").at("phase_rad").number(0.0);
    if (name.empty() || !(frequency > 0)) throw std::invalid_argument("A starter diagram needs a system and a drive frequency");
    std::map<std::string, double> parameters;
    for (const auto& [key, value] : system.at("parameters").object()) parameters[key] = value.number();
    const bool pendulum = name == "nonlinear_pendulum";
    const auto parameter = [&](const char* key) {
        const auto found = parameters.find(key);
        return found == parameters.end() ? 1.0 : found->second;
    };
    // The pendulum's drive is shown against the torque of gravity (gamma of Taylor, Classical Mechanics, 2005, sec. 12.2).
    const double scale = request.at("scale").number(pendulum ? parameter("mass_kg") * parameter("gravity_m_s2") * parameter("length_m") : 1.0);
    if (!(scale > 0)) throw std::invalid_argument("The scale of the drive must be positive");
    const auto axisName = request.at("axis").string(pendulum ? "gamma" : "driving amplitude");
    json::Value starts = request.at("starts");
    if (starts.isNull()) {
        if (!pendulum) throw std::invalid_argument("Give the start states of the diagram");
        starts = core::settings::value("sweeps", "starter.pendulum_starts");
    }

    // 1. Theory.
    const double omega = 6.283185307179586476925 * frequency;
    double unit = 0;
    using Kind = core::BifurcationMark::Kind;
    std::map<Kind, bool> seen;
    for (const auto& mark : core::bifurcationMarks(name, parameters, omega, 1e300))
        if (!std::exchange(seen[mark.kind], true)) unit = std::max(unit, mark.amplitude);   // the first of each kind
    if (!(unit > 0)) unit = request.at("unit").number(scale);

    // 2. The scout.
    double last = request.at("last").number(0.0) * scale, lastChaos = 0, reached = 0;
    std::size_t scouted = 0;
    if (!(last > 0)) {
        const auto each = std::size_t(setting("scout_values"));
        const double quietUnits = setting("quiet_units"), quietShare = setting("quiet_share"), most = setting("most_units");
        for (int block = 0; block < int(most); ++block) {
            json::Value::Array values;
            for (std::size_t i = 1; i <= each; ++i) values.emplace_back(unit * (block + double(i) / double(each)));
            auto described = system;
            described.at("driver") = json::Value::Object{{"amplitude", unit}, {"frequency_hz", frequency}, {"phase_radians", phase}};
            const auto found = evaluateAnalyticQuery(json::Value::Object{{"schema", "dynsyslab.analytic-query/v1"}, {"operation", "period_map_lyapunov"},
                {"system", described}, {"angle_components", pendulum ? json::Value::Array{json::Value(0.0)} : json::Value::Array{}},
                {"starts", starts}, {"transient", setting("scout_transient")}, {"blocks", 4.0}, {"block_length", setting("scout_periods") / 4},
                {"threads", double(std::max(1u, std::thread::hardware_concurrency() / 3))},
                {"parameter", json::Value::Object{{"name", "amplitude"}, {"values", values}}}});
            for (const auto& row : found.at("rows").array())
                for (const auto& run : row.at("runs").array())
                    if (run.at("exponent").number(-1.0) > setting("chaos_exponent")) lastChaos = std::max(lastChaos, row.at("parameter").number());
            scouted += each;
            reached = unit * (block + 1);
            if (reached - lastChaos >= std::max(quietUnits * unit, quietShare * lastChaos)) break;
        }
        last = lastChaos > 0 ? std::min(reached, lastChaos * (1 + setting("beyond"))) : reached;
        last = roundedUp(last / scale) * scale;
    }

    json::Value::Array theory;
    for (const auto& mark : core::bifurcationMarks(name, parameters, omega, last))
        theory.push_back(json::Value::Object{{"at", mark.amplitude / scale}, {"label", mark.label}, {"meaning", mark.meaning},
            {"kind", mark.kind == Kind::threshold ? "threshold" : mark.kind == Kind::band ? "band" : "located"}});

    // 3. Nested grids, coarse to fine.
    const auto points = std::size_t(request.at("points").number(setting("points")));
    const auto& strides = core::settings::value("sweeps", "starter.strides").array();
    if (points < 2 || points > 100000 || strides.empty()) throw std::invalid_argument("A starter diagram has 2 to 100,000 values");
    std::vector<std::string> named;
    for (const auto& [key, value] : parameters) named.push_back(key + " " + shortNumber(value));
    std::string label = request.at("label").string();
    if (label.empty()) label = name + " starter, " + (pendulum && parameters.count("damping_n_m_s") ? "damping " + shortNumber(parameters["damping_n_m_s"]) : named.empty() ? "defaults" : named.front());
    auto driven = system;
    driven.at("driver") = json::Value::Object{{"amplitude", unit}, {"frequency_hz", frequency}, {"phase_rad", phase}};
    json::Value sweep = json::Value::Object{{"sampling", "stroboscopic"}, {"continuation", false}, {"cycles_per_block", 256.0}, {"value_component", 0.0}};
    if (pendulum) { sweep.at("wrap_period") = 6.283185307179586; sweep.at("value_label") = "theta (wrapped)"; }
    std::set<std::size_t> done;
    json::Value::Array passes, jobs;
    std::vector<std::string> labels;
    for (std::size_t pass = 0; pass < strides.size(); ++pass) {
        json::Value::Array values;
        for (std::size_t i = 0; i <= points; i += std::max<std::size_t>(1, std::size_t(strides[pass].number())))
            if (done.insert(i).second) values.emplace_back(last / scale * double(i) / double(points));
        if (values.empty()) continue;
        json::Value job = json::Value::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "solve"},
            {"label", label + " · Pass " + std::to_string(pass + 1)}, {"system", driven},
            {"description", "Starter diagram: theory's marks, a scout of " + std::to_string(scouted) + " amplitudes"
                + (lastChaos > 0 ? " (last chaos near " + shortNumber(lastChaos / scale) + ")" : std::string{}) + ", then nested grids."},
            {"controller", json::Value::Object{{"kind", "none"}}},
            {"initial_conditions", json::Value::Object{{"mode", "explicit"}, {"count", double(starts.array().size())}, {"values", starts}}},
            {"solver", core::settings::value("sweeps", "starter.solver")},
            {"time", json::Value::Object{{"start", 0.0}, {"coordinate_system", "dimensional"}, {"samples_per_cycle", 64.0},
                {"transient_cycles", setting("transient_cycles")}, {"retained_cycles", setting("retained_cycles")}}},
            {"queue", json::Value::Object{{"priority", setting("priority") * double(strides.size() - pass)}}},
            {"campaign", json::Value::Object{{"enabled", true}, {"kind", "bifurcation_sweep"}, {"systems_per_job", setting("values_per_job")}, {"sweep", sweep},
                {"axes", json::Value::Array{json::Value::Object{{"label", axisName}, {"path", "system.driver.amplitude"}, {"scale", scale}, {"values", values}}}}}}};
        if (request.at("submit").boolean(true)) {
            passes.push_back(submitSweep(archiveRoot, job));
            labels.push_back(std::as_const(passes.back()).at("sweep_id").string());
        } else jobs.push_back(std::move(job));
    }
    json::Value reply = json::Value::Object{{"schema", "dynsyslab.sweep-starter-result/v1"}, {"theory", theory},
        {"chaos", json::Value::Object{{"last", lastChaos > 0 ? json::Value(lastChaos / scale) : json::Value()}, {"scouted_to", reached / scale}, {"values", double(scouted)}}},
        {"range", json::Value::Array{json::Value(0.0), json::Value(last / scale)}}, {"passes", passes}, {"jobs", jobs}};
    if (!labels.empty() && request.at("labels").boolean(true)) reply.at("labels") = submitSweepLabels(archiveRoot, labels, {}, 8, -10);
    return reply;
}

}  // namespace dynsyslab::workflow
