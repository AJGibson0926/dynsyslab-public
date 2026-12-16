// controller_loops on a named system, without a run: PID, LQR and SDRE; and a target read as a motion of the system.
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/TargetMotion.hpp>

#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace dynsyslab;
namespace json = core::json;
namespace {
void check(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

json::Value loops(const std::filesystem::path& root, const std::string& controller, const std::string& solver, const std::string& system) {
    const auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"loops","system":)" + system
        + R"(,"methods":[{"name":"controller_loops","settings":{"frequency_points":400,"times":{"start":0,"stop":40},"controller":)" + controller
        + ",\"solver\":" + solver + "}}]}");
    return json::parse(core::readNpz(workflow::executePostprocess(job, root, {}).archives.front()).metadataJson());
}
}  // namespace

int main() {
    const auto root = std::filesystem::temp_directory_path()
        / ("dynsyslab-loops-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        // x'' = x - x^3 - 0.2 x' + u, linear at (1, 0): x'' = -2 x - 0.2 x' + u.
        const std::string duffing = R"({"name":"duffing","parameters":{"alpha":1,"beta":1,"delta":0.2}})";
        const std::string rest = R"("target":{"kind":"constant","state":[1,0]}})";
        const std::string sampled = R"({"control_evaluation":"sampled","control_sample_time":0.0001})", continuous = R"({"control_evaluation":"continuous_rhs"})";
        {
            const auto meta = loops(root, R"({"kind":"pid","settings":{"Kp":[3,0],"Ki":[0.5,0],"Kd":[0,0]},)" + rest, sampled, duffing);
            check(meta.at("loop_names").array().size() == 1, "a fixed point of an autonomous system is one loop");
            const auto& loop = meta.at("loop_robustness").at("t0");
            check(loop.at("closed_loop_stable").boolean(false) && !loop.at("phase_margin_deg").isNull(), "PID at the well: stable, with margins");
            // s^3 + 0.2 s^2 + 5 s + 0.5
            for (const auto& p : loop.at("closed_loop_poles").array()) {
                const std::complex<double> s(p.array().at(0).number(), p.array().at(1).number());
                if (std::abs(s) < 100) check(std::abs(((s + 0.2) * s + 5.0) * s + 0.5) < 1e-2, "PID pole " + std::to_string(s.real()) + " + " + std::to_string(s.imag()) + " i");
            }
            const auto rate = loops(root, R"({"kind":"pid","settings":{"Kp":[3,0],"Ki":[0,0],"Kd":[2,0],"derivative_filter_time":0.001},)" + rest, sampled, duffing);
            check(rate.at("loop_robustness").at("t0").at("phase_margin_deg").number() > 60, "a derivative term adds phase");
        }
        {   // |1 + L| >= 1 for every LQR loop (Kalman 1964, J. Basic Eng. 86:51-60).
            const auto meta = loops(root, R"({"kind":"lqr","settings":{"Q":[100,1],"R":1,"linearization_state":[1,0]},)" + rest, continuous, duffing);
            const auto& loop = meta.at("loop_robustness").at("t0");
            check(loop.at("closed_loop_stable").boolean(false) && loop.at("minimum_return_difference").number() > 1 - 1e-6
                  && loop.at("phase_margin_deg").number(90) > 60, "the LQR margins: " + json::dump(loop.at("minimum_return_difference")));
        }
        const std::string wave = R"({"kind":"waveform","offset":[1,0],"amplitudes":[0.2],"angular_frequencies":[2],"phases_rad":[0]})";
        {
            const auto meta = loops(root, R"({"kind":"sdre","settings":{"Q":[100,1],"R":1},"target":)" + wave + "}", R"({"control_evaluation":"sampled","control_sample_time":0.005})", duffing);
            check(meta.at("loop_names").array().size() == 41, "a moving target is a family of loops");
            check(std::abs(meta.at("loop_robustness").at("t40").at("time").number() - std::acos(-1.0)) < 1e-9, "over one turn of the target");
        }
        {   // x'' + 0.4 x' + x = u with a constant gain: the same poles along any target, so the multipliers are exp(pole P).
            const std::string linear = R"({"name":"duffing","parameters":{"alpha":-1,"beta":0,"delta":0.4}})";
            for (const auto& clock : {continuous, std::string(R"({"control_evaluation":"sampled","control_sample_time":0.0005})")})
                for (const std::string shape : {R"({"kind":"waveform","offset":[0,0],"amplitudes":[0.2,0.1],"angular_frequencies":[2,3],"phases_rad":[0,1]})",
                        R"({"kind":"waveform","offset":[0,0],"amplitudes":[0.2,0.1],"angular_frequencies":[2,2.8284271],"phases_rad":[0,1]})"}) {
                    const auto meta = loops(root, R"({"kind":"lqr","settings":{"Q":[3,1],"R":1,"linearization_state":[0,0]},"target":)" + shape + "}", clock, linear);
                    const auto& moving = meta.at("moving_loop");
                    double slowest = -1e9;
                    for (const auto& p : meta.at("loop_robustness").at("t7").at("closed_loop_poles").array()) slowest = std::max(slowest, p.array().at(0).number());
                    const bool repeats = shape.find("2.828") == std::string::npos;
                    check(moving.at("periodic").boolean(false) == repeats && moving.at("stable").boolean(false), "sines that repeat, and sines that do not");
                    check(std::abs(moving.at("rate").number() - slowest) < (repeats ? 2e-3 : 0.5), "the rate of a constant loop: " + json::dump(moving) + " for " + std::to_string(slowest));
                    if (repeats) check(std::abs(moving.at("span").number() - 2 * std::acos(-1.0)) < 1e-6, "2 and 3 repeat together after two turns of the slower");
                }
            check(loops(root, R"({"kind":"lqr","settings":{"Q":[3,1],"R":1,"linearization_state":[1,0]},)" + rest, continuous, linear).at("moving_loop").isNull(), "a fixed point has no moving loop");
        }
        bool refused = false;
        try { (void)loops(root, R"({"kind":"klqr","settings":{"Q":1,"R":1},)" + rest, continuous, duffing); } catch (const std::invalid_argument&) { refused = true; }
        check(refused, "a Koopman law needs its K-ROM");

        core::SystemConfiguration system;
        system.identifier = "duffing"; system.parameters = {{"alpha", 1}, {"beta", 1}, {"delta", 0.2}};
        const auto motion = workflow::targetMotion(system, json::parse(wave), 0, 10, 101);
        check(motion.followable && motion.moves && motion.hasInput && motion.states.size() == 202, "a sine with its own rate is a motion");
        for (std::size_t k = 0; k < motion.time.size(); ++k) {
            const double t = motion.time[k], x = 1 + 0.2 * std::sin(2 * t), v = 0.4 * std::cos(2 * t), a = -0.8 * std::sin(2 * t);
            check(std::abs(motion.input[k] - (a + 0.2 * v - x + x * x * x)) < 1e-8, "the input that follows the target");
        }
        const auto held = workflow::targetMotion(system, json::parse(R"({"kind":"constant","state":[0.5,0]})"), 0, 1, 2);
        check(held.followable && !held.moves && std::abs(held.input[0] + 0.375) < 1e-9, "the input holding a point");
        check(!workflow::targetMotion(system, json::parse(R"({"kind":"constant","state":[1,0.5]})"), 0, 1, 2).followable, "no input holds a point in motion");
        check(workflow::targetSpan(json::parse(R"({"kind":"constant","state":[1,0]})")) == 0, "a fixed point does nothing new");
        std::error_code ignored;
        std::filesystem::remove_all(root, ignored);
        std::cout << "controller loops: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::error_code ignored;
        std::filesystem::remove_all(root, ignored);
        std::cerr << "controller loops tests failed: " << error.what() << '\n';
        return 1;
    }
}
