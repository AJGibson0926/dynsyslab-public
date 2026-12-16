// The controlled runs that can give a K-ROM its input map (InputMapDatasets.hpp), and that input_map accepts what it lists.
#include "BilinearTestSupport.hpp"

#include <dynsyslab/workflow/InputMapDatasets.hpp>

#include <iostream>
#include <string>

using namespace bilinear_test;

namespace {
bool reasonNames(const json::Value& list, const std::string& text) {
    for (const auto& run : list.array())
        for (const auto& reason : run.at("reasons").array()) if (reason.string().find(text) != std::string::npos) return true;
    return false;
}
}  // namespace

int main() {
    try {
        const auto root = fs::temp_directory_path() / ("dynsyslab-input-map-datasets-" + std::to_string(
            std::chrono::high_resolution_clock::now().time_since_epoch().count()));
        fs::create_directories(root);
        const auto same = forcedDuffing(root, 0.2, 0.3);
        const auto other = forcedDuffing(root, 0.35, 0.3);       // another plant: its beta differs
        auto free = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"uncontrolled",
          "system":{"name":"duffing","parameters":{"alpha":2,"beta":0.2,"delta":1}},
          "time":{"start":0,"stop":1,"output_step":0.02},"archive":{"enabled":true}})");
        (void)w::executeJob(free, root);
        auto oscillator = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"another system",
          "system":{"name":"nonlinear_pendulum"},"time":{"start":0,"stop":1,"output_step":0.02},
          "controller":{"kind":"random_pulse","settings":{"model_pulse_duration":0.1,"seed":7,"model_amplitude":0.1}},
          "archive":{"enabled":true}})");
        (void)w::executeJob(oscillator, root);

        const auto model = c::KoopmanModel::fromPolynomialCoefficients(duffing(0.2), 2, {1, 0, 0, 1},
            {Complex(1, 0), Complex(0, 1)}, {Complex(-0.5, 2.0)});
        const auto krom = root / "krom.npz";
        c::saveKoopmanModel(krom, model);
        const auto found = w::inputMapDatasets(c::loadKoopmanModel(krom), krom, root);
        check(found.at("status").string() == "ready", "a matching controlled run is found");
        const auto& usable = found.at("datasets").array();
        check(usable.size() == 1 && fs::equivalent(fs::u8path(usable.front().at("path").string()), same), "only the run with the K-ROM's parameters");
        check(usable.front().at("controller").string() == "random_pulse" && !usable.front().at("feedback").boolean(true), "its input is named");
        check(std::abs(usable.front().at("step").number() - 0.02) < 1e-12 && std::abs(usable.front().at("duration").number() - 4) < 1e-9, "its clock");
        check(found.at("excluded").array().size() == 1 && reasonNames(found.at("excluded"), "beta is 0.35, the K-ROM's is 0.2"),
            "the other plant is left out, with the parameter and both values");
        check(found.at("other_systems").number() == 1, "a run of another system is counted");

        // input_map takes what is listed and refuses what is not.
        const json::Value::Object settings{{"krom", krom.generic_u8string()}, {"representation", "constant"}};
        const auto made = w::executePostprocess(postJob("input_map", settings, {same}), root).archives.front();
        check(c::loadKoopmanModel(made).hasControlMap("constant"), "the listed run gives the map");
        rejects([&] { (void)w::executePostprocess(postJob("input_map", settings, {other}), root); }, "input_map took another plant's run");

        // A bubble driven so hard that its eigenfunctions pass 1e60: refused with the remedy, and fitted inside a state window.
        const auto library = w::executePostprocess(json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"bubble",
          "system":{"name":"rpe"},"methods":[{"name":"eigenfunction_expansion","settings":{"library":true}}]})"), root).archives.front();
        const auto hard = w::executeJob(json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"hard drive","system":{"name":"rpe"},
          "time":{"start":0,"stop":40,"output_step":0.005},"initial_conditions":{"mode":"explicit","values":[[1.2,0]],"count":1,"clusters":1},
          "solver":{"method":"RK45","control_evaluation":"sampled","control_sample_time":0.005},
          "controller":{"kind":"random_pulse","settings":{"model_pulse_duration":0.1,"seed":7,"model_amplitude":2}},"archive":{"enabled":true}})"), root).archives.front();
        json::Value::Object bubble{{"krom", library.generic_u8string()}, {"representation", "constant"}};
        std::string refusal;
        try { (void)w::executePostprocess(postJob("input_map", bubble, {hard}), root); } catch (const std::invalid_argument& error) { refusal = error.what(); }
        check(refusal.find("state_window") != std::string::npos, "a run on which psi is not comparable in size is refused: " + refusal);
        bubble["state_window"] = json::Value::Array{json::Value::Array{0.7, 1.4}, json::Value::Array{-4.0, 4.0}};
        check(c::loadKoopmanModel(w::executePostprocess(postJob("input_map", bubble, {hard}), root).archives.front()).hasControlMap("constant"),
            "the same run inside a state window");

        const auto bare = root / "bare-krom.npz";   // no system attached: nothing says which plant it is of
        c::saveKoopmanModel(bare, c::KoopmanModel(c::polynomialEigenfunctions(2, {0, 0}, {{1.0, 0.0}},
            c::Spectrum::fromContinuousRates({{0.0, 0.0}}), {0.0, 0.0}, {1.0, 1.0})));
        check(w::inputMapDatasets(c::loadKoopmanModel(bare), bare, root).at("status").string() == "unsupported", "a K-ROM without a system");
        std::error_code ignored;
        fs::remove_all(root, ignored);
        std::cout << "input map dataset tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
