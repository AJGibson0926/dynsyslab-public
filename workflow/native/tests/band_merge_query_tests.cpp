// The chain flip_cascade -> band_merges -> sweep clock on the driven pendulum: no value is copied by hand.
// Reference: homoclinic tangency of the period-1 saddle (docs/architecture/MAP_RENORMALIZATION.md).
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace json = dynsyslab::workflow::json;
namespace fs = std::filesystem;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

int main() {
    const auto root = fs::temp_directory_path() / "dynsyslab-band-merge-query";
    try {
        fs::remove_all(root);
        fs::create_directories(root);
        auto query = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
            "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
                      "driver":{"amplitude":2.385,"frequency_hz":0.15915494309189535,"phase_radians":0}},
            "initial_state":[-1.5707963267948966,0],"angle_components":[0],"steps_per_period":256,
            "amplitude_range":[2.385,2.43675],"initial_step":0.001,"levels":5,"settle_periods":2000})");
        const auto cascade = dynsyslab::workflow::evaluateAnalyticQuery(query);
        require(cascade.at("flips").array().size() == 5, "five flips");

        auto merges = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"band_merges",
            "map":{"kind":"forced"},"angle_components":[0],"levels":1,"predict":4})");
        merges.at("system") = query.at("system");
        merges.at("cascade") = cascade;
        const auto report = dynsyslab::workflow::evaluateAnalyticQuery(merges);
        const auto& located = report.at("merges").array();
        require(located.size() == 1 && located[0].at("error").isNull(), "the first merge is located from the cascade alone");
        const double merge = located[0].at("parameter").number(), predicted = report.at("prediction").at("merges").array()[0].number();
        std::cout << "merge " << merge / 2.25 << " predicted " << predicted / 2.25 << " refinement "
                  << located[0].at("refinement").number() << '\n';
        const double accumulation = report.at("prediction").at("accumulation").number();
        require(std::abs(accumulation / 2.25 - 1.08284027060) < 1e-7, "accumulation point");
        require(std::abs(merge - predicted) < 0.02 * (merge - accumulation), "located and predicted merges agree");
        require(report.at("clock").at("merges").array()[0].number() == merge, "the clock prefers the located merge");
        require(report.at("clock").at("merges").array().size() == 4, "and keeps the predicted ones");

        const auto file = root / "merges.json";
        std::ofstream(file) << json::dump(report);
        const auto clock = dynsyslab::workflow::writeSweepClock(root, file, "", 2.25);
        require(clock.at("flips").array().size() == 5 && clock.at("merges").array().size() == 4, "clock marks");
        require(std::abs(clock.at("accumulation").number() - accumulation / 2.25) < 1e-15, "clock accumulation, scaled");
        fs::remove_all(root);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        std::error_code ignored;
        fs::remove_all(root, ignored);
        return 1;
    }
}
