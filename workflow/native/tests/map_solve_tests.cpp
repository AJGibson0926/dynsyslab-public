// Map solves (MapSolve.cpp) through the job runner, and the maps in the system catalogue (core/IntervalMapSystems.hpp).
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/IntervalMapSystems.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/workflow/SystemResolution.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
namespace c = dynsyslab::core;
namespace w = dynsyslab::workflow;
namespace json = w::json;
namespace fs = std::filesystem;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    try {
        std::size_t maps = 0;
        for (const auto& system : c::availableSystems()) maps += system.family == "map" && system.stateDimension == 1;
        require(maps == 12, "twelve maps in the catalogue, found " + std::to_string(maps));
        const auto definition = w::resolveSystemDefinition({"tent_map", "", {{"s", 1.5}}});
        require(definition.descriptor.family == "map" && definition.configuration.parameters.at("s") == 1.5, "tent map resolves");
        bool refused = false;
        try { (void)c::resolveIntervalMapSystem({"logistic_map", "", {{"r", 5}}}); } catch (const std::invalid_argument&) { refused = true; }
        require(refused, "r = 5 is refused");

        const auto root = fs::temp_directory_path() / ("dynsyslab-map-solve-" + std::to_string(std::rand()));
        const auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"logistic",
            "system":{"name":"logistic_map","family":"map","parameters":{"r":3.2}},
            "time":{"start":0,"stop":200,"output_step":1},
            "initial_conditions":{"mode":"explicit","values":[0.1,0.9],"count":2,"clusters":1},
            "archive":{"enabled":true}})");
        const auto run = w::executeJob(job, root);
        require(run.archives.size() == 2, "two orbits archived");
        const auto record = c::readNpz(run.archives.front());
        const auto values = record.arrays.at("values").doubles();
        require(values.size() == 201 && values.front() == 0.1, "orbit from 0.1 of 201 points");
        // Period 2 of r = 3.2: x = (r + 1 +- sqrt((r - 3)(r + 1))) / (2 r).
        const double high = (4.2 + std::sqrt(0.2 * 4.2)) / 6.4;
        require(std::abs(std::max(values[199], values[200]) - high) < 1e-9, "settles on the period-2 orbit");
        require(record.metadataJson().find("\"system_family\":\"map\"") != std::string::npos, "metadata names the map family");
        std::error_code ignored;
        fs::remove_all(root, ignored);
    } catch (const std::exception& error) {
        std::cerr << "map solve tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "map solve tests passed\n";
    return 0;
}
