// history_linearity: psi = xi_1 + i xi_2 is exactly linear in the history coordinates (residual ~ 0), psi = xi_1^2 + i xi_2
// is not, and a quadratic in (xi_1, xi_2) fits it exactly.
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
namespace core = dynsyslab::core;
namespace json = core::json;
using O = json::Value::Object;
using A = json::Value::Array;
void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }
}  // namespace

int main() {
    std::filesystem::path root;
    try {
        root = std::filesystem::temp_directory_path()
             / ("dynsyslab-history-linearity-" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(root);
        std::vector<double> time, xi;
        std::vector<std::complex<double>> psi;
        for (int k = 0; k < 600; ++k) {
            const double t = 0.01 * k, a = std::exp(-0.1 * t) * std::cos(2 * t), b = std::exp(-0.1 * t) * std::sin(2 * t);
            time.push_back(t); xi.insert(xi.end(), {a, b});
            psi.push_back({a, b}); psi.push_back({a * a, b});  // modes 0 and 1
        }
        core::NpzRecord eigen;
        eigen.arrays["training_time"] = core::NpyArray::fromDoubles({time.size()}, time);
        eigen.arrays["eigenfunction_values"] = core::NpyArray::fromComplex({time.size(), 2}, psi);
        eigen.arrays["metadata_json"] = core::NpyArray::fromString(R"({"schema":"dynsyslab.derived/v1","label":"psi"})");
        core::writeNpzAtomic(root / "psi.npz", eigen);
        core::NpzRecord record;
        record.arrays["time"] = core::NpyArray::fromDoubles({time.size()}, time);
        record.arrays["values"] = core::NpyArray::fromDoubles({time.size(), 2}, xi);
        record.arrays["metadata_json"] = core::NpyArray::fromString(R"({"schema":"dynsyslab.trajectory/v1","label":"xi"})");
        core::writeNpzAtomic(root / "xi.npz", record);
        for (const double mode : {0.0, 1.0}) {
            const json::Value job = O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"}, {"label", "linearity"},
                {"sources", A{(root / "psi.npz").generic_u8string(), (root / "xi.npz").generic_u8string()}},
                {"methods", A{O{{"name", "history_linearity"}, {"settings", O{{"mode", mode}, {"quadratic", true}}}}}}};
            const auto result = dynsyslab::workflow::executeJob(job, root);
            const auto meta = json::parse(core::readNpzIndex(result.archives.front()).metadataJson);
            const auto& report = meta.at("history_linearity").array().at(0);
            const double linear = report.at("linear").at("all").number(), quadratic = report.at("quadratic2").at("all").number();
            if (mode == 0.0) require(linear < 1e-10, "xi_1 + i xi_2 is linear in xi");
            else require(linear > 1e-2 && quadratic < 1e-10, "xi_1^2 + i xi_2 needs the quadratic");
        }
        std::error_code ignored; std::filesystem::remove_all(root, ignored);
        std::cout << "history linearity tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "history linearity tests failed: " << error.what() << '\n';
        return 1;
    }
}
