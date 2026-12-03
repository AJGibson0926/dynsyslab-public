// SINDy's links to the stages before it and what a child krom keeps (SindyEigenfunctions.cpp,
// CoordinateSindy.cpp), the stage order (Postprocess.cpp), and scaled kroms (KoopmanModel::scaleModes).
#include <dynsyslab/workflow/Postprocess.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchivedDriver.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <filesystem>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace dynsyslab;
namespace json = core::json;
namespace {
using Complex = std::complex<double>;

void check(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

workflow::PostprocessResult postprocess(const std::vector<std::filesystem::path>& sources, const std::string& methods,
                                        const std::filesystem::path& root) {
    auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"sindy-fixes","methods":)" + methods + "}");
    json::Value::Array paths;
    for (const auto& path : sources) paths.emplace_back(path.generic_u8string());
    job.at("sources") = std::move(paths);
    return workflow::executePostprocess(job, root, {});
}

bool refused(const std::function<void()>& action, const std::string& words) {
    try { action(); } catch (const std::exception& error) { return std::string(error.what()).find(words) != std::string::npos; }
    return false;
}

json::Value meta(const std::filesystem::path& path) { return json::parse(core::readNpz(path).metadataJson()); }

std::filesystem::path solve(const std::filesystem::path& root, const char* beta, const char* start) {
    return workflow::executeJob(json::parse(std::string(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve",
        "system":{"name":"duffing","parameters":{"alpha":-1,"beta":)") + beta + R"(,"delta":0.2}},
        "time":{"start":0,"stop":20,"output_step":0.02},
        "initial_conditions":{"mode":"explicit","count":1,"clusters":1,"values":[)" + start + R"(]},
        "solver":{"method":"RK45","rtol":1e-10,"atol":1e-12},"archive":{"enabled":true}})"), root).archives.front();
}
}  // namespace

int main() {
    std::filesystem::path root;
    try {
        root = std::filesystem::temp_directory_path()
             / ("dynsyslab-sindy-fixes-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(root);
        const auto run = solve(root, "0", "[1.0,0.0]"), other = solve(root, "0", "[0.2,0.9]"), hard = solve(root, "1", "[2.0,0.0]");
        const Complex lambda(-0.1, std::sqrt(0.99));

        // Any krom or spectrum a stage publishes gives the next SINDy its eigenvalues, ResDMD's included.
        const auto chain = postprocess({run}, R"([{"name":"resdmd","settings":{"dictionary":{"kind":"linear","constant":false}}},
            {"name":"sindy","settings":{"polynomial_degree":2}}])", root);
        const auto child = core::loadKoopmanModel(chain.archives.back());
        check(child.parent().has_value() && child.liftedDimension() == 2, "[resdmd, sindy] is a child of ResDMD's krom");
        for (const auto rate : child.spectrum().continuousRates())
            check(std::min(std::abs(rate - lambda), std::abs(rate - std::conj(lambda))) < 1e-5, "with ResDMD's eigenvalues");
        check(std::abs(child.spectrum().sampleInterval() - 0.02) < 1e-12, "a child keeps its parent's interval");

        // Contradictory or meaningless choices are errors.
        const auto sindy = [&](const std::string& settings) {
            return [&, settings] { postprocess({run}, R"([{"name":"sindy","settings":)" + settings + "}]", root); };
        };
        check(refused(sindy(R"({"eigenvalues":[[-0.1,1]],"krom":"x.npz"})"), "one of eigenvalues"), "two sources of eigenvalues");
        check(refused(sindy(R"({"eigenvalues":[[-0.1,1]],"modes":[0]})"), "modes selects"), "modes without a spectrum");
        check(refused(sindy(R"({"eigenvalues":[[-0.1,1]],"input_dimension":1})"), "coordinate records"), "input_dimension on states");
        check(refused(sindy(R"({"eigenvalues":[[-0.1,1]],"derivative":{"method":"savitzky_golay"}})"), "finite_difference"),
              "a derivative method with exact rates");

        // A given spectrum's interval survives a row selection; eigenvalues alone take the record's.
        const auto strided = postprocess({run}, R"([{"name":"sindy","settings":{"eigenvalues":[[-0.1,0.99498743710662],[-0.1,-0.99498743710662]],
            "polynomial_degree":2,"sample_stride":10}}])", root);
        check(std::abs(core::loadKoopmanModel(strided.archives.front()).spectrum().sampleInterval() - 0.02) < 1e-12,
              "sample_stride selects rows, not the interval of the eigenvalues");
        // A pooled fit names every record as its origin.
        const auto pooled = postprocess({run, other}, R"([{"name":"sindy","settings":{"pool":true,"eigenvalues":[[-0.1,0.99498743710662]],
            "polynomial_degree":2,"gamma_method":"finite_difference"}}])", root);
        check(core::loadKoopmanModel(pooled.archives.front()).origin().inputs.size() >= 2, "pooled records are all in the origin");

        // Where a polynomial is another function, the parent's input maps and readouts do not carry over.
        {
            const auto hdmd = postprocess({hard}, R"([{"name":"hdmd","settings":{"observable":0,"matrix_size":200,
                "sampling_window":700,"rank":6,"window_alignment":"end"}}])", root).archives.front();
            auto model = core::loadKoopmanModel(hdmd);
            model.setControlMap("constant", core::ConstantControlMap{std::vector<Complex>(model.liftedDimension(), 1.0),
                                                                     model.liftedDimension(), 1, "test"});
            const auto mapped = root / "with-map.npz";
            auto record = meta(hdmd);
            core::saveKoopmanModel(mapped, model, json::dump(record));
            const auto fitted = postprocess({hard}, R"([{"name":"sindy","settings":{"polynomial_degree":3,"krom":")"
                + mapped.generic_u8string() + "\"}}]", root).archives.front();
            const auto result = core::loadKoopmanModel(fitted);
            const auto agreement = meta(fitted).at("agreement");
            check(!agreement.at("flagged_modes").array().empty(), "some modes disagree");
            check(result.controlMaps().empty() && agreement.at("dropped_input_maps").array().size() == 1,
                  "a map of other eigenfunctions is dropped and recorded");
            // position is refitted on the polynomials: it reads their values, not H-DMD's.
            const auto states = core::readNpz(hard).at("values").doubles();
            double error = 0, size = 0;
            for (std::size_t k = 0; k < states.size() / 2; k += 10) {
                const double value = result.reconstruct("position", states.data() + 2 * k)[0].real();
                error += std::pow(value - states[2 * k], 2); size += std::pow(states[2 * k], 2);
            }
            check(std::sqrt(error / size) < 0.9, "readouts are refitted on the evaluated eigenfunctions");
        }

        // scaleModes: the same plant in scaled eigenfunctions.
        {
            auto model = core::loadKoopmanModel(chain.archives.front());  // ResDMD's
            const double x[2] = {0.7, -0.4};
            core::KoopmanModes readout;
            readout.outputs = 1; readout.modes = 2; readout.matrix = {Complex(1, 2), Complex(0.5, -1)};
            model.setReconstruction("probe", readout);
            model.setControlMap("constant", core::ConstantControlMap{{Complex(1, 0), Complex(0, 1)}, 2, 1, "test"});
            core::BilinearControlMap bilinear;
            bilinear.modes = 2; bilinear.inputs = 1; bilinear.provenance = "test";
            bilinear.offsets = {Complex(0.1, 0), Complex(0, 0.2)};
            bilinear.operators = {Complex(1, 0), Complex(2, 1), Complex(0, -1), Complex(3, 0)};
            model.setControlMap("bilinear", bilinear);
            const auto psi = model.evaluate(x);
            const auto y = model.reconstruct("probe", x)[0];
            const auto b = model.controlMap(x, "constant"), bl = model.controlMap(x, "bilinear");
            const std::vector<Complex> factors{Complex(2, 1), Complex(0, -3)};
            model.scaleModes(factors);
            const auto psi2 = model.evaluate(x);
            const auto b2 = model.controlMap(x, "constant"), bl2 = model.controlMap(x, "bilinear");
            check(std::abs(model.reconstruct("probe", x)[0] - y) < 1e-12, "scaled eigenfunctions read the same output");
            for (std::size_t j = 0; j < 2; ++j)
                check(std::abs(psi2[j] - factors[j] * psi[j]) < 1e-12 && std::abs(b2[j] - factors[j] * b[j]) < 1e-12
                      && std::abs(bl2[j] - factors[j] * bl[j]) < 1e-10, "psi and B scale together");
        }

        // A report that quotes another krom's eigenvalues is not the next SINDy's spectrum; an edit's krom is.
        {
            const auto other2 = postprocess({run}, R"([{"name":"resdmd","settings":{"dictionary":{"kind":"polynomial","degree":2}}}])", root).archives.front();
            const auto judged = postprocess({run}, R"([{"name":"resdmd","settings":{"dictionary":{"kind":"linear","constant":false}}},
                {"name":"koopman_validation","settings":{"krom":")" + other2.generic_u8string() + R"("}},
                {"name":"sindy","settings":{"polynomial_degree":2}}])", root).archives.back();
            check(core::loadKoopmanModel(judged).liftedDimension() == 2, "SINDy takes the fit before the validation");
            const auto refit = postprocess({run}, R"([{"name":"krom_refit","settings":{"krom":")" + chain.archives.back().generic_u8string()
                + R"("}},{"name":"sindy","settings":{"polynomial_degree":2,"refit":true}}])", root).archives.back();
            check(core::loadKoopmanModel(refit).parent().has_value(), "a pooled stage's krom reaches the next SINDy");
        }

        // States only: columns in another order and delay pairs of the state's width are not states.
        {
            const auto swapped = postprocess({run}, R"([{"name":"coordinate_transform","settings":{"kind":"columns",
                "columns":["velocity","position"],"store_values":true}}])", root).archives.front();
            const auto pairs = postprocess({run}, R"([{"name":"delay_pairs","settings":{"lags":[0]}}])", root).archives.front();
            for (const auto& record : {swapped, pairs}) {
                check(refused([&] { postprocess({record}, R"([{"name":"sindy","settings":{"eigenvalues":[[-0.1,1]]}}])", root); },
                              "input_space"), "SINDy reads states, or coordinates when told");
                check(refused([&] { postprocess({run}, R"([{"name":"sindy","settings":{"eigenvalues":[[-0.1,1]],"additional_sources":[")"
                    + record.generic_u8string() + "\"]}}]", root); }, "pools states"), "pooled records are states too");
                check(refused([&] { postprocess({record}, R"([{"name":"krom_refit","settings":{"krom":")" + chain.archives.back().generic_u8string()
                    + "\"}}]", root); }, "state trajectories"), "krom_refit reads states");
            }
            check(refused([&] { postprocess({run}, R"([{"name":"sindy","settings":{"eigenvalues":[[-0.1,1]],"additional_sources":[")"
                + hard.generic_u8string() + "\"]}}]", root); }, "mismatch"), "pooled records share one system");
            check(refused([&] { postprocess({run}, R"([{"name":"krom_refit","settings":{}}])", root); }, "krom"), "a missing krom is named");
            check(refused([] { core::readNpz({}); }, "no archive path"), "an empty path is not standard input");
        }

        // A driven system is forced data, and its vector field has the drive.
        {
            const auto driven = workflow::executeJob(json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve",
                "system":{"name":"duffing","parameters":{"alpha":-1,"beta":0,"delta":0.2},
                          "driver":{"amplitude":0.5,"frequency_hz":0.2,"phase_rad":1.0}},
                "time":{"start":0,"stop":10,"output_step":0.01},
                "initial_conditions":{"mode":"explicit","count":1,"clusters":1,"values":[[1.0,0.0]]},
                "solver":{"method":"RK45","rtol":1e-10,"atol":1e-12},"archive":{"enabled":true}})"), root).archives.front();
            check(meta(driven).at("forcing_type").string() == "forced", "a driven solve is forced");
            check(refused([&] { postprocess({driven}, R"([{"name":"dmd","settings":{}}])", root); }, "forced"), "an autonomous fit refuses it");
            // ftle reads the system from the record: its own drive, not the undriven flow. delay_pairs passes both on.
            const auto derived = postprocess({driven}, R"([{"name":"coordinate_transform","settings":{"kind":"identity","store_values":true}}])", root).archives.front();
            check(meta(derived).at("forcing_type").string() == "forced", "a derived record stays forced");
            const auto driver = core::archivedDriver(meta(derived));
            check(driver.amplitude == 0.5 && driver.frequencyHz == 0.2 && driver.phaseRadians == 1.0, "and keeps the driver with its phase");
            check(refused([&] { postprocess({derived}, R"([{"name":"hdmd","settings":{"window":{"delays":2}}}])", root); }, "forced"), "in every fit");
            // Solves archived before they were called forced.
            auto old = core::readNpz(driven);
            auto oldMeta = json::parse(old.metadataJson());
            oldMeta.at("forcing_type") = "free";
            old.arrays["metadata_json"] = core::NpyArray::fromString(json::dump(oldMeta));
            const auto oldPath = root / "old-driven.npz";
            core::writeNpzAtomic(oldPath, old);
            check(refused([&] { postprocess({oldPath}, R"([{"name":"dmd","settings":{}}])", root); }, "forced"), "also in older archives");
        }

        // Stages run in the listed order: a stage over all sources reads what a coordinate change before it
        // wrote (pod_galerkin refuses that record by name: it holds no states).
        check(refused([&] { postprocess({run}, R"([{"name":"coordinate_transform","settings":{"kind":"observable","observable":"position"}},
            {"name":"pod_galerkin","settings":{"use_previous_output":true,"rank":1}}])", root); }, "coordinate-transform"), "listed order");
        check(refused([&] { postprocess({run}, R"([{"name":"hdmd","settings":{"use_previous_output":true}}])", root); },
                      "preceding coordinate_transform"), "use_previous_output without one");
        check(refused([&] { postprocess({run}, R"([{"name":"dmd","settings":{}},{"name":"no_such_method","settings":{}}])", root); },
                      "not native"), "an unknown method fails before anything runs");
        std::filesystem::remove_all(root);
        std::cout << "SINDy fix tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "SINDy fix tests failed: " << error.what() << '\n';
        if (!root.empty()) std::filesystem::remove_all(root);
        return 1;
    }
}
