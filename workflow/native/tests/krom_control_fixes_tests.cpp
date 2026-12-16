// Krom editing, input-map, readout, estimation and control-score steps: settings that are read or refused, maps
// and readouts that stay consistent, provenance of the published kroms (2026-11-29 audit).
#include "BilinearTestSupport.hpp"

#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/HeldInputKernel.hpp>

#include <algorithm>

namespace {
using namespace bilinear_test;
using J = json::Value;

J job(const char* method, J settings, const std::vector<fs::path>& sources) { return postJob(method, std::move(settings), sources); }
fs::path run(const char* method, J settings, const std::vector<fs::path>& sources, const fs::path& root) {
    return w::executePostprocess(job(method, std::move(settings), sources), root).archives.front();
}
template <class F> void refuses(F f, const std::string& why) {
    ++checks;
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error("accepted: " + why);
}
J metadataOf(const fs::path& path) { return json::parse(c::readNpz(path).metadataJson()); }

const Complex kRate(-0.4, 2.0), kB(0.7, 0.2);

// psi_1 = x + i v and its conjugate, with a readout of x that carries an offset.
c::KoopmanModel pairKrom(bool physical = true) {
    auto fit = c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {1.0, {0, 1}, 1.0, {0, -1}},
        c::Spectrum::fromContinuousRates({kRate, std::conj(kRate)}), {0, 0}, {1, 1});
    auto model = physical ? c::KoopmanModel(std::move(fit), duffing(0.0)) : c::KoopmanModel(std::move(fit), 1);
    model.setReconstruction("state", {{0.5, 0.5, {0, -0.5}, {0, 0.5}}, 2, 2});
    return model;
}

// A forced record psi' = lambda psi + B u, inputs held for one sample; its metadata is a sampled Duffing solve's.
fs::path forcedRecord(const fs::path& root, const fs::path& like, const std::string& name) {
    auto archive = c::readNpz(like);
    const std::size_t n = 120;
    const double dt = 0.02;
    std::vector<double> time, states, inputs;
    std::mt19937 random(3);
    std::uniform_real_distribution<double> draw(-1, 1);
    Complex psi(0.3, -0.1);
    for (std::size_t k = 0; k < n; ++k) {
        time.push_back(dt * double(k)); inputs.push_back(draw(random));
        states.insert(states.end(), {psi.real(), psi.imag()});
        psi = std::exp(kRate * dt) * psi + kB * inputs.back() * c::heldInputKernel(kRate, 0.0, dt);
    }
    c::NpzRecord record;
    record.arrays["time"] = c::NpyArray::fromDoubles({n}, time);
    record.arrays["values"] = c::NpyArray::fromDoubles({n, 2}, states);
    record.arrays["control_values"] = c::NpyArray::fromDoubles({n, 1}, inputs);
    record.arrays["metadata_json"] = archive.arrays.at("metadata_json");
    const auto path = root / (name + ".npz");
    c::writeNpzAtomic(path, record);
    return path;
}

void inputMaps(const fs::path& root, const fs::path& forced) {
    const auto krom = root / "pair.npz";
    c::saveKoopmanModel(krom, pairKrom());
    const J base = J::Object{{"krom", krom.generic_u8string()}, {"representation", "constant"}};
    const auto with = [&](const char* key, J value) { auto s = base; s.object()[key] = std::move(value); return s; };
    for (const char* fit : {"controlled_residual", "multistep_output", "held_input"}) {
        const auto fitted = c::loadKoopmanModel(run("input_map", with("fit", fit), {forced}, root));
        const auto B = fitted.controlMapFromLifted({0.0, 0.0}, "constant");
        check(std::abs(B[0] - kB) < 1e-7 && std::abs(B[1] - std::conj(kB)) < 1e-7, std::string("B by ") + fit);
    }
    refuses([&] { (void)run("input_map", with("drift", "affine"), {forced}, root); }, "drift without held_input");
    auto analytic = J(J::Object{{"krom", krom.generic_u8string()}, {"representation", "exact"}, {"map_name", "mine"}});
    refuses([&] { (void)run("input_map", analytic, {}, root); }, "map_name of an analytic map");

    // klqe: a forced record needs the name of its input map, and uses it.
    const auto mapped = run("input_map", with("fit", "held_input"), {forced}, root);
    J::Object estimate{{"krom", mapped.generic_u8string()}, {"measurement", "state"}, {"output_reconstruction", "state"},
                       {"process_variance", 1e-4}, {"measurement_variance", 1.0}, {"initial_estimate", "truth"}};
    refuses([&] { (void)run("klqe", estimate, {forced}, root); }, "klqe of a forced record without control_map");
    estimate["control_map"] = "constant";
    const auto known = c::readNpz(run("klqe", estimate, {forced}, root)).at("state_rmse").doubles();
    estimate["control_map"] = "none";
    const auto blind = c::readNpz(run("klqe", estimate, {forced}, root)).at("state_rmse").doubles();
    check(known[0] < 1e-6 && blind[0] > 1e-2, "klqe with the recorded input");
    check(c::readNpz(run("klqe", estimate, {forced}, root)).at("estimator_gain").shape[0] == 2, "one block per pair");

    // observability is a report, also of a pair that no estimator can see.
    auto hidden = pairKrom();
    hidden.setReconstruction("nothing", {{0.0, 0.0}, 1, 2});
    auto growing = c::KoopmanModel(c::polynomialEigenfunctions(2, {1, 0}, {1.0}, c::Spectrum::fromContinuousRates({0.5}), {0, 0}, {1, 1}), duffing(0.0));
    growing.setReconstruction("nothing", {{0.0}, 1, 1});
    const auto unseen = root / "unseen.npz";
    c::saveKoopmanModel(unseen, growing);
    auto sensor = c::readNpz(forced);
    sensor.arrays["nothing"] = c::NpyArray::fromDoubles({120, 1}, std::vector<double>(120, 0.0));
    const auto sensorPath = root / "sensor.npz";
    c::writeNpzAtomic(sensorPath, sensor);
    const auto report = run("observability", J::Object{{"krom", unseen.generic_u8string()}, {"measurement", "nothing"}}, {sensorPath}, root);
    check(c::dataObjectKind(c::readNpz(report).metadataJson()) == c::object_kind::report
          && metadataOf(report).at("observability_rank").number() == 0, "observability of an undetectable pair");
}

void editing(const fs::path& root) {
    // Recentring keeps B(x) of constant and bilinear maps, and needs an equilibrium.
    auto model = c::KoopmanModel(c::polynomialEigenfunctions(2, {0, 0, 1, 0, 0, 1}, {0.5, 1.0, 0.0, -0.25, 0.0, 1.0},
        c::Spectrum::fromContinuousRates({{-1.0, 0.0}, {-2.0, 0.0}}), {0, 0}, {1, 1}), duffing(0.0));
    model.setControlMap("constant", c::ConstantControlMap{{1.0, 2.0}, 2, 1, "test"});
    model.setControlMap("bilinear", c::BilinearControlMap{{3.0, 4.0, 5.0, 6.0}, {7.0, 8.0}, {}, 2, 1, "test"});
    for (std::size_t j = 0; j < 2; ++j) model.setResidual(j, c::EigenpairResidual{0.1, c::residual_definition::oneStep, c::residual_scope::empiricalTraining});
    const auto source = root / "shifted.npz";
    c::saveKoopmanModel(source, model);
    const auto moved = run("krom_recenter", J::Object{{"target_state", J::Array{0.0, 0.0}}}, {source}, root);
    const auto after = c::loadKoopmanModel(moved);
    const double x[2]{0.3, -0.7}, origin[2]{0.0, 0.0};
    check(std::abs(after.evaluate(origin)[0]) < 1e-14, "psi(x*) = 0");
    for (const char* name : {"constant", "bilinear"}) {
        const auto before = model.controlMap(x, name), now = after.controlMap(x, name);
        for (std::size_t j = 0; j < 2; ++j) check(std::abs(before[j] - now[j]) < 1e-12, std::string("B after recentring: ") + name);
    }
    check(!after.spectrum().hasResiduals(), "residuals of the old functions are dropped");
    check(metadataOf(moved).at("method").string() == "krom_recenter", "the edit names its own method");
    refuses([&] { (void)run("krom_recenter", J::Object{{"target_state", J::Array{1.0, 0.5}}}, {source}, root); }, "recentring away from an equilibrium");

    // lifted_split of a pair with another scale, and of a mode without its partner.
    const Complex ratio(2.0, -1.0);
    auto scaled = c::KoopmanModel(c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {1.0, {0, 1}, ratio, -ratio * Complex(0, 1)},
        c::Spectrum::fromContinuousRates({kRate, std::conj(kRate)}), {0, 0}, {1, 1}), duffing(0.0));
    const auto pair = root / "scaled.npz", single = root / "single.npz";
    c::saveKoopmanModel(pair, scaled);
    const J readouts = J::Object{{"readouts", J::Array{J::Object{{"name", "split"}, {"kind", "lifted_split"}}}}};
    const auto split = c::loadKoopmanModel(run("krom_readout", readouts, {pair}, root));
    const auto psi = split.evaluate(x);
    const auto rows = split.reconstruct("split", x);
    for (std::size_t j = 0; j < 2; ++j)
        check(std::abs(rows[2 * j] - psi[j].real()) < 1e-12 && std::abs(rows[2 * j + 1] - psi[j].imag()) < 1e-12, "lifted_split rows");
    c::saveKoopmanModel(single, scaled.extract({0}));
    refuses([&] { (void)run("krom_readout", readouts, {single}, root); }, "Re and Im of a complex mode without its partner");

    // kind "fit": a system observable fitted to the eigenfunctions over given states. Re and Im of this pair span x, so
    // the state comes back exactly; the estimator's "Use in estimation" fits the echo and the state the same way.
    const J fit = J::Object{{"readouts", J::Array{J::Object{{"name", "state"}, {"kind", "fit"},
        {"states", J::Array{J::Array{0.1, 0.2}, J::Array{0.3, -0.4}, J::Array{-0.5, 0.2}, J::Array{0.7, 0.1}, J::Array{-0.2, -0.6}}}}}}};
    const auto fitted = c::loadKoopmanModel(run("krom_readout", fit, {pair}, root));
    const auto decoded = fitted.reconstruct("state", x);
    check(decoded.size() == 2 && std::abs(decoded[0] - x[0]) < 1e-6 && std::abs(decoded[1] - x[1]) < 1e-6, "a fitted state readout decodes x");
    refuses([&] { (void)run("krom_readout", J(J::Object{{"readouts", J::Array{J::Object{{"name", "nothing"}, {"kind", "fit"}, {"states", J::Array{}}}}}}), {pair}, root); },
        "a fit without states");
}

void readouts(const fs::path& root, const fs::path& forced) {
    const auto krom = root / "readout-krom.npz", other = root / "other-krom.npz";
    c::saveKoopmanModel(krom, pairKrom());
    c::saveKoopmanModel(other, c::KoopmanModel(c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {1.0, 0.0, 0.0, 1.0},
        c::Spectrum::fromContinuousRates({{-1.0, 0.0}, {-2.0, 0.0}}), {0, 0}, {1, 1}), duffing(0.0)));
    // Array route: another krom's Psi, and a validation source it cannot use.
    c::NpzRecord arrays;
    std::vector<Complex> psi;
    std::vector<double> y;
    for (int k = 0; k < 30; ++k) { const Complex z(std::cos(0.3 * k), std::sin(0.4 * k)); psi.insert(psi.end(), {z, std::conj(z)}); y.push_back(1.0 + z.real()); }
    arrays.arrays["time"] = c::NpyArray::fromDoubles({30}, std::vector<double>(30, 0.0));
    arrays.arrays["eigenfunction_values"] = c::NpyArray::fromComplex({30, 2}, psi);
    arrays.arrays["continuous_eigenvalues"] = c::NpyArray::fromComplex({2}, {kRate, std::conj(kRate)});
    arrays.arrays["y"] = c::NpyArray::fromDoubles({30}, y);
    arrays.arrays["metadata_json"] = c::NpyArray::fromString("{}");
    const auto measured = root / "measured.npz";
    c::writeNpzAtomic(measured, arrays);
    J::Object settings{{"krom", krom.generic_u8string()}, {"observable", "y"}, {"observable_array", "y"}};
    const auto biased = c::loadKoopmanModel(run("observable_reconstruction", settings, {measured}, root));
    settings["intercept"] = true;
    const auto exact = c::loadKoopmanModel(run("observable_reconstruction", settings, {measured}, root));
    check(biased.reconstruction("y").relativeResidual > 0.1 && exact.reconstruction("y").relativeResidual < 1e-12
          && std::abs(exact.reconstruction("y").offset.at(0) - 1.0) < 1e-12, "readout intercept");
    settings["quality"] = J::Object{{"validation_source", forced.generic_u8string()}};
    refuses([&] { (void)run("observable_reconstruction", settings, {measured}, root); }, "validation_source in the array route");
    settings.erase("quality");
    settings["krom"] = other.generic_u8string();
    refuses([&] { (void)run("observable_reconstruction", settings, {measured}, root); }, "another krom's eigenfunction values");

    // A rollout without its readout is refused; its error is of the same quantity.
    refuses([&] { (void)run("krom_rollout", J::Object{{"krom", other.generic_u8string()}}, {forced}, root); }, "krom_rollout without the readout");
    const auto rollout = metadataOf(run("krom_rollout", J::Object{{"krom", krom.generic_u8string()}}, {forced}, root));
    check(!rollout.at("relative_l2_error").isNull() && rollout.at("coordinate_names").array().size() == 2, "rollout of the state");
    auto two = pairKrom();
    two.setReconstruction("pair", two.reconstruction("state"));
    const auto twoPath = root / "two-readouts.npz";
    c::saveKoopmanModel(twoPath, two);
    const auto unrelated = metadataOf(run("krom_rollout", J::Object{{"krom", twoPath.generic_u8string()}, {"reconstruction", "pair"}}, {forced}, root));
    check(unrelated.at("relative_l2_error").isNull(), "no error against another quantity");

    // Transfer: each donor mode once.
    auto donor = c::KoopmanModel(c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {1.0, 0.0, 0.0, 1.0},
        c::Spectrum::fromContinuousRates({{-1.0, 0.0}, {-5.0, 0.0}}), {0, 0}, {1, 1}), duffing(0.0));
    donor.setReconstruction("state", {{1.0, 0.0, 0.0, 1.0}, 2, 2});
    auto target = c::KoopmanModel(c::polynomialEigenfunctions(2, {1, 0, 0, 1}, {1.0, 0.0, 1.0, 0.0, 0.0, 1.0},
        c::Spectrum::fromContinuousRates({{-1.0, 0.0}, {-1.01, 0.0}, {-5.0, 0.0}}), {0, 0}, {1, 1}), duffing(0.0));
    const auto donorPath = root / "donor.npz", targetPath = root / "target.npz";
    c::saveKoopmanModel(donorPath, donor);
    c::saveKoopmanModel(targetPath, target);
    const auto transferred = run("reconstruction_transfer", J::Object{{"krom", targetPath.generic_u8string()}, {"source_krom", donorPath.generic_u8string()}}, {forced}, root);
    const auto moved = c::loadKoopmanModel(transferred).reconstruction("state");
    check(std::abs(moved.matrix[0] - 1.0) < 1e-12 && moved.matrix[1] == Complex{} && moved.relativeResidual < 1e-12, "one donor per mode");
    check(metadataOf(transferred).at("unmatched_modes").array().size() == 1, "the unmatched mode is listed");
}

void publishing(const fs::path& root, const fs::path& forced) {
    // Two H-DMD-like kroms compared: a report, with the settings both record.
    const auto a = root / "a.npz", b = root / "b.npz";
    c::saveKoopmanModel(a, pairKrom());
    c::saveKoopmanModel(b, pairKrom().extract({1, 0}));
    J::Object settings{{"names", J::Array{"a", "b"}}, {"require_identical_settings", false}};
    const auto compared = run("observable_spectrum_comparison", settings, {a, b}, root);
    check(c::dataObjectKind(c::readNpz(compared).metadataJson()) == c::object_kind::report, "a spectrum comparison is a report");
    settings["require_identical_settings"] = true;
    refuses([&] { (void)run("observable_spectrum_comparison", settings, {a, b}, root); }, "spectra that record no settings to compare");

    // control_score reads interval-held inputs and keeps its metrics from being overwritten.
    auto held = c::readNpz(forced);
    auto inputs = held.at("control_values").doubles();
    inputs.pop_back();
    held.arrays.erase("control_values");
    held.arrays["control_interval_values"] = c::NpyArray::fromDoubles({inputs.size(), 1}, inputs);
    const auto heldPath = root / "held.npz", referencePath = root / "reference.npz";
    c::writeNpzAtomic(heldPath, held);
    c::NpzRecord reference;
    reference.arrays["time"] = c::NpyArray::fromDoubles({2}, {0.0, 10.0});
    reference.arrays["target_values"] = c::NpyArray::fromDoubles({2, 2}, {0, 0, 0, 0});
    reference.arrays["metadata_json"] = c::NpyArray::fromString("{}");
    c::writeNpzAtomic(referencePath, reference);
    J::Object score{{"reference", referencePath.generic_u8string()}};
    const auto scored = c::readNpz(run("control_score", score, {heldPath}, root));
    check(scored.at("peak_drive").doubles()[0] > 0.5 && std::isnan(scored.at("drive_relative_error").doubles()[0]), "interval inputs, no reference drive");
    score["run_values"] = J::Object{{"peak_drive", J::Array{1.0}}};
    refuses([&] { (void)run("control_score", score, {heldPath}, root); }, "run_values named like a metric");
}

}  // namespace

int main() {
    const auto root = fs::temp_directory_path() / ("dynsyslab-krom-control-fixes-"
        + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::error_code ignored;
    try {
        fs::create_directories(root);
        const auto forced = forcedRecord(root, forcedDuffing(root / "template", 0.0, 0.2), "forced");
        inputMaps(root, forced);
        editing(root);
        readouts(root, forced);
        publishing(root, forced);
        fs::remove_all(root, ignored);
        std::cout << "dynsyslab_krom_control_fixes_tests: PASS (" << checks << " checks)\n";
        return 0;
    } catch (const std::exception& error) {
        fs::remove_all(root, ignored);
        std::cerr << "dynsyslab_krom_control_fixes_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
