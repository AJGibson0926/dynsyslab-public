// The domain_field job: a function on a grid of its domain, the Koopman action of the flow on it,
// and a push-forward through a coordinate map, archived as dynsyslab.grid-field/v1.
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/GridFieldArchive.hpp>
#include <dynsyslab/core/HistoryObservationArchive.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
namespace core = dynsyslab::core;
namespace json = core::json;
using O = json::Value::Object;
using A = json::Value::Array;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

core::GridFieldSeries run(const std::filesystem::path& source, const std::filesystem::path& root, O settings) {
    const json::Value job = O{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "postprocess"}, {"label", "domain"},
        {"sources", A{source.generic_u8string()}},
        {"methods", A{O{{"name", "domain_field"}, {"enabled", true}, {"settings", std::move(settings)}}}},
        {"archive", O{{"enabled", true}}}};
    const auto result = dynsyslab::workflow::executeJob(job, root);
    return core::readGridFieldArchive(core::readNpz(result.archives.front()));
}

}  // namespace

int main() {
    std::filesystem::path root;
    try {
        root = std::filesystem::temp_directory_path()
             / ("dynsyslab-domain-field-" + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
        std::filesystem::create_directories(root);
        const auto sourcePath = root / "trajectory.npz";
        core::NpzRecord source;
        source.arrays["time"] = core::NpyArray::fromDoubles({3}, std::vector<double>{0, 0.1, 0.2});
        source.arrays["values"] = core::NpyArray::fromDoubles({3, 2}, std::vector<double>{1, 0, 0.99, -0.1, 0.98, -0.2});
        source.arrays["metadata_json"] = core::NpyArray::fromString(
            R"({"schema":"dynsyslab.trajectory/v1","label":"source","system":"harmonic_oscillator","system_preset":"undamped","resolved_system_parameters":{"mass_kg":1,"stiffness_n_m":4,"damping_kg_s":0},"integration_form":"dimensional"})");
        core::writeNpzAtomic(sourcePath, source);
        const json::Value box = O{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 11.0}};

        // Evaluate: g = x^2 + v on the grid.
        const auto plain = run(sourcePath, root / "evaluate", {{"function", O{{"expression", "position^2 + velocity"}}}, {"domain", box}});
        const auto& field = plain.frames.front();
        require(field.grid.size() == 121 && std::abs(field.value(0).real() - 0.0) < 1e-12, "evaluate on the grid");
        require(plain.metadata.at("schema").string() == "dynsyslab.grid-field/v1", "grid-field archive");

        // |grad g| = sqrt(4 x^2 + 1), and divide_by scales it by |divisor|.
        const auto norm = run(sourcePath, root / "norm", {{"function", O{{"expression", "position^2 + velocity"}}}, {"domain", box},
            {"operation", "gradient_norm"}, {"divide_by", A{0.0, 2.0}}});
        const auto& gradient = norm.frames.front();
        for (std::size_t k = 0; k < gradient.grid.size(); ++k) {
            double q[2];
            gradient.grid.point(k, q);
            require(std::abs(gradient.value(k).real() - std::sqrt(4 * q[0] * q[0] + 1) / 2) < 1e-9, "scaled gradient norm");
        }

        // Conformal distortion of the oscillator's eigenfunction psi = v + 2 i x: D = 5/4 in (x, v), 1 in (2 x, v),
        // where psi is the holomorphic v + i (2x) and its phase changes only along the level sets of |psi| (no shear).
        for (const double scale : {1.0, 2.0}) {
            const auto conformal = run(sourcePath, root / ("conformal" + std::to_string(int(scale))), {{"function", O{{"library", A{"mode"}}}},
                {"domain", box}, {"operation", "conformal_distortion"}, {"scales", A{scale, 1.0}}});
            const auto& d = conformal.frames.front();
            require(d.outputs == 2 && !d.complexValued, "distortion and shear share per function");
            for (std::size_t k = 0; k < d.grid.size(); ++k) {
                require(std::abs(d.value(k, 0).real() - (scale == 1.0 ? 1.25 : 1.0)) < 1e-6, "conformal distortion");
                if (scale == 2.0) require(std::abs(d.value(k, 1).real()) < 1e-6, "no shear");
            }
        }

        // Koopman action: the energy k x^2 + m v^2 is invariant, and x o Phi^t is the exact rotation.
        const auto energy = run(sourcePath, root / "action", {{"function", O{{"expression", "stiffness_n_m*position^2 + mass_kg*velocity^2"}}},
            {"domain", box}, {"operation", "koopman_action"}, {"time_step", 0.25}, {"steps", 3.0}, {"maximum_step", 1e-3}});
        require(energy.frames.size() == 4 && std::abs(energy.frameTime[3] - 0.75) < 1e-12, "one frame per step");
        for (std::size_t k = 0; k < 121; ++k)
            require(std::abs(energy.frames[3].value(k) - energy.frames[0].value(k)) < 1e-8, "invariant under the Koopman action");

        // Push-forward of x through h = (x^2, v): two-valued fibres are conflicts; u < 0 has no preimage.
        const auto pushed = run(sourcePath, root / "push", {{"function", O{{"expression", "position"}}},
            {"map", O{{"expression", A{"position^2", "velocity"}}}}, {"operation", "push_forward"}, {"domain", box},
            {"target", O{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 11.0}}}, {"tolerance", 0.05}});
        const auto& p = pushed.frames.front();
        require(p.count(core::GridStatus::conflict) > 0 && p.count(core::GridStatus::noPreimage) > 0, "push-forward status");
        require(!p.spread.empty() && !p.counts.empty(), "push-forward keeps the fibre spread and counts");

        // A stored field (the first result, g = x^2 + v) pushed through h = (x^2, v) onto cells finer than the samples: g
        // factors through h, so the mirror samples (+-x, v) share a cell and a value and nothing conflicts.
        std::filesystem::path stored;
        for (const auto& entry : std::filesystem::recursive_directory_iterator(root / "evaluate"))
            if (entry.path().extension() == ".npz") stored = entry.path();
        const auto fromField = run(sourcePath, root / "stored", {{"function", O{{"field", stored.generic_u8string()}}},
            {"map", O{{"expression", A{"position^2", "velocity"}}}}, {"operation", "push_forward"},
            {"target", O{{"lower", A{0.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 101.0}}}, {"tolerance", 1e-9}});
        const auto& s = fromField.frames.front();
        require(s.count(core::GridStatus::conflict) == 0 && s.count(core::GridStatus::valid) > 0, "a stored field pushes forward");

        // Lift: (x^2, v) folds x onto -x; with x itself as the third coordinate the two sheets separate.
        const auto lifted = run(sourcePath, root / "lift", {{"function", O{{"expression", "position"}}},
            {"map", O{{"expression", A{"position^2", "velocity"}}}}, {"operation", "lift"}, {"height", 0.0},
            {"domain", O{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 61.0}}}});
        const auto& report = lifted.metadata.at("lift");
        require(report.at("overlap_2d").number() > 0.5 && report.at("crossing_3d").number() < 0.01, "the third coordinate unfolds");
        require(report.at("minority_orientation_share").number() > 0.4, "both orientations of a fold");

        // History map: x through a frozen 3-delay window of position on the unforced oscillator, w = 2. Each xi is a
        // linear function of the state, so x is a function of xi and pushes forward without conflicts.
        core::HankelLeftBasis basis;
        basis.rows = 3;
        basis.rank = 2;
        basis.leftSingularVectors = {0.2, -0.5, 0.6, 0.1, -0.3, 0.8};
        basis.singularValues = {2.0, 0.5};
        const auto transformPath = root / "basis.npz";
        core::saveFrozenHistoryTransform(transformPath, core::FrozenHistoryTransform(basis, 0.1, {}, "position"));
        const auto history = run(sourcePath, root / "history", {{"function", O{{"expression", "position"}}},
            {"map", O{{"history", O{{"transform_archive", transformPath.generic_u8string()}}}}}, {"operation", "push_forward"},
            {"domain", box}, {"oversampling", 1.0}, {"target", O{{"points", 7.0}}}, {"tolerance", 0.2}});
        const auto& hf = history.frames.front();
        require(hf.count(core::GridStatus::valid) > 0, "history push-forward has valid cells");
        require(history.metadata.at("domain_field_settings").at("map").at("history").at("transform_archive").string()
                    == transformPath.generic_u8string(), "the archive records the history transform");
        // Any scalar function of the state can be the measurement, and the latent coordinates can be picked.
        const auto picked = run(sourcePath, root / "picked", {{"function", O{{"expression", "position"}}},
            {"map", O{{"history", O{{"transform_archive", transformPath.generic_u8string()},
                {"observable", O{{"expression", "position^3 + velocity"}}}, {"coordinates", A{1.0, 0.0}}}}}},
            {"operation", "lift"}, {"height", 1.0}, {"domain", box}});
        require(picked.metadata.at("lift").at("names").array()[0].string() == "xi_2", "picked latent coordinates");

        // continued from the equations (no catalogue entry needed) agrees with Van der Pol's catalogue series: the same
        // Poincare series of the slowest mode, its left eigenvector normalized the same way, continued backward.
        const auto vdpPath = root / "vdp.npz";
        core::NpzRecord vdp;
        vdp.arrays["time"] = core::NpyArray::fromDoubles({2}, std::vector<double>{0, 0.1});
        vdp.arrays["values"] = core::NpyArray::fromDoubles({2, 2}, std::vector<double>{0.5, 0, 0.5, 0.05});
        vdp.arrays["metadata_json"] = core::NpyArray::fromString(
            R"({"schema":"dynsyslab.solution/v1","label":"vdp","system":"van_der_pol","system_preset":"","resolved_system_parameters":{"mu":1},"integration_form":"dimensional"})");
        core::writeNpzAtomic(vdpPath, vdp);
        const json::Value small = O{{"lower", A{-1.0, -1.0}}, {"upper", A{1.0, 1.0}}, {"points", 9.0}};
        const auto library = run(vdpPath, root / "library", {{"function", O{{"continued", O{{"library", "principal"}}}}}, {"domain", small}});
        const auto derived = run(vdpPath, root / "derived", {{"function", O{{"continued", O{{"equilibrium", A{0.1, 0.0}}, {"mode", 0.0}}}}},
                                                             {"domain", small}});
        const auto& a = library.frames.front();
        const auto& b = derived.frames.front();
        std::size_t compared = 0;
        for (std::size_t k = 0; k < a.grid.size(); ++k)
            if (a.status[k] == core::GridStatus::valid && b.status[k] == core::GridStatus::valid) {
                require(std::abs(a.value(k) - b.value(k)) < 1e-6 * (1 + std::abs(a.value(k))), "series from the equations = catalogue series");
                ++compared;
            }
        require(compared > 20, "continued from the equations is defined inside the cycle");
        std::filesystem::remove_all(root);
        std::cout << "domain field tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        if (!root.empty()) std::filesystem::remove_all(root);
        return 1;
    }
}
