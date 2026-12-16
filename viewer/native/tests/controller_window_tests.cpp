// What the controller windows ask of the pipeline (src/ControllerJob.hpp) and how a loop along a target is drawn
// (src/LoopAlongTargetPayload.hpp), on a loop known in closed form: L = k(t) / s(s + 1), k = 1 + t.
#include "../src/ControllerJob.hpp"
#include "../src/LoopAlongTargetPayload.hpp"

#include <dynsyslab/core/ControlDefaults.hpp>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace c = dynsyslab::core;
using J = dsl::json::Value;
namespace {
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

dsl::ControllerValues defaults(const std::string& kind, const dsl::ControllerPlant& plant) {
    dsl::ControllerValues out;
    for (const auto& f : dsl::controllerFields(kind, plant)) out[f.key] = f.value;
    return out;
}

bool refused(const std::function<void()>& call) {
    try { call(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
}  // namespace

int main() {
    try {
        dsl::ControllerPlant plant;
        plant.krom = "k.npz"; plant.system = "duffing"; plant.parameters = {{"alpha", 1.0}}; plant.states = {"x", "v"}; plant.rest = {1, 0};
        plant.representations = {"exact", "fitted"}; plant.readouts = {"state"}; plant.modes = 2;
        for (const char* law : {"klqr", "kpid", "kmpc"}) { c::SystemConfiguration system; system.identifier = plant.system; plant.defaults[law] = c::controlDefaults(law, system); }
        for (const auto& kind : dsl::controllerKinds()) {
            const auto values = defaults(kind.id, plant);
            const auto job = dsl::controllerLoopsJob(kind.id, plant, values);
            const auto& settings = job.at("methods").array().at(0).at("settings");
            const auto& law = settings.at("controller");
            require(job.at("sources").array().at(0).string() == "k.npz" && law.at("settings").at("krom").string() == "k.npz", "the K-ROM is the source");
            require(settings.at("times").at("count").number() == 41 && law.at("target").at("kind").string() == "waveform", "a grid of times on a moving target");
            require(law.at("kind").string() == (kind.id.rfind("klqr", 0) == 0 ? "klqr" : kind.id), "the law's kind");
            const bool weights = !law.at("settings").at("Q").isNull();
            require(weights == (kind.id != "kpid"), "KPID takes gains, the others weights");
            require(settings.at("solver").at("control_sample_time").number(0) == 0.002, "the clock of the earlier runs");
            require(dsl::controllerRunJob(kind.id, plant, values).at("kind").string() == "solve", "the same law can be run");
        }
        auto values = defaults("klqr", plant);
        values["loop_rate"] = "2, 8"; values["Q"] = "1 2";
        const auto edited = dsl::controllerLoopsJob("klqr", plant, values).at("methods").array().at(0).at("settings").at("controller").at("settings");
        require(edited.at("loop_rate").array().size() == 2 && edited.at("Q").array().at(1).number() == 2, "lists are read");
        values["Q"] = "ten";
        require(refused([&] { (void)dsl::controllerLoopsJob("klqr", plant, values); }), "a word is no weight");
        values = defaults("kmpc", plant); values["sample_time"] = "0";
        require(refused([&] { (void)dsl::controllerLoopsJob("kmpc", plant, values); }), "KMPC needs a clock");

        // Extraction: pairs and lattice members of one archive.
        dsl::Payload shown;
        shown.source = "parent.npz";
        shown.spectralChoices = {{"parent.npz", 3, {}}, {"parent.npz", 0, {2, 0}}, {"known.npz", 1, {}}};
        require(refused([&] { (void)dsl::kromExtractJob(shown); }), "nothing selected");
        shown.selectedModes = {0, 1};
        const auto extract = dsl::kromExtractJob(shown).at("methods").array().at(0).at("settings");
        require(extract.at("selected_modes").array().at(0).number() == 3 && extract.at("lattice_members").array().at(0).array().at(0).number() == 2, "a pair and a product");
        shown.selectedModes = {0, 2};
        require(refused([&] { (void)dsl::kromExtractJob(shown); }), "eigenvalues of two archives make no K-ROM");

        // The views of a loop along a target.
        c::NpzRecord record;
        J::Array names;
        J::Object robustness;
        constexpr int times = 9;
        for (int k = 0; k < times; ++k) {
            const double t = 0.5 * k, gain = 1 + t;
            const auto name = "t" + std::to_string(k);
            std::vector<double> w;
            std::vector<double> l;  // (real, imaginary), as the archives store them
            for (int i = 0; i < 200; ++i) {
                w.push_back(std::pow(10.0, -2 + 4.0 * i / 199));
                const std::complex<double> s(0, w.back());
                const auto value = gain / (s * (s + 1.0));
                l.push_back(value.real()); l.push_back(value.imag());
            }
            record.arrays["loop__" + name + "__frequencies"] = c::NpyArray::fromDoubles({w.size()}, w);
            record.arrays["loop__" + name + "__response"] = c::NpyArray::fromDoubles({l.size() / 2, 2}, l);
            const double imag = std::sqrt(gain - 0.25);
            const auto pole = [](double re, double im) { return J(J::Array{J(re), J(im)}); };
            names.emplace_back(name);
            robustness[name] = J(J::Object{{"time", t}, {"input", -t}, {"state", J(J::Array{J(1 + t), J(0.5)})}, {"closed_loop_stable", k != 8},
                {"phase_margin_deg", 50 - t}, {"delay_margin", 1.0}, {"minimum_return_difference", 0.6}, {"gain_margin_upper", J()},
                {"closed_loop_poles", J(J::Array{pole(-0.5, imag), pole(-0.5, -imag)})}, {"open_loop_poles", J(J::Array{pole(0, 0), pole(-1, 0)})}});
        }
        const J meta(J::Object{{"loop_names", J(std::move(names))}, {"loop_robustness", J(std::move(robustness))}});
        require(dsl::isAlongTarget(meta), "loops with times lie along a target");
        const auto build = [&](const char* view) { return dsl::buildAlongTargetPayload("loops.npz", view, record, meta); };
        const auto margins = build("loop_margins");
        require(margins.figures.size() == 10 && margins.pageLabels.size() == 2, "six plots against time, four against the state that moves");
        require(margins.figures[1].traces[0].y[2] == 49 && margins.figures[1].spans.size() == 1, "the phase margin is a curve; the unstable time is shaded");
        require(!margins.figures[0].notes.empty(), "an unlimited gain margin is said, not left blank");
        const auto poles = build("loop_poles");
        require(poles.figures.size() >= 3 && poles.figures.back().traces.size() >= 4, "poles in the plane, a plot for each region, and in time");
        const auto nyquist = build("nyquist");
        std::size_t curves = 0;
        for (const auto& t : nyquist.figures.at(0).traces) curves += t.x.size() == 200 ? 1 : 0;
        require(curves == times, "one Nyquist curve per time");
        const auto surface = build("nyquist_surface").figures.at(0);
        const auto& sheet = surface.traces.at(0);
        require(surface.kind == "three_d" && sheet.zShape.front() == times && sheet.x.size() == sheet.colorValues.size(), "the curves as a surface over time");
        const auto bode = build("loop_bode_surface");
        require(bode.figures.size() == 2, "magnitude and phase surfaces");
        const auto& magnitude = bode.figures[0].traces[0];
        require(build("sensitivity_surface").figures.size() >= 1 && build("sensitivity_surface").figures[0].kind == "three_d", "the sensitivity as a surface");
        const double w = std::pow(10.0, magnitude.x[40]), exact = 20 * std::log10(1 / (w * std::hypot(w, 1.0)));
        require(std::abs(magnitude.z[40] - exact) < 0.02, "the surface holds |L|");
        require(build("loop_bode").figures[1].traces[0].y.back() < -175, "the phase is unwrapped");
        require(dsl::loopSummary(meta).find("Stable at 8 of 9 times") == 0, dsl::loopSummary(meta));
        std::cout << "controller window: PASS\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
