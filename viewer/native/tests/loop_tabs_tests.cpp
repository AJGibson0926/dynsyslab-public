// The plots and the words of the Stability tab (LoopPanel.hpp) for one loop and for the loops along a moving target.
#include "dynsyslab_viewer/LoopPanel.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/workflow/Postprocess.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
void check(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main() {
    const auto root = std::filesystem::temp_directory_path()
        / ("dynsyslab-loop-tabs-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        const auto analysed = [&](const std::string& controller, const std::string& solver, auto&& use) {
            const auto job = dsl::json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"postprocess","label":"loops","system":{"name":"duffing","parameters":{"alpha":1,"beta":1,"delta":0.2}},
                "methods":[{"name":"controller_loops","settings":{"frequency_points":300,"times":{"start":0,"stop":40},"controller":)" + controller + ",\"solver\":" + solver + "}}]}");
            const auto record = dynsyslab::core::readNpz(dynsyslab::workflow::executePostprocess(job, root, {}).archives.front());
            use(record, dsl::json::parse(record.metadataJson()));
        };
        const std::string sampled = R"({"control_evaluation":"sampled","control_sample_time":0.005})", continuous = R"({"control_evaluation":"continuous_rhs"})";
        const std::string lqr = R"({"kind":"lqr","settings":{"Q":[100,1],"R":1,"linearization_state":[1,0]},"target":{"kind":"constant","state":[1,0]}})";
        const std::string sdre = R"({"kind":"sdre","settings":{"Q":[100,1],"R":1},"target":{"kind":"waveform","offset":[1,0],"amplitudes":[0.2],"angular_frequencies":[2],"phases_rad":[0]}})";
        const auto every = [&](const dynsyslab::core::NpzRecord& record, const dsl::json::Value& meta) {
            for (int tab = 0; tab < 6; ++tab) {
                const auto payload = dsl::loopTabPayload(record, meta, dsl::LoopTab(tab));
                check(!payload.figures.empty(), "tab " + std::to_string(tab) + " has plots");
                for (const auto& figure : payload.figures) check(!figure.traces.empty() || !figure.table.empty(), "no empty plot in tab " + std::to_string(tab));
            }
            check(dsl::loopTabPayload(record, meta, dsl::LoopTab::overview).figures.size() >= 4, "the overview is Bode, Nyquist and the regions of the poles");
        };
        for (const auto& clock : {continuous, sampled}) analysed(lqr, clock, [&](const auto& record, const auto& meta) {
            every(record, meta);
            check(dsl::loopMarginsText(meta).rfind("Stable;  gain margin ", 0) == 0, dsl::loopMarginsText(meta));
            // The phase on the branch that the margin is read from: PM = 180 + phase at the gain crossover.
            const auto& loop = meta.at("loop_robustness").at("t0");
            const auto phase = dsl::loopTabPayload(record, meta, dsl::LoopTab::bode).figures.at(1);
            const double at = std::log10(loop.at("gain_crossover").number());
            const auto& curve = phase.traces.back();
            std::size_t k = 0;
            while (k + 1 < curve.x.size() && curve.x[k] < at) ++k;
            check(std::abs(180 + curve.y[k] - loop.at("phase_margin_deg").number()) < 4, "the phase margin is read from the Bode plot");
        });
        analysed(sdre, sampled, [&](const auto& record, const auto& meta) {
            every(record, meta);
            // A moving target: one surface instead of a curve per time, on one sheet of the phase.
            for (const auto tab : {dsl::LoopTab::bode, dsl::LoopTab::nyquist, dsl::LoopTab::sensitivity}) {
                check(dsl::loopTabHasSurface(meta, tab), "the tab can be drawn as a surface");
                check(dsl::loopTabPayload(record, meta, tab).figures.front().kind == "three_d", "and is, by default");
                check(dsl::loopTabPayload(record, meta, tab, false).figures.front().kind != "three_d", "curves on request");
            }
            const auto phase = dsl::loopTabPayload(record, meta, dsl::LoopTab::bode).figures.at(1).traces.at(0);
            const auto width = std::size_t(phase.zShape.at(1));
            for (std::size_t k = width; k < phase.z.size(); ++k)
                check(!(std::abs(phase.z[k] - phase.z[k - width]) > 180), "no jump of a turn between one time and the next");
            const auto words = dsl::loopMarginsText(meta);
            check(words.rfind("Stable along the moving target: small errors decay at the rate ", 0) == 0 && words.find("(Floquet, over a period of 3.14)") != std::string::npos
                  && words.find("Frozen at one time: stable at all 41 times along the target.  Smallest margins: gain margin ") != std::string::npos, words);
            const auto poles = dsl::loopTabPayload(record, meta, dsl::LoopTab::poles);
            check(std::any_of(poles.figures.begin(), poles.figures.end(), [](const dsl::Figure& f) { return std::any_of(f.traces.begin(), f.traces.end(), [](const dsl::Trace& t) { return t.label.rfind("moving loop", 0) == 0; }); }), "the moving rate beside the frozen poles");
        });
        std::error_code ignored;
        std::filesystem::remove_all(root, ignored);
    } catch (const std::exception& error) {
        std::cerr << "loop tabs tests failed: " << error.what() << '\n';
        std::error_code ignored;
        std::filesystem::remove_all(root, ignored);
        return 1;
    }
    std::cout << "loop tabs tests passed\n";
    return 0;
}
