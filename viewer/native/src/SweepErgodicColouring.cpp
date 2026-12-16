// The sweep diagram's "Ergodic component" mode (SweepColouring.hpp; docs/architecture/ERGODIC_PARTITION.md).
//
// Each orbit's time averages of the Fourier dictionary were stored once by `sweep labels` (core/ErgodicPartition.hpp).
// The core splits every parameter column into ergodic components (Mezic & Wiggins, Chaos 9:213, 1999; Budisic & Mezic,
// Physica D 241:1255, 2012) and places each component in the ergodic quotient by two principal coordinates common to
// the whole diagram (ergodicSweepColours): the first picks the hue, the second the lightness, so coexisting tori, islands
// and chaotic components are told apart and a component keeps its colour along the parameter (a mesochronic colouring,
// Levnajic & Mezic, Chaos 20:033114, 2010). This file only reads the sidecars and maps the coordinates to colours.
#include "SweepColouring.hpp"

#include <dynsyslab/core/ErgodicPartition.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <future>
#include <map>
#include <memory>
#include <mutex>
#include <optional>

namespace dsl {
namespace {
namespace core = dynsyslab::core;
namespace fs = std::filesystem;
using SidecarPtr = std::shared_ptr<const core::SweepErgodic>;

const char* kNoAverages = "#8fa3b8";      // the shared "not labelled yet" slate
const char* kNotConverged = "#5c6673";    // darker: averages computed but not settled
constexpr std::size_t kHues = 24, kLevels = 3, kFirstColour = 2;

// Sidecars are immutable once written; a missing one is looked for again on the next build.
SidecarPtr sidecar(const fs::path& root, const std::string& key) {
    static std::mutex lock;
    static std::map<std::string, SidecarPtr> cache;
    const std::string id = root.generic_u8string() + "|" + key;
    {
        std::lock_guard<std::mutex> guard(lock);
        if (const auto found = cache.find(id); found != cache.end()) return found->second;
    }
    std::optional<core::SweepErgodic> read;
    try { read = core::readSweepErgodic(core::sweepErgodicPath(root, key)); } catch (const std::exception&) {}
    if (!read) return nullptr;
    auto result = std::make_shared<const core::SweepErgodic>(std::move(*read));
    std::lock_guard<std::mutex> guard(lock);
    cache[id] = result;
    return result;
}

// Hue ramp over the first quotient coordinate: blue, teal, green, olive, orange, red, magenta, violet (no grey).
std::array<double, 3> ramp(double t) {
    static const double stops[][3]{{37, 125, 224}, {0, 168, 136}, {0, 138, 23}, {150, 160, 20},
                                   {242, 166, 0}, {244, 114, 48}, {236, 70, 71}, {200, 60, 160}, {106, 76, 226}};
    constexpr std::size_t n = sizeof(stops) / sizeof(stops[0]);
    const double x = std::clamp(t, 0.0, 1.0) * double(n - 1);
    const auto i = std::min<std::size_t>(std::size_t(x), n - 2);
    const double f = x - double(i);
    return {stops[i][0] + f * (stops[i + 1][0] - stops[i][0]), stops[i][1] + f * (stops[i + 1][1] - stops[i][1]),
            stops[i][2] + f * (stops[i + 1][2] - stops[i][2])};
}

std::string hex(std::array<double, 3> rgb, double lighten) {
    char text[8];
    for (auto& v : rgb) v = lighten < 0 ? v * (1.0 + lighten) : v + (255.0 - v) * lighten;
    std::snprintf(text, sizeof(text), "#%02x%02x%02x", int(std::lround(std::clamp(rgb[0], 0.0, 255.0))),
                  int(std::lround(std::clamp(rgb[1], 0.0, 255.0))), int(std::lround(std::clamp(rgb[2], 0.0, 255.0))));
    return text;
}

constexpr double kLighten[kLevels]{-0.3, 0.0, 0.35};
}  // namespace

Figure::SweepMode ergodicSweepMode(const fs::path& root, const std::vector<SweepOrbitRef>& orbits,
                                   std::vector<SweepOrbitColour>& colours) {
    Figure::SweepMode mode{"Ergodic component", {"No ergodic averages yet", "Averages not converged"}, {kNoAverages, kNotConverged}, {}};
    for (std::size_t h = 0; h < kHues; ++h)
        for (std::size_t l = 0; l < kLevels; ++l) {
            mode.colors.push_back(hex(ramp((double(h) + 0.5) / double(kHues)), kLighten[l]));
            char text[96];
            std::snprintf(text, sizeof(text), "quotient coordinate 1 in %.2f-%.2f, coordinate 2 %s", double(h) / kHues,
                          double(h + 1) / kHues, l == 0 ? "low" : l == 1 ? "middle" : "high");
            mode.labels.push_back(text);
        }
    const auto box = core::readErgodicBox(core::sweepErgodicBoxPath(root));
    std::map<std::string, SidecarPtr> sidecars;
    for (const auto& orbit : orbits) sidecars.try_emplace(orbit.key);
    if (box) {
        std::vector<decltype(sidecars)::value_type*> entries;
        for (auto& entry : sidecars) entries.push_back(&entry);
        std::array<std::future<void>, 6> readers;
        for (std::size_t worker = 0; worker < readers.size(); ++worker)
            readers[worker] = std::async(std::launch::async, [&, worker] {
                for (std::size_t i = worker; i < entries.size(); i += readers.size()) entries[i]->second = sidecar(root, entries[i]->first);
            });
        for (auto& reader : readers) reader.get();
    }
    std::vector<core::ErgodicSweepOrbit> points(orbits.size());
    std::vector<bool> averaged(orbits.size());
    double low = 0, high = 0;
    for (std::size_t i = 0; i < orbits.size(); ++i) {
        points[i].coordinate = orbits[i].coordinate;
        low = i ? std::min(low, orbits[i].coordinate) : orbits[i].coordinate;
        high = i ? std::max(high, orbits[i].coordinate) : orbits[i].coordinate;
        const auto& data = sidecars.at(orbits[i].key);
        // Averages of another dictionary (a box fixed for another problem) are not comparable: left unlabelled.
        if (!data || data->maxWave != box->second || data->box.lower != box->first.lower || data->box.upper != box->first.upper) continue;
        for (const auto& orbit : data->orbits)
            if (orbit.row == orbits[i].row) { points[i].averages = &orbit.averages; averaged[i] = true; break; }
    }
    std::size_t usable = 0;
    if (box) {
        const auto dictionary = core::ergodicDictionary(box->first.lower.size(), box->second);
        const core::ErgodicSettings settings;   // the core defaults: the same for the agent and the CLI
        const auto result = core::ergodicSweepColours(points, dictionary, settings, 1e-6 * std::max(high - low, 1e-9));
        std::vector<bool> used(mode.colors.size());
        for (std::size_t i = 0; i < orbits.size(); ++i) {
            auto& category = colours[i].ergodic;
            if (!averaged[i] || !points[i].averages) { category = 0; continue; }
            if (result.component[i] < 0) { category = 1; continue; }
            const auto h = std::min(kHues - 1, std::size_t(result.first[i] * double(kHues)));
            const auto l = std::min(kLevels - 1, std::size_t(result.second[i] * double(kLevels)));
            category = static_cast<std::uint16_t>(kFirstColour + h * kLevels + l);
            used[category] = true;
            ++usable;
        }
        for (std::size_t c = kFirstColour; c < used.size(); ++c) if (used[c]) mode.legend.push_back(c);
    }
    mode.legend.push_back(1);
    std::vector<std::string> hues;
    for (std::size_t k = 0; k < 6; ++k) hues.push_back(hex(ramp((double(k) + 0.5) / 6.0), 0.0));
    const auto middle = ramp(0.5);
    mode.key = {{hues, "ergodic quotient, coordinate 1 \xe2\x86\x92 hue"},
                {{hex(middle, kLighten[0]), hex(middle, kLighten[1]), hex(middle, kLighten[2])}, "coordinate 2 \xe2\x86\x92 lightness"},
                {{kNotConverged}, "averages not converged"}, {{kNoAverages}, "no averages yet"}};
    if (!orbits.empty()) mode.key.push_back({{}, std::to_string(usable) + " / " + std::to_string(orbits.size()) + " with converged averages"});
    return mode;
}

}  // namespace dsl
