// Colour modes of the sweep diagram from stored orbit labels (SweepColouring.hpp).
#include "SweepColouring.hpp"
#include "SweepPayload.hpp"

#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <string_view>
#include <tuple>
#include <unordered_set>

namespace dsl {
namespace {
namespace core = dynsyslab::core;
namespace fs = std::filesystem;
using LabelFiles = std::unordered_set<std::wstring>;

struct IndexedLabels {
    core::SweepOrbitLabels labels;
    std::vector<std::size_t> sparseRows;

    explicit IndexedLabels(core::SweepOrbitLabels data) : labels(std::move(data)) {
        const auto& rows = labels.orbits;
        std::size_t row = 0;
        for (; row < rows.size() && rows[row].row == row; ++row) {}
        if (row == rows.size()) return;  // Native sidecars store each row in orbit order.
        sparseRows.resize(rows.size());
        std::iota(sparseRows.begin(), sparseRows.end(), std::size_t{});
        std::stable_sort(sparseRows.begin(), sparseRows.end(),
            [&](std::size_t a, std::size_t b) { return rows[a].row < rows[b].row; });
    }

    const core::SweepOrbitLabel* find(std::size_t row) const {
        const auto& rows = labels.orbits;
        if (sparseRows.empty()) return row < rows.size() ? &rows[row] : nullptr;
        const auto match = std::lower_bound(sparseRows.begin(), sparseRows.end(), row,
            [&](std::size_t index, std::size_t value) { return rows[index].row < value; });
        return match != sparseRows.end() && rows[*match].row == row ? &rows[*match] : nullptr;
    }
};
using IndexedLabelsPtr = std::shared_ptr<const IndexedLabels>;

// The two neutral classes every mode shares: orbits not labelled yet (a cool slate) and, in the address
// mode, the trivial address of a single piece (a pale warm grey, lighter than the slate).
const char* kGrey = "#8fa3b8";
const char* kTrivial = "#b49f7b";
const char* kUnresolved = "#9679aa";
using Key = Figure::SweepMode::KeyItem;

// Sidecars are immutable once written; one that is missing is looked for again on the next build.
IndexedLabelsPtr labels(const fs::path& root, const std::string& key, const LabelFiles* files) {
    static std::mutex lock;
    static std::map<std::string, IndexedLabelsPtr> cache;
    const std::string id = root.generic_u8string() + "|" + key;
    {
        std::lock_guard<std::mutex> guard(lock);
        if (const auto found = cache.find(id); found != cache.end()) return found->second;
    }
    std::optional<core::SweepOrbitLabels> read;
    try {
        const auto path = core::sweepLabelsPath(root, key);
        if (files && files->find(path.filename().wstring()) == files->end()) return nullptr;
        read = core::readSweepLabels(path);
    } catch (const std::exception&) {}
    if (!read) return nullptr;
    auto result = std::make_shared<const IndexedLabels>(std::move(*read));
    std::lock_guard<std::mutex> guard(lock);
    cache[id] = result;
    return result;
}

// A colour lighter (amount > 0, toward white) or darker (amount < 0, toward black).
std::string shade(const std::string& hex, double amount) {
    std::string out = "#";
    for (int channel = 0; channel < 3; ++channel) {
        const double value = std::stoi(hex.substr(1 + 2 * channel, 2), nullptr, 16);
        const double mixed = amount < 0 ? value * (1.0 + amount) : value + (255.0 - value) * amount;
        char text[3];
        std::snprintf(text, sizeof(text), "%02x", static_cast<int>(std::lround(std::clamp(mixed, 0.0, 255.0))));
        out += text;
    }
    return out;
}

std::string grey(double level) {   // 0 white .. 1 black
    char text[8];
    const int v = static_cast<int>(std::lround(255.0 * (1.0 - std::clamp(level, 0.0, 1.0))));
    std::snprintf(text, sizeof(text), "#%02x%02x%02x", v, v, v);
    return text;
}

bool powerOfTwo(std::size_t p) { return p && !(p & (p - 1)); }

// The address colour: the first digit picks a hue of the categorical palette in its fixed order; the
// later digits, read as a fraction (d2 / p2 + d3 / (p2 p3) + ...), step from darker to lighter.
std::string addressColor(std::size_t address, const std::vector<std::size_t>& radices) {
    const auto digits = core::addressDigits(address, radices);
    const auto hue = sweepColor(digits.empty() ? 0 : digits[0]);
    std::size_t levels = 1;
    double fraction = 0, place = 1;
    for (std::size_t k = 1; k < radices.size(); ++k) {
        place /= static_cast<double>(radices[k]);
        fraction += static_cast<double>(digits[k]) * place;
        levels *= radices[k];
    }
    if (levels < 2) return hue;
    return shade(hue, -0.35 + 0.8 * fraction * static_cast<double>(levels) / static_cast<double>(levels - 1));
}

std::string radixText(const std::vector<std::size_t>& radices) {
    std::string text;
    for (const auto radix : radices) text += (text.empty() ? "" : "\xc2\xb7") + std::to_string(radix);
    return text;
}

// Address mode: category 0 not labelled, 1 the trivial address (one piece), then for each radix pattern
// present one category per address, its colour from addressColor. The radices are the stored ones
// (core addressRadices continues them along each chain; derived the same way for an older sidecar).
Figure::SweepMode addressMode(std::vector<SweepOrbitColour>& colours, const std::vector<core::LabelledOrbit>& labelled,
                              const std::vector<std::size_t>& which) {
    Figure::SweepMode mode{"Address", {"No usable label", "One piece", "Address unresolved"}, {kGrey, kTrivial, kUnresolved}, {}};
    const auto radices = core::addressRadices(labelled);
    std::map<std::vector<std::size_t>, std::size_t> base, orbitsOf;
    std::size_t firstRadixMax = 1;
    for (std::size_t j = 0; j < labelled.size(); ++j) {
        auto& colour = colours[which[j]];
        const auto& r = radices[j];
        std::size_t product = 1;
        for (const auto radix : r) product *= radix;
        if (r.empty() || product != colour.bands) { colour.addressBase = 0; continue; }
        auto found = base.find(r);
        if (found == base.end()) {
            if (mode.colors.size() + product > 60000) { colour.addressBase = 0; continue; }
            found = base.emplace(r, mode.colors.size()).first;
            for (std::size_t address = 0; address < product; ++address) {
                mode.colors.push_back(addressColor(address, r));
                mode.labels.push_back(radixText(r) + ": n " + "\xe2\x89\xa1" + " " + std::to_string(address));
            }
            mode.legend.push_back(found->second);
        }
        colour.addressBase = found->second;
        ++orbitsOf[r];
        firstRadixMax = std::max(firstRadixMax, r.front());
    }
    // The compact key: the hues of the first digit, a lightness ramp for the later ones, the radix
    // patterns present (most orbits first), and the two neutral classes.
    std::vector<std::pair<std::size_t, std::vector<std::size_t>>> patterns;
    for (const auto& [r, count] : orbitsOf) patterns.push_back({count, r});
    std::stable_sort(patterns.begin(), patterns.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    std::string list;
    for (std::size_t k = 0; k < patterns.size() && k < 4; ++k) list += (k ? ", " : "") + radixText(patterns[k].second);
    if (patterns.size() > 4) list += ", \xe2\x80\xa6";
    std::vector<std::string> hues;
    for (std::size_t d = 0; d < std::min<std::size_t>(firstRadixMax, 8); ++d) hues.push_back(sweepColor(d));
    const auto first = sweepColor(0);
    mode.key = {{hues, "first digit \xe2\x86\x92 hue" + (list.empty() ? std::string() : " (" + list + ")")},
                {{shade(first, -0.35), first, shade(first, 0.2), shade(first, 0.45)}, "later digits \xe2\x86\x92 lightness"},
                {{kTrivial}, "One piece"}, {{kUnresolved}, "Address unresolved"}, {{kGrey}, "No usable label"}};
    return mode;
}

Figure::SweepMode bandMode() {
    Figure::SweepMode mode{"Band count", {}, {}, {}};
    mode.colors.push_back(kGrey); mode.labels.push_back("not labelled yet");
    // Sequential for 1, 2, 4, ..., 64 (viridis-like stops; van der Walt & Smith 2015), starting at a
    // mid-tone violet so one band never reads as uncoloured; distinct hues for windows.
    static const char* ramp[]{"#8b78c4", "#31688e", "#35b779", "#b5de2b", "#e8c51a", "#fdae61", "#f46d43"};
    static const char* windows[]{"#ec4647", "#ee7fac", "#f47230", "#8c564b", "#e377c2", "#6a4ce2", "#00a888", "#f2a600"};
    std::size_t window = 0;
    for (std::size_t p = 1; p <= 64; ++p) {
        int level = 0;
        while ((std::size_t{1} << level) < p) ++level;
        mode.colors.push_back(powerOfTwo(p) ? ramp[std::min(level, 6)] : windows[window++ % 8]);
        mode.labels.push_back(p == 1 ? "1 (period 1 or one band)" : std::to_string(p));
    }
    mode.key = {{{ramp[0], ramp[1], ramp[2], ramp[3], ramp[4]}, "1, 2, 4, 8, 16, \xe2\x80\xa6 (period or bands)"},
                {{windows[0], windows[1], windows[2]}, "windows 3, 5, 6, \xe2\x80\xa6"}, {{kGrey}, "not labelled yet"}};
    return mode;
}

// Resonance: |z| of the leading Floquet multiplier in tenths (pale = fast decay, strong = near 1), in a
// blue family for z > 0, red for z < 0 and violet for complex z; chaotic orbits on a grey ramp in the
// largest Lyapunov exponent per drive period.
const double kExponentBins[]{0.0, 0.05, 0.1, 0.2, 0.4};
Figure::SweepMode resonanceMode() {
    Figure::SweepMode mode{"Slowest resonance", {}, {}, {}};
    mode.colors.push_back(kGrey); mode.labels.push_back("not labelled yet");
    const char* hues[]{"#257de0", "#ec4647", "#6a4ce2"};
    const char* names[]{"z > 0", "z < 0", "z complex"};
    for (int kind = 0; kind < 3; ++kind)
        for (int bin = 0; bin < 10; ++bin) {
            mode.colors.push_back(shade(hues[kind], 0.85 * (1.0 - (bin + 0.5) / 10.0)));
            char text[64];
            std::snprintf(text, sizeof(text), "%s, |z| %.1f-%.1f", names[kind], bin / 10.0, (bin + 1) / 10.0);
            mode.labels.push_back(text);
        }
    mode.colors.push_back(grey(0.2)); mode.labels.push_back("chaotic, \xce\xbb \xe2\x89\xa4 0");
    for (int bin = 0; bin < 5; ++bin) {
        mode.colors.push_back(grey(0.35 + 0.13 * bin));
        char text[64];
        if (bin < 4) std::snprintf(text, sizeof(text), "chaotic, \xce\xbb %.2f-%.2f", kExponentBins[bin], kExponentBins[bin + 1]);
        else std::snprintf(text, sizeof(text), "chaotic, \xce\xbb > %.2f", kExponentBins[4]);
        mode.labels.push_back(text);
    }
    for (const std::size_t i : {1, 5, 10, 11, 15, 20, 21, 25, 30, 31, 32, 34, 36}) mode.legend.push_back(i);
    const auto ramp = [&](std::size_t first) {
        return std::vector<std::string>{mode.colors[first + 2], mode.colors[first + 5], mode.colors[first + 9]};
    };
    mode.key = {{ramp(1), "z > 0"}, {ramp(11), "z < 0"}, {ramp(21), "complex z (|z| pale 0 \xe2\x86\x92 strong 1)"},
                {{mode.colors[32], mode.colors[34], mode.colors[36]}, "chaotic, \xce\xbb 0 \xe2\x86\x92 0.4"}, {{kGrey}, "not labelled yet"}};
    return mode;
}

std::uint16_t resonanceCategory(const core::SweepOrbitLabel& label) {
    if (label.resonance == "floquet") {
        const double re = label.multiplierReal, im = label.multiplierImag, modulus = std::hypot(re, im);
        const int kind = std::abs(im) > 1e-9 * std::max(1.0, modulus) ? 2 : re < 0 ? 1 : 0;
        return static_cast<std::uint16_t>(1 + kind * 10 + std::min(9, static_cast<int>(modulus * 10)));
    }
    if (label.resonance == "lyapunov") {
        if (!(label.exponent > 0)) return 31;
        int bin = 0;
        while (bin < 4 && label.exponent > kExponentBins[bin + 1]) ++bin;
        return static_cast<std::uint16_t>(32 + bin);
    }
    return 0;
}

}  // namespace

std::uint16_t sweepAddressCategory(const SweepOrbitColour& orbit, std::size_t sample) {
    if (!orbit.labelled) return 0;
    if (orbit.bands < 2) return 1;
    if (!orbit.addressBase) return 2;
    return static_cast<std::uint16_t>(orbit.addressBase + (sample + orbit.shift) % orbit.bands);
}

std::vector<SweepOrbitColour> colourSweepOrbits(const fs::path& root, const std::vector<SweepOrbitRef>& orbits,
                                                std::vector<Figure::SweepMode>& modes) {
    const auto started = std::chrono::steady_clock::now();
    const bool profile = !orbits.empty() && std::getenv("DYNSYSLAB_SWEEP_PROFILE") != nullptr;
    const auto timePhase = [&](const char* phase) {
        if (profile) std::fprintf(stderr, "Sweep colour %s at %.0f ms\n", phase,
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
    };
    std::vector<SweepOrbitColour> result(orbits.size());
    std::vector<core::LabelledOrbit> labelled;
    std::vector<std::size_t> which;   // labelled entry -> orbit
    std::size_t dimension = 0;
    std::vector<std::size_t> angles;
    // A live composite can have thousands of chunks and many missing sidecars.
    // List the directory once and load the sidecars with bounded concurrency.
    // Each refresh takes a new snapshot so new sidecars become visible.
    std::map<std::string, IndexedLabelsPtr> sidecars;
    for (const auto& orbit : orbits) sidecars.try_emplace(orbit.key);
    if (sidecars.size() < 16) {
        for (auto& [key, data] : sidecars) data = labels(root, key, nullptr);
    } else {
        LabelFiles files;
        std::error_code error;
        for (fs::directory_iterator it(core::sweepClockPath(root).parent_path(), error), end;
             !error && it != end; it.increment(error))
            files.insert(it->path().filename().wstring());
        const LabelFiles* listed = !error || error == std::errc::no_such_file_or_directory ? &files : nullptr;
        std::vector<decltype(sidecars)::value_type*> entries;
        entries.reserve(sidecars.size());
        for (auto& entry : sidecars) entries.push_back(&entry);
        std::array<std::future<void>, 6> readers;
        for (std::size_t worker = 0; worker < readers.size(); ++worker) {
            readers[worker] = std::async(std::launch::async, [&, worker] {
                for (std::size_t i = worker; i < entries.size(); i += readers.size()) {
                    auto& [key, data] = *entries[i];
                    data = labels(root, key, listed);
                }
            });
        }
        for (auto& reader : readers) reader.get();
    }
    timePhase("sidecars");
    const IndexedLabelsPtr* current = nullptr;
    const core::SweepOrbitLabels* geometry = nullptr;
    std::string_view key;
    for (std::size_t i = 0; i < orbits.size(); ++i) {
        const auto& ref = orbits[i];
        if (!current || key != ref.key) {
            key = ref.key;
            current = &sidecars.at(ref.key);
        }
        if (!*current) continue;
        const auto* label = (*current)->find(ref.row);
        if (!label || label->bands == 0) continue;
        const auto& data = (*current)->labels;
        if (geometry != &data) {
            geometry = &data;
            dimension = data.dimension;
            angles = data.angles;
        }
        auto& colour = result[i];
        colour.labelled = true;
        colour.bands = label->bands;
        colour.band = static_cast<std::uint16_t>(std::min<std::size_t>(label->bands, 64));
        colour.resonance = resonanceCategory(*label);
        labelled.push_back({orbits[i].chain, orbits[i].coordinate, label->bands, label->centroids.data(), label->diameter,
                            core::classifyOrbit(*label), label->hasRadices ? &label->radices : nullptr});
        which.push_back(i);
    }
    timePhase("orbit lookup");
    modes.push_back(addressMode(result, {}, {}));   // the neutral classes; filled below once aligned
    modes.push_back(bandMode());
    modes.push_back(resonanceMode());
    Figure::SweepMode attractors{"Attractor identity", {"No usable label", "Too few linked orbits to assign identity"}, {kGrey, kUnresolved}, {}};
    if (!labelled.empty()) {
        const auto shifts = core::alignAddresses(labelled, dimension, angles);
        timePhase("address alignment");
        for (std::size_t j = 0; j < which.size(); ++j) result[which[j]].shift = shifts[j];
        modes[kModeAddress] = addressMode(result, labelled, which);
        // One parameter value: closer than a millionth of the swept range.
        double low = labelled.front().coordinate, high = low;
        for (const auto& orbit : labelled) { low = std::min(low, orbit.coordinate); high = std::max(high, orbit.coordinate); }
        const auto identity = core::attractorIdentity(labelled, dimension, angles, 1e-6 * std::max(high - low, 1e-9));
        timePhase("attractor identity");
        // Hue families: oscillating blue-green, rotating orange-red, running grey-brown. Twins share a hue,
        // + lighter and - darker; a symmetric attractor takes the hue itself.
        static const std::vector<std::vector<std::string>> families{{"#257de0", "#00a888", "#008a17", "#6a4ce2", "#1f4e8c", "#5fb3c7"},
            {"#f47230", "#ec4647", "#f2a600", "#ee7fac", "#a33b20", "#c98a00"}, {"#7f7f7f", "#a0522d"}};
        static const char* names[]{"oscillating", "rotating", "running"};
        const std::size_t components = identity.size.size();
        std::vector<int> family(components, 0), parity(components, 0);
        std::vector<const SweepOrbitRef*> anchors(components, nullptr);
        const auto earlier = [](const SweepOrbitRef& a, const SweepOrbitRef& b) {
            return std::tie(a.coordinate, a.key, a.row) < std::tie(b.coordinate, b.key, b.row);
        };
        for (std::size_t j = 0; j < labelled.size(); ++j) {
            const auto component = identity.component[j];
            family[component] = labelled[j].kind.family;
            parity[component] = labelled[j].kind.parity;
            const auto& orbit = orbits[which[j]];
            auto& anchor = anchors[component];
            if (!anchor || earlier(orbit, *anchor)) anchor = &orbit;
        }
        std::vector<std::size_t> order(components);
        for (std::size_t c = 0; c < components; ++c) order[c] = c;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return identity.size[a] > identity.size[b]; });
        std::vector<std::uint16_t> category(components, 1);
        std::size_t perFamily[3]{};
        for (const auto c : order) {
            if (identity.size[c] < 3 || attractors.colors.size() >= 4000 || category[c] != 1) continue;
            const auto f = static_cast<std::size_t>(std::clamp(family[c], 0, 2));
            const long twin = identity.twin[c];
            const auto* anchor = anchors[c];
            if (twin >= 0 && identity.size[static_cast<std::size_t>(twin)] >= 3) {
                const auto* opposite = anchors[static_cast<std::size_t>(twin)];
                if (earlier(*opposite, *anchor)) anchor = opposite;
            }
            // Cluster size orders the key. The hue follows the branch anchor,
            // so ordinary interior additions do not recolour other branches.
            std::uint64_t hueKey = 1469598103934665603ull;
            for (const unsigned char byte : anchor->key) hueKey = (hueKey ^ byte) * 1099511628211ull;
            hueKey = (hueKey ^ anchor->row) * 1099511628211ull;
            const auto& palette = families[f];
            const auto tone = static_cast<int>((hueKey / palette.size()) % 13) - 6;
            const auto hue = shade(palette[hueKey % palette.size()], 0.018 * tone);
            const std::string number = std::to_string(++perFamily[f]);
            const auto add = [&](std::size_t component) {
                const int p = parity[component];
                category[component] = static_cast<std::uint16_t>(attractors.colors.size());
                attractors.colors.push_back(shade(hue, p > 0 ? 0.35 : p < 0 ? -0.35 : 0.0));
                attractors.labels.push_back(std::string(names[f]) + " " + number + (p > 0 ? " (+)" : p < 0 ? " (\xe2\x88\x92)" : ""));
                attractors.legend.push_back(category[component]);
            };
            add(c);
            if (twin >= 0 && identity.size[static_cast<std::size_t>(twin)] >= 3) add(static_cast<std::size_t>(twin));
        }
        for (std::size_t j = 0; j < which.size(); ++j) result[which[j]].attractor = category[identity.component[j]];
        attractors.legend.push_back(1);
    }
    attractors.key = {{{"#257de0", "#00a888", "#008a17", "#6a4ce2"}, "oscillating"},
                      {{"#f47230", "#ec4647", "#f2a600", "#ee7fac"}, "rotating"}, {{"#7f7f7f", "#a0522d"}, "running"},
                      {{shade("#257de0", 0.35), shade("#257de0", -0.35)}, "mirror twins (+ lighter, \xe2\x88\x92 darker)"},
                      {{kUnresolved}, "Too few linked orbits"}, {{kGrey}, "No usable label"}};
    modes.push_back(std::move(attractors));
    modes.push_back(ergodicSweepMode(root, orbits, result));
    timePhase("ergodic components");
    if (!orbits.empty()) {
        const auto coverage = std::to_string(labelled.size()) + " / " + std::to_string(orbits.size()) + " with usable labels";
        modes[kModeAddress].key.push_back({{}, coverage});
        modes[kModeAttractor].key.push_back({{}, coverage});
    }
    return result;
}

SweepClock readSweepClock(const fs::path& root) {
    SweepClock clock;
    try {
        const auto path = core::sweepClockPath(root);
        std::error_code error;
        if (!fs::exists(path, error)) return clock;
        const auto document = core::json::load(path.wstring());
        for (const char* list : {"flips", "merges"})
            for (const auto& value : document.at(list).array()) clock.marks.push_back(value.number());
        std::sort(clock.marks.begin(), clock.marks.end());
        const double accumulation = document.at("accumulation").number(0.0);
        if (accumulation != 0.0) clock.accumulation = accumulation;
        Figure::SweepCascade cascade;
        for (const auto& value : document.at("flips").array()) cascade.flips.push_back(value.number());
        for (const auto& value : document.at("merges").array()) cascade.merges.push_back(value.number());
        std::sort(cascade.flips.begin(), cascade.flips.end());
        std::sort(cascade.merges.begin(), cascade.merges.end(), std::greater<>{});
        cascade.accumulation = clock.accumulation;
        const auto& zero = document.at("level_zero");
        if (const double flip = zero.at("flip").number(0.0); flip != 0.0) cascade.zeroFlip = flip;
        if (const double merge = zero.at("merge").number(0.0); merge != 0.0) cascade.zeroMerge = merge;
        if (std::holds_alternative<json::Value::Array>(document.at("forks").storage())) for (const auto& fork : document.at("forks").array())
            cascade.forks.push_back({fork.at("parameter").number(), fork.at("from").number(), fork.at("to").number()});
        clock.cascade = std::move(cascade);
    } catch (const std::exception&) {}
    return clock;
}

}  // namespace dsl
