#include "SweepOverviewCache.hpp"
#include <dynsyslab/core/SweepPack.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <sstream>
#include <system_error>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
namespace {
constexpr std::uint64_t version = 2;
constexpr std::uint64_t hashSeed = 1469598103934665603ull;
constexpr std::uint64_t maxPixels = 2 * 1024 * 1024;
struct Header {
    std::uint64_t version{}, keyBytes{}, visible{}, layers{};
    SweepView bounds, view;
    std::uint32_t width{}, height{}, log{};
    double accumulation{};
};
struct AccumulationHeader {
    std::uint64_t version{}, renderSignature{}, parts{}, modes{};
};
constexpr std::uint64_t accumulationVersion = 3;
bool valid(const SweepView& box) {
    return std::isfinite(box.x0) && std::isfinite(box.x1) && std::isfinite(box.y0) && std::isfinite(box.y1)
        && box.x0 <= box.x1 && box.y0 <= box.y1;
}
std::optional<std::pair<std::filesystem::path, std::string>> portableOverview(const std::string& key) {
    const auto separator = key.find('|');
    if (separator == std::string::npos) return {};
    return std::make_pair(std::filesystem::u8path(key.substr(0, separator)), key.substr(separator + 1));
}

std::filesystem::path overviewPath(const std::string& key) {
    auto root = std::filesystem::temp_directory_path() / "viewer_compute_archive";
#ifdef _WIN32
    wchar_t local[MAX_PATH];
    const auto size = GetEnvironmentVariableW(L"LOCALAPPDATA", local, MAX_PATH);
    if (size && size < MAX_PATH) root = std::filesystem::path(local) / L"DynSysLab" / L"Viewer";
#endif
    auto hash = hashSeed;
    for (const unsigned char byte : key) hash = (hash ^ byte) * 1099511628211ull;
    return root / "sweep-overviews-v1" / (std::to_string(hash) + ".bin");
}
} // namespace

namespace {
std::shared_ptr<const SweepRaster> decodeOverview(std::istream& file, const std::string& key, SweepView& bounds) {
    Header header{};
    if (!file.read(reinterpret_cast<char*>(&header), sizeof(header)) || (header.version != 1 && header.version != version)
        || header.keyBytes > 8192 || !header.visible || !(header.layers & 1) || header.layers >= 32
        || !header.width || !header.height || std::uint64_t(header.width) * header.height > maxPixels
        || !valid(header.bounds) || !valid(header.view) || header.view.x0 == header.view.x1
        || header.view.y0 == header.view.y1 || header.log > 1 || !std::isfinite(header.accumulation)) return {};
    std::string candidate(static_cast<std::size_t>(header.keyBytes), '\0');
    if (!file.read(candidate.data(), candidate.size())) return {};
    if (candidate != key) {
        const auto a = portableOverview(candidate), b = portableOverview(key);
        if (!a || !b || a->second != b->second || a->first.parent_path().filename() != b->first.parent_path().filename())
            return {};
    }
    auto raster = std::make_shared<SweepRaster>();
    raster->request.projection = {header.view, int(header.width), int(header.height), header.log != 0, header.accumulation};
    raster->visible = header.visible;
    const auto size = std::size_t(header.width) * header.height;
    for (std::size_t m = 0; m < raster->layers.size(); ++m) if (header.layers & (1ull << m)) {
        auto& pixels = m == 0 ? raster->pixels : raster->layers[m];
        pixels.resize(size);
        if (!file.read(reinterpret_cast<char*>(pixels.data()), size * sizeof(std::uint32_t))) return {};
        if (header.version == 1) {
            // Preserve the immediate startup image in older archives. Its stored
            // alpha is a quantized density, recoverable from the old tone curve.
            std::array<std::uint32_t, 256> opacity{};
            for (unsigned a = 1; a < opacity.size(); ++a)
                opacity[a] = static_cast<unsigned>(255 * sweepOpacity(0.45f * a / (255.5f - a)) + 0.5f);
            for (auto& pixel : pixels) if (const auto a = pixel >> 24) {
                const auto next = opacity[a];
                const auto channel = [&](unsigned shift) { return (((pixel >> shift) & 255) * next + a / 2) / a; };
                pixel = (next << 24) | (channel(16) << 16) | (channel(8) << 8) | channel(0);
            }
        }
    }
    // Older cache files have no revision and may only supply a starting frame.
    std::uint64_t revision{};
    if (file.read(reinterpret_cast<char*>(&revision), sizeof(revision)) && header.version == version)
        raster->sourceRevision = revision;
    AccumulationHeader extra{};
    if (file.read(reinterpret_cast<char*>(&extra), sizeof(extra)) && extra.version == accumulationVersion
        && extra.parts <= 1000000 && extra.modes < 32) {
        auto state = std::make_shared<SweepRasterAccumulation>();
        state->renderSignature = extra.renderSignature;
        const auto read = [&](auto& values, std::size_t count) {
            values.resize(count);
            return bool(file.read(reinterpret_cast<char*>(values.data()), count * sizeof(values.front())));
        };
        bool complete = read(state->parts, extra.parts) && read(state->density, size)
            && std::is_sorted(state->parts.begin(), state->parts.end());
        for (std::size_t m = 0; m < state->colors.size() && complete; ++m)
            if (extra.modes & (1ull << m)) {
                complete = read(state->colors[m], size) && read(state->colorParts[m], extra.parts)
                    && std::is_sorted(state->colorParts[m].begin(), state->colorParts[m].end());
            }
        if (complete) raster->accumulation = std::move(state);
    }
    bounds = header.bounds;
    return raster;
}
} // namespace

std::shared_ptr<const SweepRaster> readSweepOverview(const std::string& key, SweepView& bounds) noexcept {
    try {
        std::ifstream file(overviewPath(key), std::ios::binary);
        if (auto cached = decodeOverview(file, key, bounds)) return cached;
        if (auto entry = portableOverview(key)) {
            const auto previousKey = entry->first.make_preferred().u8string() + '|' + entry->second;
            if (previousKey != key) {
                std::ifstream previous(overviewPath(previousKey), std::ios::binary);
                if (auto cached = decodeOverview(previous, key, bounds)) return cached;
            }
            if (auto bytes = dynsyslab::core::readPackedSweepOverview(entry->first, entry->second)) {
                std::istringstream packed(std::string(bytes->begin(), bytes->end()), std::ios::in | std::ios::binary);
                return decodeOverview(packed, key, bounds);
            }
        }
        return {};
    } catch (...) { return {}; }
}

void writeSweepOverview(const std::string& key, const SweepView& bounds, const SweepRaster& raster) noexcept {
    std::filesystem::path temporary;
    try {
        const auto& p = raster.request.projection;
        const auto size = std::size_t(p.width) * p.height;
        if (!raster.visible || raster.request.mode != 0 || !size || size > maxPixels || raster.pixels.size() != size) return;
        const auto path = overviewPath(key);
        std::filesystem::create_directories(path.parent_path());
        temporary = path;
        temporary += "." + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()) + ".tmp";
        std::ofstream file(temporary, std::ios::binary);
        Header header{version, key.size(), raster.visible, 0, bounds, p.view,
            static_cast<std::uint32_t>(p.width), static_cast<std::uint32_t>(p.height), p.logarithmic, p.accumulation};
        for (std::size_t m = 0; m < raster.layers.size(); ++m)
            if (raster.pixelsFor(m).size() == size) header.layers |= 1ull << m;
        file.write(reinterpret_cast<const char*>(&header), sizeof(header));
        file.write(key.data(), key.size());
        for (std::size_t m = 0; m < raster.layers.size(); ++m) if (header.layers & (1ull << m))
            file.write(reinterpret_cast<const char*>(raster.pixelsFor(m).data()), size * sizeof(std::uint32_t));
        file.write(reinterpret_cast<const char*>(&raster.sourceRevision), sizeof(raster.sourceRevision));
        if (const auto& state = raster.accumulation; state && state->density.size() == size && state->parts.size() <= 1000000) {
            AccumulationHeader extra{accumulationVersion, state->renderSignature, state->parts.size(), 0};
            for (std::size_t m = 0; m < state->colors.size(); ++m)
                if (state->colors[m].size() == size && state->colorParts[m].size() == state->parts.size())
                    extra.modes |= 1ull << m;
            const auto append = [&](const auto& values) {
                file.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(values.front()));
            };
            file.write(reinterpret_cast<const char*>(&extra), sizeof(extra));
            append(state->parts);
            append(state->density);
            for (std::size_t m = 0; m < state->colors.size(); ++m)
                if (extra.modes & (1ull << m)) {
                    append(state->colors[m]);
                    append(state->colorParts[m]);
                }
        }
        file.close();
        if (file) {
#ifdef _WIN32
            if (MoveFileExW(temporary.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING)) return;
#else
            std::filesystem::rename(temporary, path);
            return;
#endif
        }
    } catch (...) {}
    if (!temporary.empty()) {
        std::error_code ignored;
        std::filesystem::remove(temporary, ignored);
    }
}
} // namespace dsl
