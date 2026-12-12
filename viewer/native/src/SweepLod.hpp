#pragma once
// Display-only spatial hierarchy for immutable sweep samples. Bentley (1975), multidimensional
// binary search trees, doi:10.1145/361002.361007. No scientific data is
// resampled or overwritten: nodes collapse only when their box spans at most 0.75 display pixels on each axis.
#include <array>
#include <atomic>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace dsl {
constexpr int kSweepFitWidth = 1600, kSweepFitHeight = 1000;
constexpr double kSweepFitDetailPixels = 1.0;
struct SweepView { double x0{}, x1{1}, y0{}, y1{1}; };
double sweepWrappedValue(double value, double first, double period);
struct SweepPoint { double x{}, y{}; std::uint32_t orbit{}, sample{}; };
struct SweepLodStats { std::size_t nodes{}, samples{}, aggregates{}, bytesRead{}; };
struct SweepProjection {
    SweepView view;
    int width{1}, height{1};
    bool logarithmic{};
    double accumulation{};
    double detailPixels{0.75};
    double valuePeriod{};
    double x(double parameter) const;
};
// A concentrated curve remains legible, while dense stochastic bands retain
// contrast between differently occupied pixels instead of becoming opaque.
inline float sweepOpacity(float weight) {
    return 0.20f * (weight / (weight + 0.20f)) + 0.24f * (weight / (weight + 45.0f))
        + 0.18f * (weight / (weight + 550.0f));
}
class SweepLodTree {
public:
    // Identical immutable chunks reuse their index across payload refreshes. Files live only in a
    // disposable viewer_compute_archive directory; immutable archive indexes may survive a restart.
    static std::shared_ptr<const SweepLodTree> acquire(const std::string& identity,
        const std::function<std::vector<SweepPoint>()>& load, bool persistent = false);
    static std::shared_ptr<const SweepLodTree> defer(std::string identity, std::uint64_t count, SweepView bounds,
        std::function<std::vector<SweepPoint>()> load);
    ~SweepLodTree();
    SweepView bounds() const { return bounds_; }
    std::uint64_t count() const { return count_; }
    std::uint64_t id() const { return id_; }
    std::uint64_t signature() const { return signature_; }
    bool visit(const SweepProjection&, const std::function<void(const SweepPoint&, std::uint64_t)>&,
        const std::function<bool()>& cancelled, SweepLodStats&) const;
    static std::size_t residentBytes();
    static constexpr std::size_t cacheBudget = 32u * 1024u * 1024u;
private:
    SweepLodTree() = default;
    struct Deferred;
    std::unique_ptr<Deferred> deferred_;
    std::filesystem::path path_;
    SweepView bounds_;
    std::uint64_t count_{}, id_{}, signature_{1469598103934665603ull}, nodes_{}, dataOffset_{};
    bool persistent_ = false;
    std::shared_ptr<void> cachePin_;
};
struct SweepOrbitStyle {
    std::array<std::uint16_t, 5> category{};
    std::size_t addressBase{}, bands{1}, shift{};
    std::uint16_t at(std::size_t mode, std::size_t sample) const {
        return mode == 1 && addressBase && bands > 1
            ? static_cast<std::uint16_t>(addressBase + (sample + shift) % bands) : category[mode];
    }
};
struct SweepRaster;
using SweepPointSink = std::function<void(const SweepPoint&, std::uint64_t)>;
struct SweepLodData {
    struct Part {
        std::shared_ptr<const SweepLodTree> tree;
        std::vector<SweepOrbitStyle> styles;
        std::uint64_t signature{};
        struct Samples {
            SweepView bounds;
            std::uint64_t count{};
            std::function<bool(const SweepProjection&, const SweepPointSink&, const std::function<bool()>&)> visit;
        };
        std::shared_ptr<const Samples> samples;
        std::uint64_t geometrySignature{};
        SweepView bounds() const { return tree ? tree->bounds() : samples->bounds; }
        std::uint64_t count() const { return tree ? tree->count() : samples->count; }
        bool visit(const SweepProjection&, const SweepPointSink&, const std::function<bool()>&, SweepLodStats&) const;
    };
    std::vector<Part> parts;
    SweepView bounds;
    std::uint64_t count{}, revision{1469598103934665603ull};
    std::shared_ptr<const SweepRaster> startupOverview;
    std::string overviewKey;
    bool indexing = false;
    void add(Part part);
};
struct SweepRasterRequest {
    std::shared_ptr<const SweepLodData> data;
    SweepProjection projection;
    std::vector<std::uint32_t> colors;
    std::size_t mode{};
    std::array<std::vector<std::uint32_t>, 5> palettes;
    bool saveOverview = false;
    bool operator==(const SweepRasterRequest&) const;
};
struct SweepRasterAccumulation {
    using RGB = std::array<float, 3>;
    std::vector<std::uint64_t> parts;
    std::array<std::vector<std::uint64_t>, 5> colorParts;
    std::vector<float> density;
    std::array<std::vector<RGB>, 5> colors;
    std::uint64_t renderSignature{};
};
struct SweepRaster {
    SweepRasterRequest request;
    std::vector<std::uint32_t> pixels; // premultiplied ARGB, transparent where no samples exist
    std::array<std::vector<std::uint32_t>, 5> layers;
    const std::vector<std::uint32_t>& pixelsFor(std::size_t mode) const {
        return mode == request.mode ? pixels : layers.at(mode);
    }
    std::size_t pixelBytes() const {
        auto count = pixels.size();
        for (const auto& layer : layers) count += layer.size();
        return count * sizeof(std::uint32_t);
    }
    std::uint64_t visible{}, sourceRevision{};
    bool complete = true;
    std::shared_ptr<const SweepRasterAccumulation> accumulation;
    SweepLodStats stats;
    double milliseconds{};
    std::string error;
};
std::shared_ptr<SweepRaster> renderSweepRaster(const SweepRasterRequest&, const std::function<bool()>& cancelled = {});
using SweepRasterProgress = std::function<void(std::shared_ptr<SweepRaster>)>;
std::shared_ptr<SweepRaster> renderFittedSweepRaster(const SweepRasterRequest&, const SweepRasterProgress& = {});
// One worker, one replaceable pending request. No unbounded futures or callbacks to destroyed HWNDs.
class SweepRasterWorker {
public:
    SweepRasterWorker();
    ~SweepRasterWorker();
    void request(SweepRasterRequest);
    void cancel();
    std::shared_ptr<const SweepRaster> latest() const;
    bool pending() const;
private:
    struct State;
    std::unique_ptr<State> state_;
};
} // namespace dsl
