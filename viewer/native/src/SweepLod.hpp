#pragma once
// What the bifurcation plot draws and the raster it becomes (docs/architecture/SWEEP_DISPLAY.md).
//
// SweepLodData lists the chunks in a figure with the colour category of each orbit. SweepRefiner draws any view of
// it, coarse in samples but never in pixels, and SweepRasterWorker runs that in the background for the newest view.
// Nothing here alters or thins the archive: a settled raster counts every sample in view exactly once.
#include "SweepSamples.hpp"
#include <dynsyslab/core/LogDistanceAxis.hpp>

#include <array>
#include <memory>
#include <string>
#include <vector>

namespace dsl {
// The all-data overview kept for the next start and for the 3D scenes, whatever the window's size.
constexpr int kSweepOverviewWidth = 1600, kSweepOverviewHeight = 1000;
// Colour modes: sweep, address, bands, resonance, attractor, ergodic (SweepColouring.hpp).
constexpr std::size_t kSweepModeCount = 6;
double sweepWrappedValue(double value, double first, double period);
struct SweepLodStats { std::size_t samples{}, orbits{}, passes{}; };
struct SweepProjection {
    SweepView view;
    int width{1}, height{1};
    dynsyslab::core::LogDistanceAxis axis;   // no centre: linear
    double valuePeriod{};      // > 0: the value axis is an angle and the view may cross its seam
    double x(double parameter) const;
    bool sameAxes(const SweepProjection& o) const {
        return axis == o.axis;
    }
    bool operator==(const SweepProjection& o) const {
        return width == o.width && height == o.height && sameAxes(o) && valuePeriod == o.valuePeriod
            && view.x0 == o.view.x0 && view.x1 == o.view.x1 && view.y0 == o.view.y0 && view.y1 == o.view.y1;
    }
};
// Opacity of a pixel holding `weight` samples. A concentrated curve remains legible, while dense stochastic bands
// retain contrast between differently occupied pixels instead of becoming opaque.
inline float sweepOpacity(float weight) {
    return 0.20f * (weight / (weight + 0.20f)) + 0.24f * (weight / (weight + 45.0f))
        + 0.18f * (weight / (weight + 550.0f));
}
struct SweepOrbitStyle {
    std::array<std::uint16_t, kSweepModeCount> category{};
    std::size_t addressBase{}, bands{1}, shift{};
    bool perSample(std::size_t mode) const { return mode == 1 && addressBase && bands > 1; }
    std::uint16_t at(std::size_t mode, std::size_t sample) const {
        return perSample(mode) ? static_cast<std::uint16_t>(addressBase + (sample + shift) % bands) : category[mode];
    }
};
struct SweepRaster;
// One span of the figure, ordered by parameter.
struct SweepOrbitEntry { double x{}; std::uint32_t part{}, span{}; };
struct SweepLodData {
    struct Part {
        std::shared_ptr<const SweepSamples> samples;
        std::vector<SweepOrbitStyle> styles;   // by the span's orbit number
        std::uint64_t signature{};
    };
    std::vector<Part> parts;
    SweepView bounds;
    std::uint64_t count{}, revision{1469598103934665603ull};
    std::shared_ptr<const SweepRaster> startupOverview;
    std::string overviewKey;
    bool indexing = false;
    void add(Part part);
    // Every orbit by parameter, so that a view is a binary search. Built on first use.
    std::shared_ptr<const std::vector<SweepOrbitEntry>> orbits() const;
private:
    mutable std::shared_ptr<const std::vector<SweepOrbitEntry>> orbits_;
};
struct SweepRasterRequest {
    std::shared_ptr<const SweepLodData> data;
    SweepProjection projection;
    std::vector<std::uint32_t> colors;                        // of `mode`, by category
    std::size_t mode{};
    std::array<std::vector<std::uint32_t>, kSweepModeCount> palettes;       // of every mode, for the overview
    int marginX{}, marginY{};                                 // pixels drawn beyond the view on every side, for panning
    bool saveOverview = false;                                // the home view: keep an overview once it has settled
    bool operator==(const SweepRasterRequest&) const;
};
struct SweepRaster {
    SweepRasterRequest request;
    std::vector<std::uint32_t> pixels;                        // premultiplied ARGB, transparent where no samples exist
    std::array<std::vector<std::uint32_t>, kSweepModeCount> layers;         // an overview's other modes
    const std::vector<std::uint32_t>& pixelsFor(std::size_t mode) const {
        return mode == request.mode ? pixels : layers.at(mode);
    }
    std::size_t pixelBytes() const {
        auto count = pixels.size();
        for (const auto& layer : layers) count += layer.size();
        return count * sizeof(std::uint32_t);
    }
    std::uint64_t visible{}, sourceRevision{};                // samples in view: an estimate until `complete`
    bool complete = true;
    SweepLodStats stats;
    double milliseconds{};
    std::string error;
};
// The settled raster of a request, drawn by the calling thread and the render threads. Null when cancelled.
std::shared_ptr<SweepRaster> renderSweepRaster(const SweepRasterRequest&, const std::function<bool()>& cancelled = {},
    bool background = false);
// The overview: every mode with a palette, at the fixed size. The request supplies the data, the home view and palettes.
std::shared_ptr<SweepRaster> renderSweepOverview(SweepRasterRequest, const std::function<bool()>& cancelled = {},
    bool background = false);
// One sample for each occupied pixel of the projection, for vector and HTML exports.
struct SweepDisplayPoint { double x{}, y{}; std::uint16_t category{}; };
std::vector<SweepDisplayPoint> sweepDisplayPoints(const SweepLodData&, const SweepProjection&, std::size_t mode);

// Draws the newest requested view in the background and publishes ever better frames of it.
class SweepRasterWorker {
public:
    SweepRasterWorker();
    ~SweepRasterWorker();
    void request(SweepRasterRequest);
    void cancel(bool discard = false);   // discard: also forget every picture (another diagram follows)
    std::shared_ptr<const SweepRaster> latest() const;
    // Waits up to `milliseconds` for a frame of the newest request, then returns latest().
    std::shared_ptr<const SweepRaster> waitForFrame(int milliseconds) const;
    // The last complete overview (SweepRasterRequest::saveOverview), or null.
    std::shared_ptr<const SweepRaster> overview() const;
    bool pending() const;
private:
    struct State;
    std::unique_ptr<State> state_;
};
} // namespace dsl
