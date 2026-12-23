#pragma once

#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/Plot3D.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <set>

namespace dsl {

struct SweepVolumeAxis {
    std::string path, label;
    double displayScale{1.0};
};

struct SweepSheetCatalog {
    struct Choice {
        double value;
        std::filesystem::path source;
        std::vector<std::filesystem::path> cacheAlternatives;
    };
    struct Axis {
        SweepVolumeAxis parameter;
        double current;
        std::vector<Choice> choices;
    };
    std::vector<Axis> axes;
    std::set<std::string> currentSweepIds;
};

struct SweepVolumeSource {
    std::filesystem::path root;
    std::string settings, horizontal;
    double horizontalScale{1.0};
    std::optional<double> slice;
    double wrapPeriod{};
    std::optional<std::size_t> valueComponent;
    std::vector<SweepSheetCatalog::Axis> initialAxes;
    std::filesystem::path statusPath;
};

SweepSheetCatalog readSweepSheetCatalog(const std::filesystem::path& root, const json::Value& status);
std::vector<SweepSheetCatalog::Axis> readSweepAxisHints(const std::filesystem::path& root,
    const json::Value& status);

inline constexpr std::size_t kSweepSection = std::numeric_limits<std::size_t>::max();

struct SweepVolume {
    struct Sample {
        Plot3DPoint point;
        std::size_t group{};
        std::uint32_t rgba{};
        float previewStepX{}, previewStepY{};
    };
    struct Sheet { double coordinate{}; bool perpendicular{}; };
    struct JobSlice {
        double coordinate{}, scale{1};
        bool perpendicular{};
        SweepFigure::SweepRun snapshot;
    };
    std::vector<SweepVolumeAxis> axes;
    std::size_t selected{};
    double wrapPeriod{}, previewStepX{}, previewStepY{};
    std::optional<double> anchorDepth;
    std::vector<Sample> samples;
    std::vector<Sheet> sheets;
    std::map<std::string, JobSlice> jobSlices;
    std::uint64_t sampleCount{};
    std::size_t unreadableChunks{};
};

// Circle coordinates use the ordinate's period, independently of the plotting units.
inline Plot3DPoint sweepCylinderPoint(double axial, double value, double period, double radius) {
    constexpr double tau = 6.28318530717958647693;
    const double angle = tau * std::remainder(value, period) / period;
    return {axial, radius * std::cos(angle), radius * std::sin(angle)};
}

// Use the visible parameter range as a radial axis, with a nonzero inner
// radius so even a zero (or negative) parameter still has an angular ordinate.
inline double sweepCylinderRadius(double value, double minimum, double maximum) {
    return maximum > minimum
        ? 0.48 + 0.52 * std::clamp((value - minimum) / (maximum - minimum), 0.0, 1.0)
        : 1.0;
}

SweepVolume readSweepVolume(const SweepVolumeSource&, std::size_t depth,
                            const std::function<bool()>& cancelled = {}, bool omitAnchor = false);

}  // namespace dsl
