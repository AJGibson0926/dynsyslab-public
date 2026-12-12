#pragma once

#include "dynsyslab_viewer/Plot3D.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <set>

namespace dsl {

struct SweepVolumeSource {
    std::filesystem::path root;
    std::string settings, horizontal;
    double horizontalScale{1.0};
    std::optional<double> slice;
    double wrapPeriod{};
    std::optional<std::size_t> valueComponent;
};

struct SweepVolumeAxis {
    std::string path, label;
    double displayScale{1.0};
};

struct SweepSheetCatalog {
    struct Choice {
        double value;
        std::filesystem::path source;
    };
    struct Axis {
        SweepVolumeAxis parameter;
        double current;
        std::vector<Choice> choices;
    };
    std::vector<Axis> axes;
    std::set<std::string> currentSweepIds;
};

SweepSheetCatalog readSweepSheetCatalog(const std::filesystem::path& root, const json::Value& status);

inline constexpr std::size_t kSweepSection = std::numeric_limits<std::size_t>::max();

struct SweepVolume {
    struct Sample { Plot3DPoint point; std::size_t group{}; std::uint32_t rgba{}; };
    struct Sheet { double coordinate{}; bool perpendicular{}; };
    struct JobSlice {
        double coordinate{}, scale{1};
        bool perpendicular{};
        Figure::SweepRun snapshot;
    };
    std::vector<SweepVolumeAxis> axes;
    std::size_t selected{};
    double wrapPeriod{};
    std::optional<double> damping, anchorDepth;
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

inline double sweepCylinderRadius(double damping, double maximum) {
    return maximum > 0.0 ? 0.24 + 0.76 * std::clamp(damping / maximum, 0.0, 1.0) : 1.0;
}

SweepVolume readSweepVolume(const SweepVolumeSource&, std::size_t depth,
                            const std::function<bool()>& cancelled = {}, bool omitAnchor = false);

}  // namespace dsl
