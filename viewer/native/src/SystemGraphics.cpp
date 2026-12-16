#include "SystemGraphics.hpp"
#include "PayloadSampling.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dsl {
namespace {
constexpr int polarCount = 29, azimuthCount = 49;
constexpr double pi = 3.14159265358979323846;

struct SurfaceNode {
    double x, y, z;
    std::array<double, 4> legendre;
    double shade;
};

// The same mesh and Legendre basis are shared by every frame and every solve.
const std::vector<SurfaceNode>& bubbleMesh() {
    static const auto mesh = [] {
        std::vector<SurfaceNode> result;
        result.reserve(polarCount * azimuthCount);
        for (int row = 0; row < polarCount; ++row) {
            const double theta = pi * row / (polarCount - 1);
            const double z = std::cos(theta), sinTheta = std::sin(theta);
            std::array<double, 6> p{1.0, z};
            for (int degree = 2; degree <= 5; ++degree)
                p[degree] = ((2 * degree - 1) * z * p[degree - 1]
                    - (degree - 1) * p[degree - 2]) / degree;
            for (int col = 0; col < azimuthCount; ++col) {
                const auto phi = 2 * pi * col / (azimuthCount - 1);
                const double x = sinTheta * std::cos(phi), y = sinTheta * std::sin(phi);
                const double light = std::max(0.0, -0.48 * x - 0.60 * y + 0.64 * z);
                const double shade = 0.26 + 0.55 * light + 0.17 * std::pow(light, 15);
                result.push_back({x, y, z, {p[2], p[3], p[4], p[5]}, shade});
            }
        }
        return result;
    }();
    return mesh;
}

struct BubbleFrame {
    double time, radius, center;
    std::array<double, 4> modes;
};

double bubbleRadius(const BubbleFrame& frame, const SurfaceNode& node) {
    double radius = frame.radius;
    for (std::size_t i = 0; i < frame.modes.size(); ++i)
        radius += frame.modes[i] * node.legendre[i];
    return radius;
}
}  // namespace

Payload buildSystemGraphics(const std::string& source, std::string_view system,
    const std::vector<std::string>& names, const std::vector<double>& clock,
    const std::vector<double>& values) {
    if (!hasSystemGraphics(system))
        throw std::invalid_argument("No system graphics renderer is registered for this trajectory.");
    if (names.empty() || clock.empty() || values.size() % names.size() != 0
        || values.size() / names.size() != clock.size())
        throw std::invalid_argument("No complete trajectory samples are available.");
    const auto column = [&](const std::string& name) {
        auto match = std::find(names.begin(), names.end(), name);
        if (match == names.end()) throw std::invalid_argument("Missing trajectory component " + name);
        return static_cast<std::size_t>(match - names.begin());
    };
    const auto radius = column("radius"), center = column("translation");
    std::array<std::size_t, 4> modes{};
    for (std::size_t i = 0; i < modes.size(); ++i)
        modes[i] = column("shape_" + std::to_string(i + 2));

    std::vector<BubbleFrame> frames;
    double lower = std::numeric_limits<double>::infinity(), upper = -lower, extent = 0.0;
    for (const std::size_t row : displayIndices(clock.size(), 72)) {
        const auto* point = values.data() + row * names.size();
        BubbleFrame frame{clock[row], point[radius], point[center], {}};
        for (std::size_t i = 0; i < modes.size(); ++i) frame.modes[i] = point[modes[i]];
        if (!std::isfinite(frame.time) || !std::isfinite(frame.center)
            || !std::all_of(bubbleMesh().begin(), bubbleMesh().end(), [&](const auto& node) {
                const auto r = bubbleRadius(frame, node);
                return std::isfinite(r) && r > 0.0;
            })) continue;
        double envelope = frame.radius;
        for (const auto amplitude : frame.modes) envelope += std::abs(amplitude);
        extent = std::max(extent, envelope);
        lower = std::min(lower, frame.center - envelope);
        upper = std::max(upper, frame.center + envelope);
        frames.push_back(frame);
    }
    if (frames.empty()) throw std::invalid_argument("The recorded modes do not define a positive-radius bubble.");
    const double midpoint = lower + (upper - lower) / 2;
    const double halfSize = std::max(extent, (upper - lower) / 2) * 1.08;
    Payload payload{source, "system_graphics", "Reddy–Szeri bubble", 1};
    payload.defaultFontScale = 1.7;
    for (const auto& frame : frames) {
        Figure figure{"three_d", "Reddy–Szeri bubble", "x", "y", true};
        figure.zLabel = "z";
        figure.boxAxes3D = true;
        figure.valueScale = "linear";
        figure.cameraAzimuthDegrees = -55;
        figure.cameraElevationDegrees = 20;
        figure.fixedBounds3D = std::array<double, 6>{
            -halfSize, -halfSize, midpoint - halfSize, halfSize, halfSize, midpoint + halfSize};
        figure.dashboardPage = static_cast<int>(payload.figures.size());
        Trace mesh;
        mesh.encoding = "surface-scalar";
        mesh.colorMap = "viridis";
        mesh.colorLimits = std::pair<double, double>{0.0, 1.0};
        mesh.zShape = {polarCount, azimuthCount};
        mesh.x.reserve(bubbleMesh().size());
        mesh.y.reserve(bubbleMesh().size());
        mesh.z.reserve(bubbleMesh().size());
        mesh.colorValues.reserve(bubbleMesh().size());
        for (const auto& node : bubbleMesh()) {
            const double r = bubbleRadius(frame, node);
            mesh.x.push_back(r * node.x);
            mesh.y.push_back(r * node.y);
            mesh.z.push_back(frame.center + r * node.z);
            mesh.colorValues.push_back(node.shade);
        }
        figure.traces.push_back(std::move(mesh));
        payload.figures.push_back(std::move(figure));
        payload.pageLabels.push_back("t = " + std::to_string(frame.time));
    }
    if (frames.size() > 1) payload.animation = Payload::Animation{0.055, true, true};
    return payload;
}
}  // namespace dsl
