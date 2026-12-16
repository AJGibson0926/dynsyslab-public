#pragma once
// Points spread over a curve in a plane of two states by a probability law along the curve: a whole cluster of initial
// conditions at a time. The initial-condition mode "curve" samples it, and the Solver's drawing tool previews the same
// density (docs/architecture/CLUSTER_DRAWING.md).
//
// Lengths along the curve are measured in plot units: one plot unit is unit[0] of the first state and unit[1] of the second, so
// a circle drawn round on the screen is sampled evenly as drawn. unit = {1, 1} measures in the states themselves. Closed
// curves carry wrapped laws (Mardia & Jupp 2000, Directional Statistics, ch. 3.5) and a line carries truncated ones
// (Johnson, Kotz & Balakrishnan 1994, Continuous Univariate Distributions vol. 1, ch. 13 and 19).
#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace dynsyslab::core {

enum class CurveShape { line, circle, ellipse, star };
enum class CurveLaw { uniform, gaussian, exponential, triangular };

[[nodiscard]] const char* curveShapeName(CurveShape shape);
[[nodiscard]] const char* curveLawName(CurveLaw law);
[[nodiscard]] CurveShape curveShapeFromName(const std::string& name);   // throws std::invalid_argument
[[nodiscard]] CurveLaw curveLawFromName(const std::string& name);

struct CurveSpecification {
    CurveShape shape{CurveShape::circle};
    std::array<double, 2> center{0, 0};
    std::array<double, 2> unit{1, 1};   // one plot unit in each state
    double size{1};                     // plot units: the radius, the half length of a line, an ellipse's long half axis, a star's tip
    double angle{};                     // radians, of that first direction in the plot
    double aspect{0.5};                 // an ellipse's short over long axis
    CurveLaw law{CurveLaw::uniform};
    double mean{};                      // where along the curve, 0 to 1: the mean, the peak, or an exponential's start
    double spread{1};                   // in units of `size`: standard deviation, half width of the triangle, or decay length,
                                        // whose sign gives the direction along the curve
};

class CurveDistribution {
public:
    explicit CurveDistribution(CurveSpecification specification);   // throws std::invalid_argument on a size or spread of zero

    [[nodiscard]] const CurveSpecification& specification() const noexcept { return specification_; }
    [[nodiscard]] bool closed() const noexcept { return specification_.shape != CurveShape::line; }
    [[nodiscard]] double length() const noexcept { return length_; }            // plot units
    [[nodiscard]] std::array<double, 2> point(double arc) const;                // the two states at an arc length from the curve's start
    [[nodiscard]] double nearest(const std::array<double, 2>& states) const;    // the arc length of the closest point, in plot units
    [[nodiscard]] double density(double arc) const;                             // per plot unit; its integral over the curve is 1
    [[nodiscard]] double peak() const;                                          // the largest density
    // `count` independent points, the same on every platform for a given seed.
    [[nodiscard]] std::vector<std::array<double, 2>> sample(std::size_t count, std::uint64_t seed) const;

private:
    [[nodiscard]] std::array<double, 2> plotPoint(double arc) const;   // relative to the center
    CurveSpecification specification_;
    std::vector<std::array<double, 2>> corners_;   // a polygon's corners, or samples of the parameter for an ellipse
    std::vector<double> arc_;                      // the arc length at each
    double length_{};
};

}  // namespace dynsyslab::core
