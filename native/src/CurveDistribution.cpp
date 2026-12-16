#include <dynsyslab/core/CurveDistribution.hpp>

#include <dynsyslab/core/PortableNormal.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr const char* kShapes[]{"line", "circle", "ellipse", "star"};
constexpr const char* kLaws[]{"uniform", "gaussian", "exponential", "triangular"};
constexpr double kInnerTip = 0.3819660112501051;   // the pentagram's inner over outer radius, 1 / golden ratio squared

double normalBelow(double z) { return 0.5 * std::erfc(-z / std::sqrt(2.0)); }
double triangleBelow(double z) {   // of the unit triangle on [-1, 1]
    return z <= -1 ? 0 : z >= 1 ? 1 : z < 0 ? 0.5 * (1 + z) * (1 + z) : 1 - 0.5 * (1 - z) * (1 - z);
}
double wrapped(double value, double period) {
    const double rest = std::fmod(value, period);
    return rest < 0 ? rest + period : rest;
}

}  // namespace

const char* curveShapeName(CurveShape shape) { return kShapes[static_cast<int>(shape)]; }
const char* curveLawName(CurveLaw law) { return kLaws[static_cast<int>(law)]; }
CurveShape curveShapeFromName(const std::string& name) {
    for (int k = 0; k < 4; ++k) if (name == kShapes[k]) return static_cast<CurveShape>(k);
    throw std::invalid_argument("unknown curve shape: " + name + " (line, circle, ellipse or star)");
}
CurveLaw curveLawFromName(const std::string& name) {
    for (int k = 0; k < 4; ++k) if (name == kLaws[k]) return static_cast<CurveLaw>(k);
    throw std::invalid_argument("unknown curve distribution: " + name + " (uniform, gaussian, exponential or triangular)");
}

CurveDistribution::CurveDistribution(CurveSpecification specification) : specification_(specification) {
    const auto& s = specification_;
    const bool finite = std::isfinite(s.center[0]) && std::isfinite(s.center[1]) && std::isfinite(s.angle) && std::isfinite(s.mean)
        && std::isfinite(s.size) && std::isfinite(s.spread);
    if (!finite || !(s.size > 0) || !(s.unit[0] > 0) || !(s.unit[1] > 0)) throw std::invalid_argument("a curve needs a positive size and units");
    if (s.shape == CurveShape::ellipse && !(s.aspect > 0)) throw std::invalid_argument("an ellipse needs a positive aspect");
    if (s.law != CurveLaw::uniform && !(std::abs(s.spread) > 0)) throw std::invalid_argument("the distribution needs a spread that is not zero");
    if (s.law != CurveLaw::exponential && s.spread < 0) specification_.spread = -s.spread;
    specification_.mean = closed() ? wrapped(s.mean, 1) : std::clamp(s.mean, 0.0, 1.0);
    // An exponential needs a part of the line ahead of its start.
    if (!closed() && s.law == CurveLaw::exponential) specification_.mean = std::clamp(s.mean, 1e-3, 1 - 1e-3);
    if (s.shape == CurveShape::circle) { length_ = 2 * kPi * s.size; return; }
    if (s.shape == CurveShape::line) corners_ = {{-s.size, 0}, {s.size, 0}};
    if (s.shape == CurveShape::star)
        for (int k = 0; k <= 10; ++k) {
            const double radius = s.size * (k % 2 ? kInnerTip : 1), turn = kPi / 5 * (k % 10);
            corners_.push_back({radius * std::cos(turn), radius * std::sin(turn)});
        }
    if (s.shape == CurveShape::ellipse)
        for (int k = 0; k <= 2048; ++k) {
            const double turn = 2 * kPi * (k % 2048) / 2048;
            corners_.push_back({s.size * std::cos(turn), s.aspect * s.size * std::sin(turn)});
        }
    arc_.assign(1, 0.0);
    for (std::size_t k = 1; k < corners_.size(); ++k)
        arc_.push_back(arc_.back() + std::hypot(corners_[k][0] - corners_[k - 1][0], corners_[k][1] - corners_[k - 1][1]));
    length_ = arc_.back();
}

std::array<double, 2> CurveDistribution::plotPoint(double arc) const {
    const auto& s = specification_;
    arc = closed() ? wrapped(arc, length_) : std::clamp(arc, 0.0, length_);
    double x, y;
    if (s.shape == CurveShape::circle) { x = s.size * std::cos(arc / s.size); y = s.size * std::sin(arc / s.size); }
    else {
        const auto after = std::clamp<std::size_t>(std::size_t(std::upper_bound(arc_.begin(), arc_.end(), arc) - arc_.begin()), 1, arc_.size() - 1);
        const double part = (arc - arc_[after - 1]) / (arc_[after] - arc_[after - 1]);
        if (s.shape == CurveShape::ellipse) {   // the point itself lies on the ellipse, not on the chord
            const double turn = 2 * kPi * (double(after - 1) + part) / double(corners_.size() - 1);
            x = s.size * std::cos(turn); y = s.aspect * s.size * std::sin(turn);
        } else {
            x = corners_[after - 1][0] + part * (corners_[after][0] - corners_[after - 1][0]);
            y = corners_[after - 1][1] + part * (corners_[after][1] - corners_[after - 1][1]);
        }
    }
    const double c = std::cos(s.angle), d = std::sin(s.angle);
    return {c * x - d * y, d * x + c * y};
}

std::array<double, 2> CurveDistribution::point(double arc) const {
    const auto p = plotPoint(arc);
    return {specification_.center[0] + specification_.unit[0] * p[0], specification_.center[1] + specification_.unit[1] * p[1]};
}

double CurveDistribution::nearest(const std::array<double, 2>& states) const {
    const double x = (states[0] - specification_.center[0]) / specification_.unit[0], y = (states[1] - specification_.center[1]) / specification_.unit[1];
    if (specification_.shape == CurveShape::line || specification_.shape == CurveShape::star) {   // straight edges: project on each
        const double c = std::cos(specification_.angle), d = std::sin(specification_.angle), u = c * x + d * y, v = c * y - d * x;
        double found = 0, least = std::numeric_limits<double>::infinity();
        for (std::size_t k = 1; k < corners_.size(); ++k) {
            const auto& a = corners_[k - 1];
            const double ex = corners_[k][0] - a[0], ey = corners_[k][1] - a[1];
            const double part = std::clamp(((u - a[0]) * ex + (v - a[1]) * ey) / (ex * ex + ey * ey), 0.0, 1.0);
            const double away = std::hypot(a[0] + part * ex - u, a[1] + part * ey - v);
            if (away < least) { least = away; found = arc_[k - 1] + part * (arc_[k] - arc_[k - 1]); }
        }
        return closed() ? wrapped(found, length_) : found;
    }
    const auto distance = [&](double arc) { const auto p = plotPoint(arc); return std::hypot(p[0] - x, p[1] - y); };
    constexpr int pieces = 720;
    int best = 0;
    double least = std::numeric_limits<double>::infinity();
    for (int k = 0; k <= pieces; ++k) if (const double d = distance(length_ * k / pieces); d < least) { least = d; best = k; }
    double low = length_ * (best - 1) / pieces, high = length_ * (best + 1) / pieces;
    for (int k = 0; k < 40; ++k) {
        const double a = low + (high - low) / 3, b = high - (high - low) / 3;
        if (distance(a) < distance(b)) high = b; else low = a;
    }
    const double arc = 0.5 * (low + high);
    return wrapped(arc, length_);
}

double CurveDistribution::density(double arc) const {
    const auto& s = specification_;
    const double L = length_, at = s.mean * L, width = std::abs(s.spread) * s.size;
    if (s.law == CurveLaw::uniform) return 1 / L;
    if (s.law == CurveLaw::exponential) {
        const double ahead = s.spread > 0 ? arc - at : at - arc;
        const double room = closed() ? L : s.spread > 0 ? L - at : at, d = closed() ? wrapped(ahead, L) : ahead;
        return d < 0 || d > room ? 0 : std::exp(-d / width) / (width * -std::expm1(-room / width));
    }
    const auto unit = [&](double z) {
        return s.law == CurveLaw::gaussian ? std::exp(-0.5 * z * z) / std::sqrt(2 * kPi) : std::max(0.0, 1 - std::abs(z));
    };
    if (!closed()) {
        const double low = (0 - at) / width, high = (L - at) / width;
        const double mass = s.law == CurveLaw::gaussian ? normalBelow(high) - normalBelow(low) : triangleBelow(high) - triangleBelow(low);
        return unit((arc - at) / width) / (width * mass);
    }
    const double reach = s.law == CurveLaw::gaussian ? 8 * width : width;
    if (reach > 200 * L) return 1 / L;
    const double offset = std::remainder(arc - at, L);
    const int turns = int(std::ceil(reach / L)) + 1;
    double sum = 0;
    for (int k = -turns; k <= turns; ++k) sum += unit((offset + k * L) / width);
    return sum / width;
}

double CurveDistribution::peak() const { return density(specification_.mean * length_); }

std::vector<std::array<double, 2>> CurveDistribution::sample(std::size_t count, std::uint64_t seed) const {
    const auto& s = specification_;
    const double L = length_, at = s.mean * L, width = std::abs(s.spread) * s.size;
    std::mt19937_64 engine(seed);
    std::vector<std::array<double, 2>> result;
    result.reserve(count);
    for (std::size_t k = 0; k < count; ++k) {
        const double u = (double(engine() >> 11) + 0.5) * 0x1p-53;   // in (0, 1), from the top 53 bits
        double arc = u * L;
        if (s.law == CurveLaw::exponential) {
            const double room = closed() ? L : s.spread > 0 ? L - at : at;
            const double d = -width * std::log1p(u * std::expm1(-room / width));
            arc = s.spread > 0 ? at + d : at - d;
        } else if (s.law != CurveLaw::uniform) {
            const bool normal = s.law == CurveLaw::gaussian;
            const auto below = [&](double z) { return normal ? normalBelow(z) : triangleBelow(z); };
            const double low = closed() ? 0 : below((0 - at) / width), high = closed() ? 1 : below((L - at) / width);
            const double p = std::clamp(low + u * (high - low), 1e-300, 1 - 0x1p-53);
            const double z = normal ? portableNormalQuantile(p) : p < 0.5 ? std::sqrt(2 * p) - 1 : 1 - std::sqrt(2 * (1 - p));
            arc = at + width * z;
        }
        result.push_back(point(arc));
    }
    return result;
}

}  // namespace dynsyslab::core
