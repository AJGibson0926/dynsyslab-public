#pragma once
// A gentle start: a factor that rises from 0 to 1 over [start, start + duration], with its first two derivatives. Control
// targets leave their starting point along it (workflow/ControlTargets.hpp "ramp") and input caps open along it
// ("control_limit_ramp").
//   smooth   s = x^3 (10 - 15 x + 6 x^2): velocity and acceleration are zero at both ends, so a target that follows it
//            asks for no jump of the input; the minimum-jerk profile (Flash & Hogan 1985, J. Neurosci. 5:1688-1703)
//   cosine   s = (1 - cos(pi x)) / 2: the velocity is zero at both ends, the acceleration jumps there
//   linear   s = x: the velocity jumps at both ends
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {

struct OnsetRamp {
    enum class Shape { smooth, cosine, linear };
    double start{0}, duration{0};
    Shape shape{Shape::smooth};

    struct Value { double factor, rate, acceleration; };
    [[nodiscard]] Value at(double time) const {
        const double x = (time - start) / duration;
        if (!(x > 0)) return {0, 0, 0};
        if (x >= 1) return {1, 0, 0};
        constexpr double pi = 3.14159265358979323846;
        switch (shape) {
        case Shape::cosine: return {0.5 * (1 - std::cos(pi * x)), 0.5 * pi * std::sin(pi * x) / duration, 0.5 * pi * pi * std::cos(pi * x) / (duration * duration)};
        case Shape::linear: return {x, 1 / duration, 0};
        default: break;
        }
        return {x * x * x * (10.0 - 15.0 * x + 6.0 * x * x), 30.0 * x * x * (1.0 - x) * (1.0 - x) / duration,
                60.0 * x * (1.0 - x) * (1.0 - 2.0 * x) / (duration * duration)};
    }
};

[[nodiscard]] inline OnsetRamp::Shape onsetShape(const std::string& name) {
    if (name.empty() || name == "smooth") return OnsetRamp::Shape::smooth;
    if (name == "cosine") return OnsetRamp::Shape::cosine;
    if (name == "linear") return OnsetRamp::Shape::linear;
    throw std::invalid_argument("a ramp's shape is smooth, cosine or linear, not " + name);
}

}  // namespace dynsyslab::core
