#pragma once
// Shared helpers of the teaching-figure generators (core/TeachingGallery.hpp).
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/Json.hpp>

#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core::gallery {

using json::Value;
using Array = Value::Array;
using Object = Value::Object;
using Numbers = std::vector<double>;

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr const char* kRed = "#C52B24";
inline constexpr const char* kBlue = "#0072B2";
inline constexpr const char* kGold = "#B57B00";
inline constexpr const char* kGreen = "#008A63";
inline constexpr const char* kGrey = "#808890";
inline constexpr const char* kInk = "#17232E";

// A colour of the fixed cycle, for curve families.
const char* cycleColor(std::size_t index);

inline Value values(const Numbers& numbers) {
    Array out;
    out.reserve(numbers.size());
    for (const double v : numbers) out.emplace_back(std::isfinite(v) ? Value(v) : Value());
    return out;
}
inline Numbers linspace(double a, double b, std::size_t n) {
    Numbers out(n);
    for (std::size_t i = 0; i < n; ++i) out[i] = a + (b - a) * double(i) / double(n - 1);
    return out;
}
std::string num(double value, int digits = 6);

// One curve or point set of a figure.
struct Line {
    Object object;
    Line(const std::string& label, const Numbers& x, const Numbers& y, const std::string& color);
    Line& style(const std::string& value) { object["line_style"] = value; return *this; }
    Line& width(double value) { object["line_width_points"] = value; return *this; }
    Line& points(const std::string& shape = "") {   // a scatter: never joined
        object["marker"] = true;
        object["line_style"] = "none";
        if (!shape.empty()) object["marker_shape"] = shape;
        return *this;
    }
    Line& fill(double opacity, bool hatched = false) {
        object["fill_area"] = true; object["opacity"] = opacity;
        if (hatched) object["hatched"] = true;
        return *this;
    }
    Line& opacity(double value) { object["opacity"] = value; return *this; }
    Line& colored(const Numbers& by) { object["color_values"] = values(by); object["encoding"] = "time"; return *this; }
};

struct Plot {
    Object object;
    Array traces, annotations;
    std::vector<std::string> notes;
    Plot(const std::string& title, const std::string& x, const std::string& y, const std::string& kind = "phase");
    Plot& add(const Line& line) { traces.emplace_back(line.object); return *this; }
    Plot& square() { object["square"] = true; return *this; }
    Plot& note(const std::string& text) { notes.push_back(text); return *this; }
    Plot& label(double x, double y, const std::string& text, const std::string& color = kInk);
    Plot& xRange(double a, double b) { object["focus_x"] = values({a, b}); return *this; }
    Plot& range(double a, double b, double c, double d) {
        object["focus_x"] = values({a, b}); object["focus_y"] = values({c, d}); return *this;
    }
    Plot& heat(const Numbers& x, const Numbers& y, const Numbers& z, const std::string& colorLabel,
               const std::string& colorMap = "viridis", int bands = 0);
    Plot& contours(const Numbers& levels);   // of the heat map added last
    Plot& table(const std::vector<std::pair<std::string, std::string>>& rows);
    Value value() const;
};

// The parameters of one figure of an entry.
class Spec {
public:
    explicit Spec(const Value& value) : value_(value) {}
    bool has(const std::string& key) const { return !value_.at(key).isNull(); }
    double number(const std::string& key, double fallback) const { return value_.at(key).number(fallback); }
    int integer(const std::string& key, int fallback) const { return int(std::llround(number(key, fallback))); }
    int bounded(const std::string& key, int fallback, int low, int high) const;
    std::string text(const std::string& key, const std::string& fallback = {}) const { return value_.at(key).string(fallback); }
    bool flag(const std::string& key, bool fallback) const { return value_.at(key).boolean(fallback); }
    Numbers list(const std::string& key, const Numbers& fallback = {}) const;
    std::vector<std::string> strings(const std::string& key) const;
    std::pair<double, double> pair(const std::string& key, double a, double b) const;
    // {"name": value} of named constants.
    std::map<std::string, double> constants(const std::string& key = "constants") const;
    const Value& raw() const { return value_; }
    const Value& at(const std::string& key) const { return value_.at(key); }
private:
    const Value& value_;
};

// A scalar map or function f(x, p) from a formula in "x" and one parameter name.
struct Map1 {
    std::function<double(double x, double p)> f;
    std::function<double(double x, double p)> derivative;
    std::string formula, parameter;
};
Map1 map1(const Spec& spec, const std::string& key = "map", const std::string& parameterKey = "parameter_name");

// A vector field or planar map from formulas over named variables; "t" may be one of them.
struct Field {
    std::function<void(const double* state, double* out)> evaluate;
    std::size_t dimension{};
};
Field field(const std::vector<std::string>& formulas, const std::vector<std::string>& variables,
            const std::map<std::string, double>& constants);

using Figures = std::vector<Plot>;
using Generator = std::function<Figures(const Spec&)>;
using Registry = std::map<std::string, Generator>;

void registerGeneralGenerators(Registry&);
void registerMapGenerators(Registry&);
void registerRenormalizationGenerators(Registry&);
void registerPlanarGenerators(Registry&);
void registerKoopmanGenerators(Registry&);
void registerAlgebraicGenerators(Registry&);
void registerPredictionGenerators(Registry&);

}  // namespace dynsyslab::core::gallery
