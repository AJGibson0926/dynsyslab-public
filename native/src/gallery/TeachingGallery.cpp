// Entry assembly and shared helpers of the teaching gallery (core/TeachingGallery.hpp).
#include <dynsyslab/core/TeachingGallery.hpp>

#include "GalleryCommon.hpp"

#include <algorithm>
#include <cstdio>
#include <stdexcept>

namespace dynsyslab::core {
namespace gallery {

const char* cycleColor(std::size_t index) {
    static constexpr const char* colors[] = {kBlue, kRed, kGreen, kGold, "#7B4FB5", "#D55E00", "#0F8A9D", "#A03A6B"};
    return colors[index % 8];
}

std::string num(double value, int digits) {
    char buffer[64];
    std::snprintf(buffer, sizeof buffer, "%.*g", digits, value);
    return buffer;
}

Line::Line(const std::string& label, const Numbers& x, const Numbers& y, const std::string& color) {
    object["label"] = label;
    object["x"] = values(x);
    object["y"] = values(y);
    object["color"] = color;
}

Plot::Plot(const std::string& title, const std::string& x, const std::string& y, const std::string& kind) {
    object["kind"] = kind;
    object["title"] = title;
    object["x_label"] = x;
    object["y_label"] = y;
    object["value_scale"] = "linear";
    object["automatic_inset"] = false;
}

Plot& Plot::label(double x, double y, const std::string& text, const std::string& color) {
    annotations.emplace_back(Object{{"x", x}, {"y", y}, {"label", text}, {"color", color}});
    return *this;
}

Plot& Plot::heat(const Numbers& x, const Numbers& y, const Numbers& z, const std::string& colorLabel,
                 const std::string& colorMap, int bands) {
    Object trace{{"label", ""}, {"heatmap", true}, {"x", values(x)}, {"y", values(y)}, {"z", values(z)},
                 {"z_shape", Array{double(y.size()), double(x.size())}}, {"color_map", colorMap}};
    if (bands > 0) trace["color_bands"] = double(bands);
    traces.emplace_back(std::move(trace));
    object["color_label"] = colorLabel;
    return *this;
}

Plot& Plot::contours(const Numbers& levels) {
    if (!traces.empty()) {
        auto& trace = traces.back().object();
        trace["contour_values"] = trace.at("z");
        trace["contour_levels"] = values(levels);
    }
    return *this;
}

Plot& Plot::table(const std::vector<std::pair<std::string, std::string>>& rows) {
    Array out;
    for (const auto& [name, value] : rows) out.emplace_back(Array{name, value});
    object["table"] = std::move(out);
    return *this;
}

Value Plot::value() const {
    Object out = object;
    out["traces"] = traces;
    if (!annotations.empty()) out["annotations"] = annotations;
    if (!notes.empty()) {
        Array lines;
        for (const auto& note : notes) lines.emplace_back(note);
        out["notes"] = std::move(lines);
    }
    return out;
}

int Spec::bounded(const std::string& key, int fallback, int low, int high) const {
    const int value = integer(key, fallback);
    if (value < low || value > high)
        throw std::invalid_argument(key + " must lie in [" + std::to_string(low) + ", " + std::to_string(high) + "]");
    return value;
}

Numbers Spec::list(const std::string& key, const Numbers& fallback) const {
    if (!has(key)) return fallback;
    Numbers out;
    for (const auto& item : value_.at(key).array()) out.push_back(item.number());
    return out;
}

std::vector<std::string> Spec::strings(const std::string& key) const {
    std::vector<std::string> out;
    if (has(key))
        for (const auto& item : value_.at(key).array()) out.push_back(item.string());
    return out;
}

std::pair<double, double> Spec::pair(const std::string& key, double a, double b) const {
    const auto items = list(key, {a, b});
    if (items.size() != 2 || !(items[0] < items[1])) throw std::invalid_argument(key + " must be [low, high]");
    return {items[0], items[1]};
}

std::map<std::string, double> Spec::constants(const std::string& key) const {
    std::map<std::string, double> out;
    if (has(key))
        for (const auto& [name, item] : value_.at(key).object()) out[name] = item.number();
    return out;
}

Map1 map1(const Spec& spec, const std::string& key, const std::string& parameterKey) {
    Map1 out;
    out.formula = spec.text(key);
    if (out.formula.empty()) throw std::invalid_argument(key + ": a formula in x is required");
    out.parameter = spec.text(parameterKey, "a");
    const auto expression = AnalyticExpression::parse(out.formula, {"x", out.parameter}, spec.constants());
    const auto f = AnalyticExpression::compiled({expression});
    const auto d = AnalyticExpression::compiled({expression.derivative(0)});
    out.f = [f](double x, double p) { const double s[2]{x, p}; double v; f(s, &v); return v; };
    out.derivative = [d](double x, double p) { const double s[2]{x, p}; double v; d(s, &v); return v; };
    return out;
}

Field field(const std::vector<std::string>& formulas, const std::vector<std::string>& variables,
            const std::map<std::string, double>& constants) {
    std::vector<AnalyticExpression> expressions;
    for (const auto& formula : formulas)
        expressions.push_back(AnalyticExpression::parse(formula, variables, constants));
    if (expressions.empty()) throw std::invalid_argument("at least one formula is required");
    return {AnalyticExpression::compiled(expressions), expressions.size()};
}

namespace {
const Registry& registry() {
    static const Registry all = [] {
        Registry r;
        registerGeneralGenerators(r);
        registerMapGenerators(r);
        registerRenormalizationGenerators(r);
        registerPlanarGenerators(r);
        registerKoopmanGenerators(r);
        registerAlgebraicGenerators(r);
        registerPredictionGenerators(r);
        return r;
    }();
    return all;
}
}  // namespace
}  // namespace gallery

std::vector<std::string> teachingGenerators() {
    std::vector<std::string> out;
    for (const auto& item : gallery::registry()) out.push_back(item.first);
    return out;
}

json::Value buildTeachingEntry(const json::Value& entry) {
    using namespace gallery;
    const auto key = entry.at("key").string();
    const auto title = entry.at("title").string();
    if (key.empty() || title.empty()) throw std::invalid_argument("a gallery entry needs a key and a title");
    Array figures, pages;
    const auto& list = entry.at("figures").array();
    Array prose = entry.at("explanation").isNull() ? Array{} : entry.at("explanation").array();
    int page = 0;
    for (const auto& item : list) {
        const Spec spec(item);
        const auto name = spec.text("generator");
        const auto found = registry().find(name);
        if (found == registry().end()) throw std::invalid_argument(key + ": unknown generator " + name);
        Figures made;
        try {
            made = found->second(spec);
        } catch (const std::exception& error) {
            throw std::invalid_argument(key + " (" + name + "): " + error.what());
        }
        for (auto& plot : made) {
            if (spec.has("title")) plot.object["title"] = spec.text("title");
            for (const auto& note : spec.strings("notes")) plot.note(note);
            plot.object["dashboard_page"] = double(page);
            figures.emplace_back(plot.value());
            // Every page: the plot on the left, what it shows on the right.
            Array text = prose;
            if (spec.has("caption")) text.insert(text.begin(), Value(spec.text("caption")));
            figures.emplace_back(Object{{"kind", "text"}, {"title", "What you are looking at"},
                                        {"prose", std::move(text)}, {"dashboard_page", double(page)},
                                        {"interaction", "none"}});
            pages.emplace_back(plot.object.at("title").string());
            ++page;
        }
    }
    if (figures.empty()) throw std::invalid_argument(key + ": no figures");
    return Object{{"schema", "dynsyslab.viewer.payload/v1"},
                  {"source", key}, {"view", "document"},
                  {"tile", Object{{"name", title}, {"columns", 2.0}}},
                  {"per_page", 2.0}, {"layout_columns", 2.0},
                  {"page_labels", std::move(pages)},
                  {"default_font_scale", 1.6},
                  {"figures", std::move(figures)},
                  {"gallery", Object{{"key", key}, {"title", title}, {"group", entry.at("group").string("General")},
                                     {"order", entry.at("order").number(0)}}}};
}

}  // namespace dynsyslab::core
