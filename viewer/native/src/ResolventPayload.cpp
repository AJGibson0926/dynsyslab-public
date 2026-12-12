#include "ResolventPayload.hpp"

#include <dynsyslab/core/NormalResolvent.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dsl {
bool ResolventWindow::contains(std::complex<double> z) const {
    return z.real() >= x0 && z.real() <= x1 && z.imag() >= y0 && z.imag() <= y1;
}

bool isResolventView(const std::string& view) {
    return view == "resolvent_plot" || view == "resolvent_overview" || view == "resolvent_detail";
}

namespace {

constexpr double pi = 3.14159265358979323846;
using Complex = std::complex<double>;

using Pole = ResolventMode;
using Window = ResolventWindow;

Complex complexValue(const json::Value& row) {
    const auto& v = row.array();
    if (v.size() != 2 || !std::holds_alternative<double>(v[0].storage())
        || !std::holds_alternative<double>(v[1].storage()))
        throw std::invalid_argument("A resolvent eigenvalue must be [real, imaginary]");
    return {v[0].number(), v[1].number()};
}

std::vector<Pole> polesFrom(const json::Value& data) {
    const auto& explicitValues = data.at("eigenvalues").array();
    const auto& generators = data.at("generators").array();
    const auto& products = data.at("products").array();
    if (explicitValues.size() + products.size() > 64 || generators.size() > 8)
        throw std::invalid_argument("A resolvent plot accepts up to 64 eigenvalues and 8 generators");

    std::vector<Pole> poles;
    const auto append = [&](Complex value, std::string label) {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            throw std::invalid_argument("Resolvent eigenvalues must be finite");
        if (std::any_of(poles.begin(), poles.end(), [value](const Pole& p) {
                return std::abs(value - p.value) < 1e-12 * std::max(1.0, std::abs(value));
            }))
            throw std::invalid_argument("Resolvent plot contains coincident eigenvalues");
        poles.push_back({value, std::move(label)});
    };
    for (const auto& row : explicitValues)
        append(complexValue(row.at("value")), row.at("label").string());
    std::vector<Pole> basis;
    for (const auto& row : generators) {
        const auto label = row.at("label").string();
        if (label.empty()) throw std::invalid_argument("Each resolvent generator needs a symbol");
        basis.push_back({complexValue(row.at("value")), label});
    }
    for (const auto& row : products) {
        if (basis.empty() || row.array().size() != basis.size())
            throw std::invalid_argument("Each product needs one exponent per resolvent generator");
        Complex value = 1.0;
        std::string label;
        for (std::size_t k = 0; k < basis.size(); ++k) {
            const double p = row.array()[k].number(-1);
            if (!(p >= 0 && p <= 100000 && p == std::floor(p)))
                throw std::invalid_argument("Resolvent powers must be nonnegative integers up to 100000");
            if (p == 0) continue;
            value *= std::pow(basis[k].value, static_cast<int>(p));
            if (!label.empty()) label += "\\,";
            if (p > 1 && basis[k].label.find('^') != std::string::npos)
                label += "(" + basis[k].label + ")";
            else
                label += basis[k].label;
            if (p > 1) label += "^{" + std::to_string(static_cast<int>(p)) + "}";
        }
        append(value, label.empty() ? "1" : label);
    }
    if (poles.empty()) throw std::invalid_argument("A resolvent plot needs at least one eigenvalue");
    return poles;
}

std::vector<double> axis(double low, double high, int count) {
    std::vector<double> values;
    for (int k = 0; k < count; ++k) values.push_back(low + (high - low) * k / (count - 1));
    return values;
}

// Include literal pole vertices and resolve transverse gain contours around them.
void refine(std::vector<double>& values, double centre, double step,
            double lo, double hi) {
    for (double offset : {-4.0, -2.0, -0.8, 0.0, 0.8, 2.0, 4.0}) {
        const double x = centre + offset * step;
        if (x >= lo && x <= hi) values.push_back(x);
    }
}

void sortUnique(std::vector<double>& values) {
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end(), [](double a, double b) {
        return std::abs(a - b) < 1e-12;
    }), values.end());
}

Window detailWindow(const json::Value& d, const std::vector<Pole>& poles) {
    const auto& b = d.at("detail_window").array();
    if (!b.empty()) {
        if (b.size() != 4 || std::any_of(b.begin(), b.end(), [](const auto& v) {
                return !std::holds_alternative<double>(v.storage());
            })
            || b[0].number() >= b[1].number() || b[2].number() >= b[3].number())
            throw std::invalid_argument("detail_window must be [real min, real max, imaginary min, imaginary max]");
        return {b[0].number(), b[1].number(), b[2].number(), b[3].number()};
    }
    Window window{poles.front().value.real(), poles.front().value.real(),
                  poles.front().value.imag(), poles.front().value.imag()};
    for (const auto& pole : poles) {
        window.x0 = std::min(window.x0, pole.value.real());
        window.x1 = std::max(window.x1, pole.value.real());
        window.y0 = std::min(window.y0, pole.value.imag());
        window.y1 = std::max(window.y1, pole.value.imag());
    }
    const double margin = 0.07 * std::max({0.25, window.x1 - window.x0, window.y1 - window.y0});
    return {window.x0 - margin, window.x1 + margin, window.y0 - margin, window.y1 + margin};
}

Figure render(const std::vector<Pole>& poles, const ResolventSettings& settings,
              bool overview, const json::Value& options) {
    const auto& window = settings.detail;
    const double cap = settings.cap, innerRadius = settings.innerRadius, outerRadius = settings.outerRadius;
    const bool logarithmicColors = settings.colorScale == "log";
    Figure figure{"three_d", "", "Re z", "Im z", false};
    figure.identity = overview ? "Resolvent overview" : "Resolvent detail";
    figure.zLabel = "Resolvent gain";
    figure.boxAxes3D = true;
    figure.equalHorizontalAxes3D = settings.equalHorizontalAxes;
    figure.heightFloor3D = 0.0;
    figure.valueScale = settings.gainScale;
    if (settings.camera == "top") {
        figure.cameraAzimuthDegrees = -90;
        figure.cameraElevationDegrees = 90;
    } else if (settings.camera == "custom") {
        figure.cameraAzimuthDegrees = settings.azimuth;
        figure.cameraElevationDegrees = settings.elevation;
    } else {
        figure.cameraAzimuthDegrees = overview ? -42 : -73;
        figure.cameraElevationDegrees = overview ? 38 : 59;
    }
    if (settings.showColorbar) figure.colorLabel = logarithmicColors ? "log_{10} gain" : "Gain";
    figure.legendPlacement = "none";

    auto a = overview ? axis(-pi, pi, 139) : axis(window.x0, window.x1, 62);
    auto b = overview ? axis(innerRadius, outerRadius, 44) : axis(window.y0, window.y1, 108);
    std::vector<Complex> spectrum;
    spectrum.reserve(poles.size());
    for (const auto& pole : poles) {
        spectrum.push_back(pole.value);
        if (overview) {
            const double r = std::abs(pole.value);
            refine(a, std::arg(pole.value), 1 / (cap * std::max(r, 0.01)), -pi, pi);
            refine(b, r, 1 / cap, innerRadius, outerRadius);
        } else if (window.contains(pole.value)) {
            refine(a, pole.value.real(), 1 / cap, window.x0, window.x1);
            refine(b, pole.value.imag(), 1 / cap, window.y0, window.y1);
        }
    }
    sortUnique(a);
    sortUnique(b);
    Trace surface;
    surface.role = overview ? "resolvent_overview" : "resolvent_surface";
    surface.encoding = "surface-scalar";
    surface.opacity = 0.61;
    surface.colorMap = settings.colorMap;
    surface.zShape = {static_cast<int>(b.size()), static_cast<int>(a.size())};
    const double colorFloor = settings.colorMinimum;
    const double colorLow = logarithmicColors ? std::log10(colorFloor) : colorFloor;
    const double colorHigh = logarithmicColors ? std::log10(settings.colorMaximum) : settings.colorMaximum;
    surface.colorLimits = std::make_pair(colorLow, colorHigh);
    for (const double v : b) for (const double u : a) {
        const Complex z = overview ? std::polar(v, u) : Complex{u, v};
        const double exactGain = dynsyslab::core::normalResolventGain(spectrum, z);
        const double gain = std::min(cap, exactGain);
        surface.x.push_back(z.real());
        surface.y.push_back(z.imag());
        surface.z.push_back(gain);
        const double colorValue = logarithmicColors ? std::log10(std::max(exactGain, colorFloor)) : exactGain;
        surface.colorValues.push_back(std::clamp((colorValue - colorLow) / (colorHigh - colorLow), 0.0, 1.0));
        if (!overview)
            surface.magnitudes.push_back(0.22 + 0.39 * std::clamp((gain / cap - 0.20) / 0.35, 0.0, 1.0));
    }
    figure.traces.push_back(std::move(surface));

    Trace circle;
    circle.role = "resolvent_ground";
    circle.color = "#a51625";
    circle.lineStyle = "dash";
    circle.lineWidthPoints = 1.9;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double angle : axis(-pi, pi, 721)) {
        const auto z = std::polar(1.0, angle);
        if (!overview && !window.contains(z)) {
            circle.x.push_back(nan); circle.y.push_back(nan); circle.z.push_back(nan);
        } else {
            circle.x.push_back(z.real()); circle.y.push_back(z.imag()); circle.z.push_back(0.0);
        }
    }
    figure.traces.push_back(std::move(circle));
    const bool overviewMarkers = options.at("overview_markers").boolean(false);
    const bool overviewDetailMarkers = options.at("overview_markers").string() == "detail";
    const auto overviewLabels = options.at("overview_labels").string();
    for (const auto& pole : poles) {
        const bool inDetail = window.contains(pole.value);
        if (overview ? overviewMarkers || (overviewDetailMarkers && inDetail) : inDetail)
            figure.annotations.push_back({pole.value.real(), pole.value.imag(),
                overview && (overviewLabels == "none" || (overviewLabels == "detail" && !inDetail))
                    ? std::string{} : pole.label,
                0.0, "#a51625"});
    }
    if (overview) return figure;

    const auto& labels = options.at("detail_level_labels").array();
    const auto& heights = options.at("detail_level_heights").array();
    for (const auto& pole : poles) {
        if (!window.contains(pole.value) || std::none_of(labels.begin(), labels.end(),
                [&](const auto& label) { return label.string() == "*" || label.string() == pole.label; })) continue;
        for (const auto& heightValue : heights) {
            const double h = heightValue.number();
            if (!(h > 0)) throw std::invalid_argument("Equal-gain levels must be positive");
            if (h >= cap) continue;
            const double radius = 1 / h;
            // A complete level curve is circular only if no other pole's
            // Voronoi cell intersects the circle.
            if (std::any_of(poles.begin(), poles.end(), [&](const Pole& other) {
                    return &other != &pole && std::abs(other.value - pole.value) <= 2 * radius;
                }) || !window.contains(pole.value + Complex{radius, radius})
                  || !window.contains(pole.value - Complex{radius, radius})) continue;
            Trace ring;
            ring.role = "resolvent_level";
            ring.color = "#b9212d";
            ring.lineWidthPoints = 1.0;
            for (const double angle : axis(0.0, 2 * pi, 81)) {
                const Complex z = pole.value + std::polar(radius, angle);
                ring.x.push_back(z.real()); ring.y.push_back(z.imag()); ring.z.push_back(h);
            }
            figure.traces.push_back(std::move(ring));
        }
    }
    return figure;
}

}  // namespace

ResolventSettings readResolventSettings(const json::Value& d) {
    if (d.at("operator").string() != "normal")
        throw std::invalid_argument("Resolvent plot requires a finite normal operator in the chosen norm");
    ResolventSettings result;
    result.modes = polesFrom(d);
    result.cap = d.at("height_cap").number(result.cap);
    result.innerRadius = d.at("inner_radius").number(result.innerRadius);
    result.outerRadius = d.at("outer_radius").number(result.outerRadius);
    if (!(result.cap > 1 && result.cap <= 1e9))
        throw std::invalid_argument("height_cap must be greater than 1 and at most 1e9");
    if (!(result.innerRadius >= 0 && result.innerRadius < 1 && result.outerRadius >= 1))
        throw std::invalid_argument("The overview annulus must contain the unit circle");
    const auto& display = d.at("display");
    const auto& selected = display.at("modes");
    if (selected.isNull()) {
        for (std::size_t i = 0; i < result.modes.size(); ++i) result.selected.push_back(i);
    } else {
        for (const auto& value : selected.array()) {
            const double index = value.number(-1);
            if (!(index >= 0 && index < static_cast<double>(result.modes.size()) && index == std::floor(index)))
                throw std::invalid_argument("Selected modes must be valid zero-based indices");
            result.selected.push_back(static_cast<std::size_t>(index));
        }
        std::sort(result.selected.begin(), result.selected.end());
        result.selected.erase(std::unique(result.selected.begin(), result.selected.end()), result.selected.end());
        if (result.selected.empty()) throw std::invalid_argument("Select at least one eigenvalue");
    }
    std::vector<Pole> active;
    for (const auto index : result.selected) {
        const auto& pole = result.modes[index];
        if (std::abs(pole.value) < result.innerRadius || std::abs(pole.value) > result.outerRadius)
            throw std::invalid_argument("Adjust the overview radii so the annulus contains all plotted eigenvalues");
        active.push_back(pole);
    }
    result.detail = detailWindow(d, active);
    result.equalHorizontalAxes = display.at("equal_cartesian").boolean(true);
    result.gainScale = display.at("gain_scale").string(result.gainScale);
    const auto& color = display.at("color");
    result.colorMap = color.at("map").string(result.colorMap);
    result.colorScale = color.at("scale").string(result.colorScale);
    result.colorMinimum = color.at("minimum_gain").number(result.colorScale == "log" ? std::max(1.0, result.cap / 100) : 0);
    result.colorMaximum = color.at("maximum_gain").number(result.cap);
    result.showColorbar = color.at("show_bar").boolean(false);
    if (result.gainScale != "linear" && result.gainScale != "log")
        throw std::invalid_argument("Gain height scale must be linear or log");
    if (result.colorScale != "linear" && result.colorScale != "log")
        throw std::invalid_argument("Color scale must be linear or log");
    if (result.colorMap != "jet" && result.colorMap != "viridis" && result.colorMap != "gray")
        throw std::invalid_argument("Choose Jet, Viridis, or grayscale for the colormap");
    if (!std::isfinite(result.colorMaximum) || !(result.colorMinimum >= 0 && result.colorMinimum < result.colorMaximum)
        || (result.colorScale == "log" && result.colorMinimum == 0))
        throw std::invalid_argument("Color minimum must be below its maximum and positive on a log scale");
    const auto& camera = display.at("camera");
    result.camera = camera.at("preset").string(result.camera);
    result.azimuth = camera.at("azimuth_degrees").number(result.azimuth);
    result.elevation = camera.at("elevation_degrees").number(result.elevation);
    if (result.camera != "oblique" && result.camera != "top" && result.camera != "custom")
        throw std::invalid_argument("Camera preset must be oblique, top, or custom");
    if (!std::isfinite(result.azimuth) || !std::isfinite(result.elevation) || std::abs(result.elevation) > 90)
        throw std::invalid_argument("Camera elevation must be between -90 and 90 degrees");
    return result;
}

void writeResolventSettings(json::Value& d, const ResolventSettings& settings) {
    d.at("height_cap") = settings.cap;
    d.at("inner_radius") = settings.innerRadius;
    d.at("outer_radius") = settings.outerRadius;
    const auto& rect = settings.detail;
    d.at("detail_window") = json::Value::Array{rect.x0, rect.x1, rect.y0, rect.y1};
    json::Value::Array modes;
    for (const auto index : settings.selected) modes.emplace_back(static_cast<double>(index));
    auto& display = d.at("display");
    display.at("modes") = std::move(modes);
    display.at("equal_cartesian") = settings.equalHorizontalAxes;
    display.at("gain_scale") = settings.gainScale;
    display.at("color") = json::Value::Object{{"map", settings.colorMap}, {"scale", settings.colorScale},
        {"minimum_gain", settings.colorMinimum}, {"maximum_gain", settings.colorMaximum}, {"show_bar", settings.showColorbar}};
    display.at("camera") = json::Value::Object{{"preset", settings.camera}, {"azimuth_degrees", settings.azimuth},
        {"elevation_degrees", settings.elevation}};
}

Payload buildResolventPayload(const json::Value& d, const std::string& view, const std::string& source) {
    const auto settings = readResolventSettings(d);
    std::vector<Pole> poles;
    for (const auto index : settings.selected) poles.push_back(settings.modes[index]);
    const bool overviewOnly = view == "resolvent_overview";
    const bool detailOnly = view == "resolvent_detail";
    Payload payload{source, view.empty() ? "resolvent_plot" : view, d.at("title").string("Resolvent plot"),
                    overviewOnly || detailOnly ? 1 : 2};
    payload.defaultFontScale = 1.45;
    payload.selectedModes = settings.selected;
    if (!detailOnly) payload.figures.push_back(render(poles, settings, true, d));
    if (!overviewOnly) payload.figures.push_back(render(poles, settings, false, d));
    return payload;
}

}  // namespace dsl
