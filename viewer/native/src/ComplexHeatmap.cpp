#include "ComplexHeatmap.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dsl {
namespace {
// |g| contours at powers of two between its 2nd and 98th percentiles (at most eight, every k-th when there are more).
void addModulusContours(Trace& trace, std::vector<double> sizes, const std::vector<std::complex<double>>& values) {
    sizes.erase(std::remove_if(sizes.begin(), sizes.end(), [](double v) { return !(v > 0); }), sizes.end());
    if (sizes.size() < 10) return;
    std::sort(sizes.begin(), sizes.end());
    const double low = sizes[(sizes.size() - 1) / 50], high = sizes[(sizes.size() - 1) * 98 / 100];
    const int first = int(std::ceil(std::log2(low))), last = int(std::floor(std::log2(high)));
    if (last < first) return;
    const int step = (last - first) / 8 + 1;
    for (int k = first; k <= last; k += step) trace.contourLevels.push_back(std::ldexp(1.0, k));
    for (const auto v : values) trace.contourValues.push_back(std::abs(v));
}
std::string contourCaption(const Trace& trace, const std::string& name) {
    if (trace.contourLevels.empty()) return {};
    std::string levels;
    for (const double v : trace.contourLevels) { char text[24]; std::snprintf(text, sizeof text, "%.4g", v); levels += (levels.empty() ? "" : ", ") + std::string(text); }
    return "contours |" + name + "| = " + levels;
}
// arg or domain colours of `values` with the modulus contours.
void encodeWhole(Trace& trace, const std::vector<std::complex<double>>& values, bool colouring) {
    trace.z.clear(); trace.magnitudes.clear(); trace.contourValues.clear(); trace.contourLevels.clear(); trace.colorLimits.reset();
    std::vector<double> sizes;
    for (const auto v : values) if (std::isfinite(std::abs(v))) sizes.push_back(std::abs(v));
    // Brightness saturates at the 95th percentile of |g|: a function that grows without bound toward an edge (an
    // eigenfunction near a limit cycle or a basin's boundary) would otherwise leave the rest black.
    double scale = 1;
    if (!sizes.empty()) {
        const auto rank = sizes.begin() + std::ptrdiff_t((sizes.size() - 1) * 95 / 100);
        std::nth_element(sizes.begin(), rank, sizes.end());
        if (*rank > 0) scale = *rank;
    }
    for (const auto v : values) {
        trace.z.push_back(std::arg(v));
        if (colouring) trace.magnitudes.push_back(std::abs(v) / scale);
    }
    trace.encoding = colouring ? "domain-color" : "phase";
    trace.colorMap = colouring ? "" : "twilight";
    addModulusContours(trace, sizes, values);
}
}  // namespace

bool validComplexDisplay(const std::string& display) {
    return display == "phase-contours" || display == "real-imaginary" || display == "magnitude-phase" || display == "domain-coloring";
}

bool singlePanelDisplay(const std::string& display) { return display == "phase-contours" || display == "domain-coloring"; }

void encodeEigenfunction(Figure& figure, Trace& trace, const std::vector<std::complex<double>>& values, const std::string& display, unsigned part) {
    if (singlePanelDisplay(display)) {
        encodeWhole(trace, values, display == "domain-coloring");
        figure.colorLabel = "arg \\psi";
        if (display == "domain-coloring") { trace.contourValues.clear(); trace.contourLevels.clear(); }
        else figure.caption = contourCaption(trace, "\\psi");
        return;
    }
    trace.z.clear();
    for (const auto v : values) trace.z.push_back(complexComponent(v, display, part));
    const bool phase = display == "magnitude-phase" && part;
    trace.encoding = phase ? "phase" : "scalar";
    trace.colorMap = phase ? "twilight" : "";
    figure.colorLabel = complexComponentLabel("\\psi", display, part);
}

double complexComponent(std::complex<double> value, const std::string& display, unsigned part) {
    return display == "real-imaginary" ? (part ? value.imag() : value.real()) : (part ? std::arg(value) : std::abs(value));
}

std::string complexComponentLabel(const std::string& name, const std::string& display, unsigned part) {
    if (display == "real-imaginary") return std::string(part ? "Im(" : "Re(") + name + ")";
    return part ? "arg(" + name + ") (rad)" : "|" + name + "|";
}

void encodeComplexHeatmap(Figure& figure, const std::string& display) {
    for (auto& trace : figure.traces) {
        if (!trace.heatmap || trace.complexValues.empty() || trace.complexPart < 0) continue;
        const auto part = static_cast<unsigned>(trace.complexPart);
        const auto& name = trace.complexName;
        trace.z.clear();
        trace.magnitudes.clear();
        trace.contourValues.clear();
        trace.contourLevels.clear();
        trace.colorLimits.reset();
        trace.colorMap.clear();
        figure.caption.clear();
        if (singlePanelDisplay(display) && part == 0) {
            encodeWhole(trace, trace.complexValues, display == "domain-coloring");
            figure.title = name + (display == "domain-coloring" ? " — domain coloring" : "");
            figure.colorLabel = "phase (rad)";
            figure.caption = contourCaption(trace, name);
            continue;
        }
        // Split panels; beside a whole-value panel the second panel shows the magnitude.
        const auto shown = singlePanelDisplay(display) ? std::string("magnitude-phase") : display;
        const unsigned shownPart = singlePanelDisplay(display) ? 0u : part;
        for (const auto v : trace.complexValues) trace.z.push_back(complexComponent(v, shown, shownPart));
        const bool phase = shown == "magnitude-phase" && shownPart;
        trace.encoding = phase ? "phase" : "scalar";
        if (phase) trace.colorMap = "twilight";
        figure.title = complexComponentLabel(name, shown, shownPart);
        figure.colorLabel = figure.title;
    }
}

}  // namespace dsl
