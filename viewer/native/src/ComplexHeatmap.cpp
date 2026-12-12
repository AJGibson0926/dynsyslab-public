#include "ComplexHeatmap.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dsl {
namespace {
// |g| contours at powers of two between its 2nd and 98th percentiles (at most eight, every k-th when there are more).
void addModulusContours(Trace& trace, std::vector<double> sizes) {
    sizes.erase(std::remove_if(sizes.begin(), sizes.end(), [](double v) { return !(v > 0); }), sizes.end());
    if (sizes.size() < 10) return;
    std::sort(sizes.begin(), sizes.end());
    const double low = sizes[(sizes.size() - 1) / 50], high = sizes[(sizes.size() - 1) * 98 / 100];
    const int first = int(std::ceil(std::log2(low))), last = int(std::floor(std::log2(high)));
    if (last < first) return;
    const int step = (last - first) / 8 + 1;
    for (int k = first; k <= last; k += step) trace.contourLevels.push_back(std::ldexp(1.0, k));
    for (const auto v : trace.complexValues) trace.contourValues.push_back(std::abs(v));
}
}  // namespace

bool validComplexDisplay(const std::string& display) {
    return display == "real-imaginary" || display == "magnitude-phase" || display == "domain-coloring";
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
        if (display == "domain-coloring" && part == 0) {
            // Brightness saturates at the 95th percentile of |g|: a function that grows without bound toward an edge (an
            // eigenfunction near a limit cycle or a basin's boundary) would otherwise leave the rest black.
            std::vector<double> sizes;
            for (const auto v : trace.complexValues) if (std::isfinite(std::abs(v))) sizes.push_back(std::abs(v));
            double scale = 1;
            if (!sizes.empty()) {
                std::nth_element(sizes.begin(), sizes.begin() + std::ptrdiff_t((sizes.size() - 1) * 95 / 100), sizes.end());
                if (sizes[(sizes.size() - 1) * 95 / 100] > 0) scale = sizes[(sizes.size() - 1) * 95 / 100];
            }
            for (const auto v : trace.complexValues) {
                trace.z.push_back(std::arg(v));
                trace.magnitudes.push_back(std::abs(v) / scale);
            }
            trace.encoding = "domain-color";
            addModulusContours(trace, sizes);
            figure.title = name + " — domain coloring";
            figure.colorLabel = "phase (rad)";
            if (!trace.contourLevels.empty()) {   // the levels drawn, named in the title
                std::string levels;
                for (const double v : trace.contourLevels) { char text[24]; std::snprintf(text, sizeof text, "%.4g", v); levels += (levels.empty() ? "" : ", ") + std::string(text); }
                figure.title += "; contours |g| = " + levels;
            }
            continue;
        }
        // Split panels; in domain-coloring mode the second panel shows the magnitude.
        const auto shown = display == "domain-coloring" ? std::string("magnitude-phase") : display;
        const unsigned shownPart = display == "domain-coloring" ? 0u : part;
        for (const auto v : trace.complexValues) trace.z.push_back(complexComponent(v, shown, shownPart));
        trace.encoding = "scalar";
        figure.title = complexComponentLabel(name, shown, shownPart);
        figure.colorLabel = figure.title;
    }
}

}  // namespace dsl
