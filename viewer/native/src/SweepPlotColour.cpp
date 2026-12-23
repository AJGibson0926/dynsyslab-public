// The colour the diagram gives an attractor now, for the plots beside it (docs/architecture/TORUS_SECTIONS.md): the torus, the
// Poincare section and the legend of a picked point show the same colours, whatever the colour mode is.
#include "SweepPlot.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace dsl {
namespace {

constexpr std::size_t kOrbitsNearby = 32;

double wrappedDistance(double a, double b, double period) {
    const double d = a - b;
    return std::abs(period > 0 ? d - period * std::round(d / period) : d);
}

}  // namespace

std::string SweepPlot::colourKey() const {
    return key_ + '|' + std::to_string(mode_) + '|' + std::to_string(modes_.size()) + '|'
        + std::to_string(mode_ < modes_.size() ? modes_[mode_].colors.size() : 0) + '|' + std::to_string(sweepData_ ? sweepData_->revision : 0);
}

// The recorded orbit nearest in parameter that passes through these ordinates gives each of them the colour of its nearest
// sample: near a bifurcation the neighbours in parameter may be of another attractor, and with it of another colour.
std::vector<std::uint32_t> SweepPlot::pointColours(double parameter, const std::vector<double>& ordinates) const {
    std::vector<std::uint32_t> best;
    if (ordinates.empty() || mode_ >= modes_.size() || !figure_) return best;
    const double period = figure_->sweep().sweepWrapPeriod;
    const auto& palette = modes_[mode_].colors;
    const double close = 0.01 * (period > 0 ? period : home_.y1 - home_.y0);
    double bestError = std::numeric_limits<double>::infinity();
    // One candidate orbit: `value(i)`, `category(i)` of its samples. True when it is the attractor itself.
    const auto consider = [&](std::size_t count, auto&& value, auto&& category) {
        std::vector<std::uint32_t> colours;
        double error = 0;
        for (const double ordinate : ordinates) {
            double distance = std::numeric_limits<double>::infinity();
            std::size_t nearest = 0;
            for (std::size_t i = 0; i < count; ++i)
                if (const double d = wrappedDistance(value(i), ordinate, period); d < distance) { distance = d; nearest = i; }
            if (!std::isfinite(distance)) return false;
            error += distance / double(ordinates.size());
            const std::size_t c = category(nearest);
            colours.push_back(c < palette.size() ? palette[c] & 0xFFFFFFu : 0xB8B8B8u);
        }
        if (error < bestError) { bestError = error; best = std::move(colours); }
        return bestError < close;
    };
    if (sweepData_) {
        const auto orbits = sweepData_->orbits();
        if (!orbits || orbits->empty()) return best;
        auto right = std::size_t(std::lower_bound(orbits->begin(), orbits->end(), parameter,
            [](const SweepOrbitEntry& entry, double x) { return entry.x < x; }) - orbits->begin());
        auto left = right;
        for (std::size_t tried = 0; tried < kOrbitsNearby && (left > 0 || right < orbits->size()); ++tried) {   // outward from the point
            const bool below = right >= orbits->size() || (left > 0 && parameter - (*orbits)[left - 1].x < (*orbits)[right].x - parameter);
            const auto& entry = (*orbits)[below ? --left : right++];
            const auto& part = sweepData_->parts[entry.part];
            const auto* columns = part.samples->resident();   // what is on screen has been read; the rest is not waited for
            const auto& span = part.samples->spans()[entry.span];
            if (!columns || span.orbit >= part.styles.size()) continue;
            const auto& style = part.styles[span.orbit];
            if (consider(span.count, [&](std::size_t i) { return columns->gap(span.first + i) ? std::numeric_limits<double>::infinity() : columns->value(span.first + i); },
                         [&](std::size_t i) { return style.at(mode_, span.sample + i); })) break;
        }
        return best;
    }
    if (mode_ >= categories_.size() || rawX_.empty()) return best;
    const float x = float(parameter - xOrigin_);
    float nearest = std::numeric_limits<float>::infinity();
    for (const float at : rawX_) nearest = std::min(nearest, std::abs(at - x));
    std::vector<std::size_t> samples;
    for (std::size_t i = 0; i < rawX_.size(); ++i) if (std::abs(rawX_[i] - x) <= nearest) samples.push_back(i);
    consider(samples.size(), [&](std::size_t i) { return double(y_[samples[i]]); }, [&](std::size_t i) { return categories_[mode_][samples[i]]; });
    return best;
}

}  // namespace dsl
