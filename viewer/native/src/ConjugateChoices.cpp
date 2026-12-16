#include "ConjugateChoices.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace dsl {
namespace {
template <class Visit> void eachPoint(const Payload& payload, const Visit& visit) {   // visit(id, x, y)
    for (const auto& figure : payload.figures) {
        if (!spectrumPanel(figure)) continue;
        for (const auto& trace : figure.traces) {
            if (trace.selectionId >= 0 && !trace.x.empty() && !trace.y.empty()) visit(std::size_t(trace.selectionId), trace.x[0], trace.y[0]);
            const auto count = std::min({trace.selectionIds.size(), trace.x.size(), trace.y.size()});
            for (std::size_t k = 0; k < count; ++k) if (trace.selectionIds[k] >= 0) visit(std::size_t(trace.selectionIds[k]), trace.x[k], trace.y[k]);
        }
    }
}
std::optional<std::pair<double, double>> pointOf(const Payload& payload, std::size_t id) {
    std::optional<std::pair<double, double>> out;
    eachPoint(payload, [&](std::size_t other, double x, double y) { if (other == id && !out) out = {x, y}; });
    return out;
}
const std::string& sourceOf(const Payload& payload, std::size_t id) {
    return id < payload.spectralChoices.size() ? payload.spectralChoices[id].source : payload.source;
}
bool alike(const Payload& payload, std::size_t a, std::size_t b) {   // both pairs of the archive, or both of one lattice
    const auto& choices = payload.spectralChoices;
    return a >= choices.size() || b >= choices.size()
        || (choices[a].exponents.empty() == choices[b].exponents.empty() && choices[a].lattice == choices[b].lattice);
}
}  // namespace

std::optional<std::size_t> conjugateChoice(const Payload& payload, std::size_t id) {
    const auto at = pointOf(payload, id);
    if (!at) return std::nullopt;
    const double size = std::hypot(at->first, at->second);
    if (std::abs(at->second) <= 1e-9 * std::max(size, 1e-12)) return std::nullopt;
    std::optional<std::size_t> partner;
    const double reach = 1e-9 + 1e-6 * size;
    double nearest = reach;
    eachPoint(payload, [&](std::size_t other, double x, double y) {
        if (other == id) return;
        double distance = std::hypot(x - at->first, y + at->second);
        if (!alike(payload, other, id)) distance += 0.5 * reach;   // two lattices can share an eigenvalue: its own comes first
        if (distance < nearest && sourceOf(payload, other) == sourceOf(payload, id)) { nearest = distance; partner = other; }
    });
    return partner;
}

std::vector<std::size_t> withConjugateChoices(const Payload& payload, std::vector<std::size_t> modes) {
    const auto tidy = [&] { std::sort(modes.begin(), modes.end()); modes.erase(std::unique(modes.begin(), modes.end()), modes.end()); };
    tidy();
    std::size_t points = 0;
    eachPoint(payload, [&](std::size_t, double, double) { ++points; });
    if (modes.size() >= points) return modes;
    const auto given = modes;
    for (const auto id : given) if (const auto partner = conjugateChoice(payload, id)) modes.push_back(*partner);
    tidy();
    return modes;
}

bool shownByConjugate(const Payload& payload, std::size_t id, const std::vector<std::size_t>& selection) {
    const auto at = pointOf(payload, id);
    if (!at || !(at->second < 0)) return false;
    const auto partner = conjugateChoice(payload, id);
    return partner && std::find(selection.begin(), selection.end(), *partner) != selection.end();
}

}  // namespace dsl
