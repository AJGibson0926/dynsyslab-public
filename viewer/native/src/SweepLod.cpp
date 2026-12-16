#include "SweepLod.hpp"
#include "SweepRefiner.hpp"
#include <algorithm>
#include <cmath>
#include <mutex>

namespace dsl {
double SweepProjection::x(double parameter) const {
    if (!logarithmic) return parameter;
    const double d = parameter - accumulation;
    return d == 0 ? 0 : std::copysign(std::max(0.0, std::log10(std::abs(d)) + 7.0), d);
}

double sweepWrappedValue(double value, double first, double period) {
    if (!(period > 0) || (value >= first && value < first + period)) return value;
    const double offset = std::fmod(value - first, period);
    return first + (offset < 0 ? offset + period : offset);
}

void SweepLodData::add(Part part) {
    if (!part.samples || !part.samples->count()) return;
    const auto& box = part.samples->bounds();
    if (!count) bounds = box;
    else {
        bounds.x0 = std::min(bounds.x0, box.x0); bounds.x1 = std::max(bounds.x1, box.x1);
        bounds.y0 = std::min(bounds.y0, box.y0); bounds.y1 = std::max(bounds.y1, box.y1);
    }
    const auto hash = [](std::uint64_t& seed, std::uint64_t value) {
        seed = (seed ^ value) * 1099511628211ull;
        seed ^= seed >> 31;
    };
    count += part.samples->count();
    part.signature = part.samples->signature();
    for (const auto& style : part.styles) {
        for (const auto c : style.category) hash(part.signature, c);
        hash(part.signature, style.addressBase);
        hash(part.signature, style.bands);
        hash(part.signature, style.shift);
    }
    hash(revision, part.signature);
    parts.push_back(std::move(part));
    orbits_.reset();
}

std::shared_ptr<const std::vector<SweepOrbitEntry>> SweepLodData::orbits() const {
    static std::mutex mutex;
    std::lock_guard<std::mutex> lock(mutex);
    if (orbits_) return orbits_;
    auto list = std::make_shared<std::vector<SweepOrbitEntry>>();
    std::size_t total = 0;
    for (const auto& part : parts) total += part.samples->spans().size();
    list->reserve(total);
    for (std::uint32_t p = 0; p < parts.size(); ++p) {
        const auto& spans = parts[p].samples->spans();
        for (std::uint32_t s = 0; s < spans.size(); ++s)
            if (spans[s].count && std::isfinite(spans[s].x)) list->push_back({spans[s].x, p, s});
    }
    std::sort(list->begin(), list->end(), [](const auto& a, const auto& b) {
        return a.x != b.x ? a.x < b.x : a.part != b.part ? a.part < b.part : a.span < b.span;
    });
    return orbits_ = std::move(list);
}

std::vector<SweepDisplayPoint> sweepDisplayPoints(const SweepLodData& data, const SweepProjection& p, std::size_t mode) {
    const auto orbits = data.orbits();
    const auto [begin, end] = sweepOrbitsInView(*orbits, p);
    const auto& v = p.view;
    std::vector<bool> occupied(std::size_t(p.width) * p.height);
    std::vector<SweepDisplayPoint> out;
    for (auto i = begin; i < end; ++i) {
        const auto& ref = (*orbits)[i];
        const auto& part = data.parts[ref.part];
        const auto* columns = part.samples->load();
        if (!columns) continue;
        const auto& span = part.samples->spans()[ref.span];
        const auto x = std::clamp(int((p.x(ref.x) - v.x0) / (v.x1 - v.x0) * p.width), 0, p.width - 1);
        const auto style = span.orbit < part.styles.size() ? part.styles[span.orbit] : SweepOrbitStyle{};
        for (std::uint32_t n = 0; n < span.count; ++n) {
            const auto at = std::uint64_t(span.first) + n;
            if (columns->gap(at)) continue;
            const double y = sweepWrappedValue(columns->value(at), v.y0, p.valuePeriod);
            if (!(y >= v.y0 && y <= v.y1)) continue;
            const auto row = std::clamp(int((y - v.y0) / (v.y1 - v.y0) * p.height), 0, p.height - 1);
            const auto cell = std::size_t(row) * p.width + x;
            if (occupied[cell]) continue;
            occupied[cell] = true;
            out.push_back({ref.x, y, style.at(mode, std::size_t(span.sample) + n)});
        }
    }
    return out;
}
} // namespace dsl
