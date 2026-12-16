#include "SweepSamples.hpp"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <unordered_map>

namespace dsl {
namespace {
constexpr double kUnit = 0x1p48;

// Values to planes. Angles wrap; other values lie inside [y0, y0 + range). True when some value is not finite.
bool convert(const std::vector<double>& values, double y0, double range, bool periodic, std::uint32_t* high, std::uint16_t* low) {
    const double scale = kUnit / range;
    constexpr std::uint64_t top = (0xfffffffeull << 16) | 0xffff;   // 0xffffffff marks a missing value
    bool missing = false;
    for (std::size_t i = 0; i < values.size(); ++i) {
        double t = (values[i] - y0) * scale;
        if (!std::isfinite(t)) {
            high[i] = 0xffffffffu; low[i] = 0xffff; missing = true;
            continue;
        }
        if (periodic && !(t >= 0 && t < kUnit)) t -= std::floor(t / kUnit) * kUnit;
        const auto code = t <= 0 ? std::uint64_t{0} : std::min(top, static_cast<std::uint64_t>(t));
        high[i] = static_cast<std::uint32_t>(code >> 16);
        low[i] = static_cast<std::uint16_t>(code);
    }
    return missing;
}
}  // namespace

std::shared_ptr<const SweepSamples> SweepSamples::open(Source source) {
    // Immutable chunks keep their object across payload refreshes, and with it their loaded columns.
    static std::mutex mutex;
    static std::unordered_map<std::string, std::weak_ptr<const SweepSamples>> known;
    static std::size_t pruneAt = 1024;
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (const auto found = known.find(source.identity); found != known.end())
            if (auto existing = found->second.lock()) return existing;
    }
    auto result = std::shared_ptr<SweepSamples>(new SweepSamples);
    auto& s = *result;
    s.source_ = std::move(source);
    s.signature_ = 1469598103934665603ull;
    for (const unsigned char byte : s.source_.identity) s.signature_ = (s.signature_ ^ byte) * 1099511628211ull;
    for (const auto& span : s.source_.spans) {
        if (!s.count_) s.bounds_.x0 = s.bounds_.x1 = span.x;
        s.bounds_.x0 = std::min(s.bounds_.x0, span.x);
        s.bounds_.x1 = std::max(s.bounds_.x1, span.x);
        s.count_ += span.count;
    }
    if (s.source_.period > 0) { s.bounds_.y0 = -s.source_.period / 2; s.bounds_.y1 = s.source_.period / 2; }
    else if (s.count_) {
        const auto* columns = s.load();
        if (!columns) throw std::runtime_error(s.error_);
        double low = INFINITY, high = -INFINITY;
        for (std::uint64_t i = 0; i < columns->count; ++i) if (!columns->gap(i)) {
            const double value = columns->value(i);
            low = std::min(low, value); high = std::max(high, value);
        }
        s.bounds_.y0 = low <= high ? low : 0; s.bounds_.y1 = low <= high ? high : 0;
    }
    std::lock_guard<std::mutex> lock(mutex);
    auto& slot = known[s.source_.identity];
    if (auto existing = slot.lock()) return existing;
    slot = result;
    if (known.size() > pruneAt) {
        for (auto i = known.begin(); i != known.end();) i = i->second.expired() ? known.erase(i) : std::next(i);
        pruneAt = 2 * known.size() + 1024;
    }
    return result;
}

std::shared_ptr<const SweepSamples> SweepSamples::fromPoints(const std::vector<SweepPoint>& points, double period) {
    static std::atomic<std::uint64_t> serial{0};
    Source source;
    source.identity = "points-" + std::to_string(++serial);
    source.period = period;
    std::vector<double> values;
    values.reserve(points.size());
    for (const auto& p : points) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y)) continue;
        auto& spans = source.spans;
        if (spans.empty() || spans.back().x != p.x || spans.back().orbit != p.orbit
            || spans.back().sample + spans.back().count != p.sample)
            spans.push_back({p.x, static_cast<std::uint32_t>(values.size()), 0, p.orbit, p.sample});
        ++spans.back().count;
        values.push_back(p.y);
    }
    source.load = [values = std::move(values)] { return values; };
    return open(std::move(source));
}

const SweepColumns* SweepSamples::load() const {
    if (const auto* columns = resident()) return columns;
    std::lock_guard<std::mutex> lock(mutex_);
    if (const auto* columns = resident()) return columns;
    if (failed()) return nullptr;
    try {
        if (source_.persistent) if (auto stored = findStoredColumns(source_.identity, count_)) columns_ = *stored;
        if (!columns_.high) {
            const auto values = source_.load();
            if (values.size() != count_) throw std::runtime_error("Inconsistent sweep sample counts");
            double y0 = -source_.period / 2, range = source_.period;
            if (!(range > 0)) {
                double low = INFINITY, high = -INFINITY;
                for (const double v : values) if (std::isfinite(v)) { low = std::min(low, v); high = std::max(high, v); }
                if (!(low <= high)) low = high = 0;
                const double margin = high > low ? (high - low) / 1024 : std::max(1e-9, std::abs(low) * 1e-9);
                y0 = low - margin; range = high - low + 2 * margin;
            }
            auto slot = source_.persistent ? reserveStoredColumns(source_.identity, count_) : nullptr;
            if (!slot) {
                auto memory = std::make_shared<std::vector<std::uint32_t>>(static_cast<std::size_t>(count_ + (count_ + 1) / 2));
                slot = std::make_unique<SweepStoreSlot>();
                slot->high = memory->data();
                slot->low = reinterpret_cast<std::uint16_t*>(memory->data() + count_);
                slot->owner = std::move(memory);
            }
            SweepColumns columns;
            columns.missing = convert(values, y0, range, source_.period > 0, slot->high, slot->low);
            columns.owner = slot->owner; columns.high = slot->high; columns.low = slot->low;
            columns.count = count_; columns.y0 = y0; columns.range = range;
            if (slot->commit) slot->commit(y0, range, columns.missing);
            columns_ = std::move(columns);
        }
        ready_.store(&columns_, std::memory_order_release);
        return &columns_;
    } catch (const std::exception& error) {
        error_ = error.what();
        failed_.store(true, std::memory_order_release);
        return nullptr;
    }
}
}  // namespace dsl
