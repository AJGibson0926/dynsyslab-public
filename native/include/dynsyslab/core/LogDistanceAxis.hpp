#pragma once
// A parameter axis in log-distance from one to three accumulation points. About a centre c it is u = sgn(d) max(0, log10|d| + D) with
// d = parameter - c: period doublings, which accumulate geometrically (Feigenbaum 1978, J. Stat. Phys. 19, 25-52), are evenly spaced,
// and distances below 10^-D are at the centre. Each value belongs to its nearest centre; the stretches are laid end to end. At the
// midpoint of two centres both distances are equal, so the axis and its slope go on without a break.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace dynsyslab::core {

class LogDistanceAxis {
public:
    static constexpr std::size_t kMost = 3;
    struct Centre {
        double at{}, decades{7};
        double shown{};          // where it is on the axis
        double last{};           // the shown value where the next centre's stretch begins
        bool operator==(const Centre& o) const { return at == o.at && decades == o.decades; }
    };
    // In any order; more than three, or one that repeats another, are left out.
    void add(double at, double decades = 7) {
        if (count_ == kMost || std::any_of(begin(), end(), [&](const auto& c) { return c.at == at; })) return;
        centres_[count_++] = {at, decades};
        std::sort(centres_.begin(), centres_.begin() + std::ptrdiff_t(count_), [](const auto& a, const auto& b) { return a.at < b.at; });
        for (std::size_t i = 0; i + 1 < count_; ++i) {
            auto &a = centres_[i], &b = centres_[i + 1];
            const double half = std::log10((b.at - a.at) / 2);
            a.last = a.shown + std::max(0.0, half + a.decades);
            b.shown = a.last + std::max(0.0, half + b.decades);
        }
    }
    [[nodiscard]] bool empty() const { return count_ == 0; }
    [[nodiscard]] std::size_t size() const { return count_; }
    [[nodiscard]] const Centre* begin() const { return centres_.data(); }
    [[nodiscard]] const Centre* end() const { return centres_.data() + count_; }
    // Without a centre both return their argument.
    [[nodiscard]] double shown(double parameter) const {
        if (empty()) return parameter;
        std::size_t i = 0;
        while (i + 1 < count_ && parameter - centres_[i].at > centres_[i + 1].at - parameter) ++i;
        const double d = parameter - centres_[i].at;
        return centres_[i].shown + (d == 0 ? 0 : std::copysign(std::max(0.0, std::log10(std::abs(d)) + centres_[i].decades), d));
    }
    [[nodiscard]] double parameter(double shown) const {
        if (empty()) return shown;
        std::size_t i = 0;
        while (i + 1 < count_ && shown > centres_[i].last) ++i;
        const double u = shown - centres_[i].shown;
        return u == 0 ? centres_[i].at : centres_[i].at + std::copysign(std::pow(10.0, std::abs(u) - centres_[i].decades), u);
    }
    bool operator==(const LogDistanceAxis& o) const { return std::equal(begin(), end(), o.begin(), o.end()); }
    bool operator!=(const LogDistanceAxis& o) const { return !(*this == o); }
private:
    std::array<Centre, kMost> centres_{};
    std::size_t count_{};
};

}  // namespace dynsyslab::core
