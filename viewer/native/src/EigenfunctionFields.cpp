#include "EigenfunctionFields.hpp"

#include <windows.h>

#include <algorithm>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <deque>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <thread>
#include <utility>

namespace dsl {
namespace c = dynsyslab::core;
namespace {
using Complex = std::complex<double>;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// A few threads of low priority, leaving the machine to its user.
unsigned workers() { return std::clamp(std::thread::hardware_concurrency() / 3, 2u, 4u); }

std::vector<std::size_t> modesOf(const std::vector<c::EigenfunctionFactors>& members, std::size_t count) {
    std::set<std::size_t> modes;
    for (const auto& member : members)
        for (const auto& [mode, power] : member) {
            if (mode >= count) throw std::out_of_range("A mode index is outside the spectrum");
            if (power) modes.insert(mode);
        }
    return {modes.begin(), modes.end()};
}

// The one thread that prepares fields nobody asked for yet.
class Background {
public:
    using Work = std::pair<std::shared_ptr<EigenfunctionFields>, std::vector<c::EigenfunctionFactors>>;
    ~Background() {
        { const std::lock_guard lock(guard_); stop_ = true; }
        changed_.notify_all();
        if (thread_.joinable()) thread_.join();
    }
    void give(Work work) {
        {
            const std::lock_guard lock(guard_);
            next_ = std::move(work);
            if (!thread_.joinable()) thread_ = std::thread([this] { run(); });
        }
        changed_.notify_all();
    }

private:
    std::mutex guard_;
    std::condition_variable changed_;
    std::optional<Work> next_;
    std::atomic<bool> stop_{false};
    std::thread thread_;
    void run() {
        for (;;) {
            Work work;
            {
                std::unique_lock lock(guard_);
                changed_.wait(lock, [&] { return stop_ || next_; });
                if (stop_) return;
                work = std::move(*next_);
                next_.reset();
            }
            try { work.first->prepare(work.second, true, &stop_); } catch (const std::exception&) {}   // shown when it is asked for
        }
    }
};
}  // namespace

EigenfunctionFields::EigenfunctionFields(c::KoopmanModel model, c::DomainGrid grid) : model_(std::move(model)), grid_(std::move(grid)) {
    if (model_.requiresExternalCoordinates()) return;
    std::vector<double> probe;   // off the middle, where an equilibrium often lies
    for (std::size_t a = 0; a < grid_.dimension(); ++a) {
        const auto axis = grid_.axisValues(a);
        const double share = a % 2 ? 0.6 : 0.7;
        probe.push_back((1 - share) * axis.front() + share * axis.back());
    }
    measures_ = std::make_unique<c::EigenfunctionMeasures>(model_, probe);
}

void EigenfunctionFields::prepare(const std::vector<c::EigenfunctionFactors>& members, bool gradients, const std::atomic<bool>* stop) {
    const bool external = model_.requiresExternalCoordinates();
    if (external && gradients) throw std::invalid_argument("psi is a function of history coordinates, not of the state");
    const auto modes = modesOf(members, model_.liftedDimension());
    const std::lock_guard lock(guard_);
    std::vector<std::size_t> missing;
    for (const auto mode : modes)
        if (!psi_.count(mode) || (gradients && !gradient_.count(mode))) missing.push_back(mode);
    if (missing.empty()) return;
    // Only the modes asked for: a K-ROM of hundreds of modes costs no more than a small one.
    const auto part = missing.size() == model_.liftedDimension() ? model_ : model_.extract(missing);
    const auto n = gradients ? model_.stateDimension() : 0;
    std::vector<Field> psi(missing.size(), Field(grid_.size(), Complex(kNaN, kNaN))), gradient(missing.size(), Field(grid_.size() * n, Complex(kNaN, kNaN)));
    c::forEachPoint(grid_, [&](std::size_t k, const double* x) {
        if (stop && *stop) return;
        thread_local const bool lowered = SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL) != FALSE;
        (void)lowered;
        try {
            const auto value = external ? part.evaluateCoordinates(x) : part.evaluate(x);
            for (std::size_t i = 0; i < missing.size(); ++i) if (std::isfinite(std::abs(value[i]))) psi[i][k] = value[i];
            if (!n) return;
            const auto slope = part.stateJacobian(x);
            for (std::size_t i = 0; i < missing.size(); ++i) std::copy_n(slope.begin() + std::ptrdiff_t(i * n), n, gradient[i].begin() + std::ptrdiff_t(k * n));
        } catch (const std::exception&) {}   // undefined here: blank
    }, workers());
    if (stop && *stop) return;
    for (std::size_t i = 0; i < missing.size(); ++i) {
        psi_[missing[i]] = std::move(psi[i]);
        if (n) gradient_[missing[i]] = std::move(gradient[i]);
        ++evaluations_;
    }
}

std::vector<EigenfunctionFields::Field> EigenfunctionFields::values(const std::vector<c::EigenfunctionFactors>& members) {
    prepare(members, false);
    const std::lock_guard lock(guard_);
    std::vector<Field> out;
    for (const auto& member : members) {
        Field field(grid_.size(), 1.0);
        for (const auto& [mode, power] : member) {
            if (!power) continue;
            const auto& psi = psi_.at(mode);
            for (std::size_t k = 0; k < field.size(); ++k) field[k] *= power == 1 ? psi[k] : std::pow(psi[k], double(power));
        }
        out.push_back(std::move(field));
    }
    return out;
}

std::vector<std::vector<double>> EigenfunctionFields::measure(const std::string& id, const std::vector<c::EigenfunctionFactors>& members) {
    if (!measures_) throw std::invalid_argument("psi is a function of history coordinates, not of the state");
    prepare(members, true);
    const auto modes = modesOf(members, model_.liftedDimension());
    const auto n = model_.stateDimension(), m = model_.liftedDimension();
    const std::lock_guard lock(guard_);
    std::vector<std::vector<double>> out(members.size(), std::vector<double>(grid_.size(), kNaN));
    std::vector<Complex> psi(m), slope(m * n);
    std::vector<double> x(grid_.dimension());
    for (std::size_t k = 0; k < grid_.size(); ++k) {
        for (const auto mode : modes) {
            psi[mode] = psi_.at(mode)[k];
            std::copy_n(gradient_.at(mode).begin() + std::ptrdiff_t(k * n), n, slope.begin() + std::ptrdiff_t(mode * n));
        }
        grid_.point(k, x.data());
        try {
            const auto at = measures_->evaluate(id, members, x.data(), psi.data(), slope.data());
            for (std::size_t i = 0; i < members.size(); ++i) out[i][k] = at[i];
        } catch (const std::exception&) {}
    }
    return out;
}

std::shared_ptr<EigenfunctionFields> eigenfunctionFields(const std::filesystem::path& source, const c::KoopmanModel& model, const c::DomainGrid& grid) {
    static std::mutex guard;
    static std::deque<std::pair<std::string, std::shared_ptr<EigenfunctionFields>>> kept;   // the latest used first
    constexpr std::size_t limit = 8;
    std::error_code error;
    auto key = source.u8string() + "|" + std::to_string(std::filesystem::last_write_time(source, error).time_since_epoch().count());
    for (std::size_t a = 0; a < grid.dimension(); ++a) {
        const auto axis = grid.axisValues(a);
        char text[80];
        std::snprintf(text, sizeof text, "|%.17g:%.17g:%zu", axis.front(), axis.back(), axis.size());
        key += text;
    }
    const std::lock_guard lock(guard);
    const auto found = std::find_if(kept.begin(), kept.end(), [&](const auto& entry) { return entry.first == key; });
    if (found != kept.end()) std::rotate(kept.begin(), found, found + 1);
    else {
        kept.emplace_front(key, std::make_shared<EigenfunctionFields>(model, grid));
        if (kept.size() > limit) kept.pop_back();
    }
    return kept.front().second;
}

void prepareInBackground(std::shared_ptr<EigenfunctionFields> fields, std::vector<c::EigenfunctionFactors> members) {
    static Background background;
    if (fields && fields->measures() && !members.empty()) background.give({std::move(fields), std::move(members)});
}

}  // namespace dsl
