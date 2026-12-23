#include "SweepColourRefresh.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <mutex>
#include <thread>
#include <unordered_map>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
namespace {
namespace core = dynsyslab::core;
constexpr std::size_t kSmall = 20000;                      // orbits whose colours take a second or so: computed on the spot
constexpr std::chrono::minutes kBetweenRefreshes{10};      // of one view that has colours
std::atomic_bool background{false};
std::atomic<std::uint64_t> revision{0};

struct Job { std::filesystem::path root; std::string view; std::vector<SweepOrbitRef> orbits; std::uint64_t signature{}; };

void store(const Job& job, core::SweepColourSnapshot snapshot) {
    core::SweepColourLatest latest;
    latest.snapshot = std::move(snapshot);
    latest.orbits.reserve(job.orbits.size());
    latest.coordinates.reserve(job.orbits.size());
    for (const auto& orbit : job.orbits) { latest.orbits.push_back(core::sweepOrbitId(orbit)); latest.coordinates.push_back(orbit.coordinate); }
    core::writeSweepColourLatest(job.view, latest);
}

// One recomputation at a time in the program, and not again for a while: it is heavy, and its result is only more up to date.
void refresh(Job job, bool urgent) {
    using Clock = std::chrono::steady_clock;
    static auto& lock = *new std::mutex;                   // never destroyed: the thread is detached
    static auto& last = *new std::unordered_map<std::string, Clock::time_point>;
    static bool running = false;
    {
        const std::lock_guard guard(lock);
        const auto found = last.find(job.view);
        if (running || (!urgent && found != last.end() && Clock::now() - found->second < kBetweenRefreshes)) return;
        running = true;
    }
    std::thread([job = std::move(job), urgent] {
#ifdef _WIN32
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#endif
        try {
            if (urgent) {   // nothing to show yet: the four quick modes first, the ergodic partition after
                core::SweepColourSnapshot quick;
                quick.colours = colourSweepOrbits(job.root, job.orbits, quick.modes, false);
                store(job, std::move(quick));
                ++revision;
            }
            core::SweepColourSnapshot snapshot;
            snapshot.colours = colourSweepOrbits(job.root, job.orbits, snapshot.modes);
            store(job, std::move(snapshot));
            ++revision;
        } catch (...) {}
        const std::lock_guard guard(lock);
        last[job.view] = Clock::now();
        running = false;
    }).detach();
}
}  // namespace

void setSweepColoursInBackground(bool on) { background = on; }
std::uint64_t sweepColourRevision() { return revision; }

std::vector<SweepOrbitColour> windowSweepColours(const std::filesystem::path& root, const std::string& view,
    const std::vector<SweepOrbitRef>& orbits, std::vector<SweepFigure::SweepMode>& modes, SweepColourState& state) {
    state = SweepColourState::exact;
    if (!background || view.empty() || orbits.size() < kSmall) {
        const auto before = modes.size();
        auto colours = colourSweepOrbits(root, orbits, modes);
        // Small views keep their colours too: the first frame of the next session shows them.
        if (background && !view.empty() && !orbits.empty())
            store({root, view, orbits, 0}, {colours, {modes.begin() + std::ptrdiff_t(before), modes.end()}});
        return colours;
    }
    const auto signature = core::sweepColourSignature(root, orbits);
    core::SweepColourSnapshot exact;
    if (core::readSweepColourCache(root, signature, exact) && exact.colours.size() == orbits.size()) {
        store({root, view, orbits, signature}, exact);
        for (auto& mode : exact.modes) modes.push_back(std::move(mode));
        return std::move(exact.colours);
    }
    std::vector<SweepOrbitColour> colours(orbits.size());
    core::SweepColourLatest latest;
    std::size_t matched = 0;
    if (core::readSweepColourLatest(view, latest)) {
        std::unordered_map<std::uint64_t, std::size_t> at;
        at.reserve(latest.orbits.size());
        for (std::size_t i = 0; i < latest.orbits.size(); ++i) at.emplace(latest.orbits[i], i);
        for (std::size_t i = 0; i < orbits.size(); ++i)
            if (const auto found = at.find(core::sweepOrbitId(orbits[i])); found != at.end()) {
                colours[i] = latest.snapshot.colours[found->second];
                ++matched;
            }
    }
    state = matched * 2 >= orbits.size() ? SweepColourState::earlier : SweepColourState::pending;
    if (state == SweepColourState::earlier) for (auto& mode : latest.snapshot.modes) modes.push_back(std::move(mode));
    else colours.assign(orbits.size(), {});
    refresh({root, view, orbits, signature}, state == SweepColourState::pending);
    return colours;
}

std::shared_ptr<const SweepFigure::SweepLyapunov> sweepLyapunovProfile(const std::vector<double>& coordinates,
    const std::vector<SweepOrbitColour>& colours) {
    auto profile = std::make_shared<SweepFigure::SweepLyapunov>();
    profile->total = colours.size();
    std::vector<std::size_t> order;
    for (std::size_t o = 0; o < colours.size(); ++o)
        if (std::isfinite(colours[o].lambda)) order.push_back(o); else ++profile->missing;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return coordinates[a] < coordinates[b]; });
    for (const auto o : order) { profile->x.push_back(coordinates[o]); profile->y.push_back(colours[o].lambda); }
    return profile;
}

}  // namespace dsl
