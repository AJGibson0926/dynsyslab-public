// Rasters of the sweep plot: a settled one on demand, and the background worker that publishes ever better frames of
// the newest view and uses idle time for the overview and for reading chunks no view has needed yet.
#include "SweepLod.hpp"
#include "SweepOverviewCache.hpp"
#include "SweepRefiner.hpp"
#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <list>
#include <mutex>
#include <optional>
#include <thread>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
namespace {
using Clock = SweepRefiner::Clock;
double elapsed(Clock::time_point start) { return std::chrono::duration<double, std::milli>(Clock::now() - start).count(); }

// Slices of work between frames: the first is short so that a gesture is followed at once; later ones lengthen,
// because ever more samples are needed for a difference the eye can see.
constexpr std::chrono::milliseconds kFirstSlice{5}, kShortestSlice{16}, kLongestSlice{60};
}  // namespace

bool SweepRasterRequest::operator==(const SweepRasterRequest& o) const {
    return data == o.data && projection == o.projection && mode == o.mode && saveOverview == o.saveOverview
        && marginX == o.marginX && marginY == o.marginY
        && colors == o.colors && palettes == o.palettes;
}

std::shared_ptr<SweepRaster> renderSweepRaster(const SweepRasterRequest& request, const std::function<bool()>& cancelled, bool background) {
    const auto start = Clock::now();
    if (!request.data || (cancelled && cancelled())) return {};
    SweepRefiner refiner(false, background);
    refiner.begin(request);
    while (!refiner.refine(Clock::now() + std::chrono::milliseconds(50), cancelled)) if (cancelled && cancelled()) return {};
    auto raster = std::make_shared<SweepRaster>();
    raster->request = request;
    raster->request.data.reset();   // a kept picture does not pin the samples
    raster->sourceRevision = request.data->revision;
    refiner.compose(*raster);
    raster->milliseconds = elapsed(start);
    return raster;
}

std::shared_ptr<SweepRaster> renderSweepOverview(SweepRasterRequest request, const std::function<bool()>& cancelled, bool background) {
    request.projection.width = kSweepOverviewWidth;
    request.projection.height = kSweepOverviewHeight;
    std::shared_ptr<SweepRaster> overview;
    for (std::size_t mode = 0; mode < request.palettes.size(); ++mode) {
        if (mode && request.palettes[mode].empty()) continue;
        request.mode = mode;
        request.colors = request.palettes[mode];
        auto raster = renderSweepRaster(request, cancelled, background);
        if (!raster) return {};
        if (!overview) overview = std::move(raster);
        else overview->layers[mode] = std::move(raster->pixels);
    }
    return overview;
}

struct SweepRasterWorker::State {
    mutable std::mutex mutex;
    mutable std::condition_variable changed, published;
    std::atomic<std::uint64_t> generation{0};
    bool stopping{}, busy{};
    std::optional<SweepRasterRequest> wanted;
    std::uint64_t framed{}, finished{}, barrier{};      // of `result`, of the last settled view, and the first allowed to publish
    std::shared_ptr<const SweepRaster> result, overview, home;   // home: stands in until there is an overview
    std::vector<std::shared_ptr<SweepRaster>> frames;   // reused once nobody holds them
    std::list<std::pair<SweepRasterRequest, std::shared_ptr<const SweepRaster>>> settled;   // Reset and Back show them at once
    SweepRefiner refiner{true};
    std::thread thread;

    std::shared_ptr<SweepRaster> frame() {
        for (auto& f : frames) if (f.use_count() == 1) { *f = SweepRaster{{}, std::move(f->pixels)}; return f; }
        auto fresh = std::make_shared<SweepRaster>();
        if (frames.size() < 4) frames.push_back(fresh);
        return fresh;
    }

    // Under `mutex`.
    void keep(const SweepRasterRequest& request, const std::shared_ptr<SweepRaster>& raster) {
        if (!raster->complete) return;
        frames.erase(std::remove(frames.begin(), frames.end(), raster), frames.end());
        // Samples that have grown since make the older pictures useless.
        settled.remove_if([&](const auto& old) { return old.first.data != request.data || old.first == request; });
        settled.emplace_front(request, raster);
        if (request.saveOverview) home = raster;
        if (settled.size() > 6) {   // the home view stays
            auto oldest = std::prev(settled.end());
            if (oldest->first.saveOverview) --oldest;
            settled.erase(oldest);
        }
    }

    // Draws one view until it has settled or another is wanted. A view drawn before is shown as it was and drawn again
    // only to give the next gesture its picture to start from.
    bool draw(const SweepRasterRequest& request, std::uint64_t ticket) {
        bool again;
        { std::lock_guard<std::mutex> lock(mutex); again = finished == ticket; if (again && generation == ticket) busy = false; }
        const auto start = Clock::now();
        const auto superseded = [&] { return generation != ticket; };
        refiner.begin(request);
        auto slice = std::chrono::duration_cast<Clock::duration>(kFirstSlice);
        while (true) {
            const bool done = refiner.refine(Clock::now() + slice, superseded);
            // A superseded view is still shown if it is the first frame: during a long gesture something must move.
            const bool first = slice == kFirstSlice;
            if (superseded() && !first) return false;
            auto raster = frame();
            raster->request = request;
            raster->request.data.reset();
            raster->sourceRevision = request.data->revision;
            refiner.compose(*raster);
            raster->milliseconds = elapsed(start);
            if (again) {
                if (done) return true;
                slice = kLongestSlice;
                continue;
            }
            {
                std::lock_guard<std::mutex> lock(mutex);
                if (ticket < barrier) return false;
                result = raster;
                framed = ticket;
                if (done && !superseded()) { busy = false; finished = ticket; keep(request, raster); }
            }
            published.notify_all();
            if (superseded()) return false;
            if (done) return true;
            slice = std::min<Clock::duration>(kLongestSlice, first ? kShortestSlice : slice * 3 / 2);
        }
    }

    // Nothing is waiting: keep the overview current, then make the rest of the diagram ready for the next zoom.
    void idle(const SweepRasterRequest& request, std::uint64_t ticket) {
        const auto superseded = [&] { return generation != ticket; };
        if (request.saveOverview) {
            refiner.keepAsHome();
            bool stale;
            { std::lock_guard<std::mutex> lock(mutex); stale = !overview || overview->sourceRevision != request.data->revision; }
            if (stale && request.data->startupOverview && request.data->startupOverview->sourceRevision == request.data->revision) {
                std::lock_guard<std::mutex> lock(mutex);
                if (ticket < barrier) return;
                overview = request.data->startupOverview;
                stale = false;
            }
            if (stale) if (auto next = renderSweepOverview(request, superseded, true)) {
                if (!request.data->overviewKey.empty()) writeSweepOverview(request.data->overviewKey, request.data->bounds, *next);
                std::lock_guard<std::mutex> lock(mutex);
                if (ticket >= barrier) overview = std::move(next);
            }
        }
        std::atomic<std::size_t> next{0};
        const auto& parts = request.data->parts;
        SweepRenderThreads::shared().run([&] {
            while (!superseded()) {
                const auto i = next.fetch_add(1);
                if (i >= parts.size()) return;
                (void)parts[i].samples->load();
            }
        }, true);
        static std::once_flag once;
        if (!superseded()) std::call_once(once, expireObsoleteSweepCaches);
    }

    void run() {
        std::unique_lock<std::mutex> lock(mutex);
        while (true) {
            changed.wait(lock, [&] { return stopping || busy; });
            if (stopping) return;
            const auto request = *wanted;
            const auto ticket = generation.load();
            lock.unlock();
            try {
                if (draw(request, ticket)) idle(request, ticket);
            } catch (const std::exception& error) {
                auto failed = std::make_shared<SweepRaster>();
                failed->request = request;
                failed->request.data.reset();
                failed->error = error.what();
                failed->pixels.assign(std::size_t(request.projection.width) * request.projection.height, 0);
                std::lock_guard<std::mutex> guard(mutex);
                if (generation == ticket) { result = std::move(failed); framed = ticket; busy = false; }
            }
            lock.lock();
        }
    }
};

SweepRasterWorker::SweepRasterWorker() : state_(std::make_unique<State>()) {
    state_->thread = std::thread([state = state_.get()] { state->run(); });
}
SweepRasterWorker::~SweepRasterWorker() {
    { std::lock_guard<std::mutex> lock(state_->mutex); state_->stopping = true; ++state_->generation; }
    state_->changed.notify_one();
    state_->thread.join();
}
void SweepRasterWorker::request(SweepRasterRequest request) {
    auto& s = *state_;
    {
        std::lock_guard<std::mutex> lock(s.mutex);
        if (s.wanted && *s.wanted == request) return;
        ++s.generation;
        const auto known = std::find_if(s.settled.begin(), s.settled.end(), [&](const auto& old) { return old.first == request; });
        if (known != s.settled.end()) {
            s.settled.splice(s.settled.begin(), s.settled, known);
            s.result = known->second;
            if (request.saveOverview) s.home = known->second;
            s.framed = s.finished = s.generation;
        }
        s.wanted = std::move(request);
        s.busy = true;
    }
    s.changed.notify_one();
}
void SweepRasterWorker::cancel(bool discard) {
    auto& s = *state_;
    std::lock_guard<std::mutex> lock(s.mutex);
    if (discard) { s.result.reset(); s.overview.reset(); s.home.reset(); s.barrier = s.generation + 1; }
    if (!s.wanted && !discard) return;
    ++s.generation;
    s.wanted.reset();
    s.busy = false;
}
std::shared_ptr<const SweepRaster> SweepRasterWorker::latest() const {
    std::lock_guard<std::mutex> lock(state_->mutex);
    return state_->result;
}
std::shared_ptr<const SweepRaster> SweepRasterWorker::waitForFrame(int milliseconds) const {
    std::unique_lock<std::mutex> lock(state_->mutex);
    state_->published.wait_for(lock, std::chrono::milliseconds(milliseconds),
        [&] { return !state_->busy || state_->framed == state_->generation; });
    return state_->result;
}
std::shared_ptr<const SweepRaster> SweepRasterWorker::overview() const {
    std::lock_guard<std::mutex> lock(state_->mutex);
    return state_->overview ? state_->overview : state_->home;
}
bool SweepRasterWorker::pending() const {
    std::lock_guard<std::mutex> lock(state_->mutex);
    return state_->busy && state_->finished != state_->generation;
}
} // namespace dsl
