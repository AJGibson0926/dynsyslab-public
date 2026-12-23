#pragma once
// Progressive drawing of one view (docs/architecture/SWEEP_DISPLAY.md).
//
// A bifurcation diagram is a row of independent columns: the pixel column at x holds the orbits whose parameter falls
// in it, and its picture is the histogram of their samples. The refiner estimates every column's histogram from a few
// orbits and keeps adding orbits, so each frame has full pixel resolution and only the sampling noise shrinks. The
// orbits of a column are visited in golden-ratio order (Kronecker sequence: Niederreiter 1992, Random Number Generation
// and Quasi-Monte Carlo Methods, SIAM, doi:10.1137/1.9781611970081), which spreads every prefix evenly over the column.
// Estimates that sharpen while they are shown follow online aggregation (Hellerstein, Haas & Wang 1997, SIGMOD,
// doi:10.1145/253260.253291).
//
// Until a column is finished, what the previous view showed at the same place serves as prior information, weighted by
// the number of samples behind it and by how much it has been magnified. The weight falls to zero as the column fills,
// so a settled frame depends on nothing but the samples: each counted once, with no approximation beyond the half-pixel
// bins along the value axis.
//
// A pan along the parameter changes no column, only its place: the columns still in the raster are moved with all their
// samples, and only those that come in are drawn. A pan along the value axis reads the columns again for the rows that come
// in; the rows already drawn keep their picture meanwhile.
#include "SweepLod.hpp"
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>
#include <utility>

namespace dsl {
// [first, last) of the orbits whose parameter lies in the view.
std::pair<std::size_t, std::size_t> sweepOrbitsInView(const std::vector<SweepOrbitEntry>&, const SweepProjection&);

// Threads that draw together with the caller: at most half the processors and at most six in all, below the priority
// of the window's own thread, and lower still for work nobody is waiting for.
class SweepRenderThreads {
public:
    static SweepRenderThreads& shared();
    void run(const std::function<void()>& work, bool background = false);   // every thread calls work() once
    ~SweepRenderThreads();
private:
    SweepRenderThreads();
    void loop();
    std::mutex callers_, mutex_;
    std::condition_variable wake_, done_;
    const std::function<void()>* work_{};
    std::uint64_t epoch_{};
    std::size_t running_{};
    bool background_{}, stopping_{};
    std::vector<std::thread> threads_;
};

class SweepRefiner {
public:
    using Clock = std::chrono::steady_clock;
    // `remember`: carry pictures from view to view. `background`: yield to everything else.
    explicit SweepRefiner(bool remember, bool background = false) : remember_(remember), background_(background) {}
    void begin(const SweepRasterRequest&);
    // Adds samples until the deadline. True once the view is settled.
    bool refine(Clock::time_point deadline, const std::function<bool()>& cancelled = {});
    // Writes the present estimate into the raster's pixels, count and status.
    void compose(SweepRaster&);
    // Keeps the present picture as a second prior for later views (the home view).
    void keepAsHome();
private:
    struct Column {
        std::uint32_t begin{}, orbits{}, next{}, stride{1}, partial{};
        std::uint64_t total{}, visited{}, hits{};
        float left{}, right{};             // shares of its samples that antialiasing gives the neighbours
    };
    struct Picture {                       // linear density (b, g, r, samples) per pixel, columns bottom-up
        SweepProjection projection;
        std::size_t mode{};
        std::vector<float> pixels;         // 4 floats per pixel
        std::vector<float> samples;        // per column: the samples behind the estimate
        bool valid{}, fresh{};             // fresh: drawn mostly from its own samples, not from an earlier picture
    };
    struct Brush;
    bool advance(std::size_t column, std::uint32_t target, Brush&, Clock::time_point deadline, const std::function<bool()>& cancelled);
    void paint(std::size_t column, Brush&);
    void adopt();
    void carry(const SweepProjection& before, std::vector<Column>& columns);
    float* accumulator(std::size_t column) { return sums_.data() + column * 4 * (std::size_t(projection_.height) + 2); }

    bool remember_, background_;
    std::shared_ptr<const SweepLodData> data_;
    std::shared_ptr<const std::vector<SweepOrbitEntry>> orbits_;
    SweepProjection projection_;
    int marginX_{}, marginY_{};            // drawn beyond the view: after it, and not counted
    std::size_t mode_{};
    std::vector<std::array<float, 4>> palette_;
    std::vector<Column> columns_;
    std::vector<std::uint32_t> order_;     // columns in the order of drawing: spread over the width
    std::vector<float> sums_;              // per pixel, with one spare pixel below and above each column
    std::vector<std::uint32_t> leftovers_; // columns interrupted during the present pass
    std::atomic<std::size_t> cursor_{};
    std::uint32_t target_{};               // orbits per column after the present pass; 0: a piece of the first orbit
    std::uint32_t most_{};
    std::atomic<std::size_t> samplesRead_{}, orbitsRead_{};
    std::size_t passes_{};
    bool settled_{};
    std::mutex mutex_;
    std::string error_;
    Picture shown_, anchor_, home_, prior_; // anchor_: the last fresh one; prior_.samples: the trust in each column
    std::vector<float> fade_;              // new samples after which a blurred column of the prior counts for nothing
    std::vector<float> scratch_;           // the estimate when no picture is remembered
};
}  // namespace dsl
