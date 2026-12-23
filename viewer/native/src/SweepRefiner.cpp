#include "SweepRefiner.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <emmintrin.h>
#include <numeric>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
namespace {
constexpr std::uint32_t kFirstSamples = 256;   // of the one orbit that opens each column
constexpr std::uint32_t kBatch = 32;           // orbits between two looks at the clock
constexpr int kFraction = 50;                  // binary digits of the fixed-point bin scale

// Always below the window's own thread, so that painting and input never wait for samples; a picture on its way to the
// screen still goes before sweeps computing at BelowNormal.
void yieldToOthers(bool background) {
#ifdef _WIN32
    SetThreadPriority(GetCurrentThread(), background ? THREAD_PRIORITY_LOWEST : THREAD_PRIORITY_BELOW_NORMAL);
#else
    (void)background;
#endif
}

// Where the samples of one chunk land in the half-pixel bins of a view.
struct Bins {
    enum class Path { none, fast, exact } path{Path::none};
    std::uint32_t origin{}, outside{};
    std::uint64_t span{}, scale{}, offset{};
    double y0{}, perValue{}, period{};

    Bins(const SweepColumns& c, double samplePeriod, const SweepProjection& p) {
        const double count = 2.0 * p.height, extent = p.view.y1 - p.view.y0, unit = 0x1p32 / c.range;   // codes per value
        outside = 2 * p.height + 1;
        y0 = p.view.y0; period = p.valuePeriod;
        perValue = count / extent;
        const bool modular = samplePeriod > 0 && (p.valuePeriod > 0
            || (p.view.y0 >= -samplePeriod / 2 && p.view.y1 <= samplePeriod / 2));
        double first = (p.view.y0 - c.y0) * unit, wide = extent * unit, lead = 0;
        if (modular) {
            first -= std::floor(first / 0x1p32) * 0x1p32;
            wide = std::min(wide, 0x1p32);
        } else {
            if (p.valuePeriod > 0) { path = Path::exact; return; }
            const double from = std::max(0.0, first), to = std::min(0x1p32, first + wide);
            if (!(to > from)) return;
            lead = from - first; wide = to - from; first = from;
        }
        // The high plane alone must resolve a bin sixty-four times over.
        if (c.missing || extent * unit < 64.0 * count) { path = Path::exact; return; }
        const double step = count / (extent * unit);
        origin = static_cast<std::uint32_t>(std::min(first, 0x1p32 - 1));
        span = static_cast<std::uint64_t>(std::ceil(wide));
        scale = static_cast<std::uint64_t>(step * double(1ull << kFraction));
        offset = static_cast<std::uint64_t>(lead * step * double(1ull << kFraction));
        path = Path::fast;
    }
    // The bin of a sample; `outside` when it is not in view. The last bin before `outside` is the view's upper edge.
    std::uint32_t fast(std::uint32_t code) const {
        const std::uint64_t d = static_cast<std::uint32_t>(code - origin);
        const auto bin = static_cast<std::uint32_t>((d * scale + offset) >> kFraction);
        return d < span ? bin : outside;
    }
    std::uint32_t exact(const SweepColumns& c, std::uint64_t i) const {
        if (c.gap(i)) return outside;
        const double at = (sweepWrappedValue(c.value(i), y0, period) - y0) * perValue;
        return at >= 0 && at <= outside - 1 ? static_cast<std::uint32_t>(at) : outside;
    }
};

// `color` samples in half-pixel bin `bin`: a tent over the two nearest pixel centres.
inline void deposit(float* column, std::size_t bin, __m128 color) {
    float* pixel = column + 4 * ((bin >> 1) + 1);
    float* other = bin & 1 ? pixel + 4 : pixel - 4;
    _mm_storeu_ps(pixel, _mm_add_ps(_mm_loadu_ps(pixel), _mm_mul_ps(color, _mm_set1_ps(0.75f))));
    _mm_storeu_ps(other, _mm_add_ps(_mm_loadu_ps(other), _mm_mul_ps(color, _mm_set1_ps(0.25f))));
}

// A stride coprime to n near its golden section.
std::uint32_t goldenStride(std::uint32_t n) {
    auto stride = std::max<std::uint32_t>(1, static_cast<std::uint32_t>(n * 0.6180339887));
    while (std::gcd(stride, n) != 1) ++stride;
    return stride;
}
}  // namespace

SweepRenderThreads& SweepRenderThreads::shared() { static SweepRenderThreads threads; return threads; }
SweepRenderThreads::SweepRenderThreads() {
    const auto count = std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2, 1, 6);
    for (std::size_t i = 1; i < count; ++i) threads_.emplace_back([this] { loop(); });
}
SweepRenderThreads::~SweepRenderThreads() {
    { std::lock_guard<std::mutex> lock(mutex_); stopping_ = true; }
    wake_.notify_all();
    for (auto& thread : threads_) thread.join();
}
void SweepRenderThreads::loop() {
    std::uint64_t seen = 0;
    std::unique_lock<std::mutex> lock(mutex_);
    while (true) {
        wake_.wait(lock, [&] { return stopping_ || epoch_ != seen; });
        if (stopping_) return;
        seen = epoch_;
        const auto* work = work_;
        const bool background = background_;
        lock.unlock();
        yieldToOthers(background);
        (*work)();
        lock.lock();
        if (!--running_) done_.notify_one();
    }
}
void SweepRenderThreads::run(const std::function<void()>& work, bool background) {
    std::lock_guard<std::mutex> one(callers_);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        work_ = &work; background_ = background; running_ = threads_.size(); ++epoch_;
    }
    wake_.notify_all();
    work();
    std::unique_lock<std::mutex> lock(mutex_);
    done_.wait(lock, [&] { return !running_; });
}

std::pair<std::size_t, std::size_t> sweepOrbitsInView(const std::vector<SweepOrbitEntry>& orbits, const SweepProjection& p) {
    const auto first = std::partition_point(orbits.begin(), orbits.end(), [&](const auto& o) { return p.x(o.x) < p.view.x0; });
    const auto last = std::partition_point(first, orbits.end(), [&](const auto& o) { return p.x(o.x) <= p.view.x1; });
    return {std::size_t(first - orbits.begin()), std::size_t(last - orbits.begin())};
}

struct SweepRefiner::Brush {
    struct Orbit {
        const SweepColumns* columns;
        const SweepSamples* samples;
        const SweepOrbitStyle* style;      // set when the colour changes from sample to sample
        std::uint64_t first;               // in the chunk's columns
        std::uint32_t sample, count;
        std::uint16_t category;
    };
    std::vector<Orbit> orbits;
    std::vector<std::uint32_t> histogram;
};

void SweepRefiner::begin(const SweepRasterRequest& request) {
    const bool sameSamples = data_ == request.data && orbits_ && mode_ == request.mode;
    if (data_ != request.data || !orbits_) orbits_ = request.data->orbits();
    const auto before = projection_;
    const bool sameMargins = marginX_ == request.marginX && marginY_ == request.marginY;
    data_ = request.data;
    projection_ = request.projection;
    marginX_ = request.marginX; marginY_ = request.marginY;
    mode_ = request.mode;
    const auto formerPalette = palette_;
    const auto width = std::size_t(projection_.width), height = std::size_t(projection_.height);
    palette_.clear();
    for (const auto rgb : request.colors)
        palette_.push_back({(rgb & 255) / 255.0f, ((rgb >> 8) & 255) / 255.0f, ((rgb >> 16) & 255) / 255.0f, 1.0f});
    if (palette_.empty()) palette_.push_back({0.72f, 0.72f, 0.72f, 1.0f});

    if (order_.size() != width || !sameMargins) {   // the view first, then what lies beside it
        order_.clear();
        const auto stride = goldenStride(std::uint32_t(width));
        for (const bool inside : {true, false})
            for (std::size_t i = 0, at = 0; i < width; ++i, at = (at + stride) % width)
                if ((at >= std::size_t(marginX_) && at + marginX_ < width) == inside) order_.push_back(std::uint32_t(at));
    }
    const bool sameSize = columns_.size() == width && sums_.size() == 4 * width * (height + 2);
    auto former = std::move(columns_);
    sums_.resize(4 * width * (height + 2));   // cleared column by column on first use
    columns_.assign(width, {});
    const auto [first, last] = sweepOrbitsInView(*orbits_, projection_);
    const double x0 = projection_.view.x0, perUnit = width / (projection_.view.x1 - x0);
    for (auto i = first; i < last; ++i) {
        const auto& ref = (*orbits_)[i];
        const auto at = std::clamp<std::ptrdiff_t>(std::ptrdiff_t((projection_.x(ref.x) - x0) * perUnit), 0, std::ptrdiff_t(width) - 1);
        auto& column = columns_[std::size_t(at)];
        if (!column.orbits) column.begin = std::uint32_t(i);
        ++column.orbits;
        const float count = float(data_->parts[ref.part].samples->spans()[ref.span].count);
        column.total += std::uint64_t(count);
        // A tent one pixel wide about the orbit: without it, columns holding one orbit and two would alternate.
        const double off = (projection_.x(ref.x) - x0) * perUnit - double(at) - 0.5;
        (off < 0 ? column.left : column.right) += count * float(std::min(0.5, std::abs(off)));
    }
    most_ = 0;
    for (auto& column : columns_) {
        if (column.total) { column.left /= float(column.total); column.right /= float(column.total); }
        most_ = std::max(most_, column.orbits);
        if (column.orbits > 2) column.stride = goldenStride(column.orbits);
    }
    if (remember_ && sameSamples && sameSize && sameMargins && palette_ == formerPalette && error_.empty()) carry(before, former);
    cursor_ = 0; leftovers_.clear(); target_ = 0; passes_ = 0; settled_ = most_ == 0;
    samplesRead_ = 0; orbitsRead_ = 0; error_.clear();
    prior_.valid = false;
    if (!remember_) return;
    // Resampling a resampled picture again and again blurs it: start from the last one drawn from samples.
    if (shown_.valid && shown_.fresh) { std::swap(anchor_, shown_); shown_.valid = false; }
    adopt();
}

// Moves the columns that the pan from `before` leaves in the raster, with the samples they hold.
void SweepRefiner::carry(const SweepProjection& before, std::vector<Column>& former) {
    const auto &a = before.view, &b = projection_.view;
    const double dx = (b.x1 - b.x0) / projection_.width, dy = (b.y1 - b.y0) / projection_.height;
    if (!before.sameAxes(projection_) || before.height != projection_.height || before.valuePeriod != projection_.valuePeriod
        || std::abs((a.x1 - a.x0) / before.width - dx) > 1e-9 * dx
        || std::abs(a.y0 - b.y0) > 1e-6 * dy || std::abs(a.y1 - b.y1) > 1e-6 * dy) return;
    const double moved = (b.x0 - a.x0) / dx;
    const auto width = std::ptrdiff_t(columns_.size()), shift = std::ptrdiff_t(std::llround(std::clamp(moved, -1e9, 1e9)));
    if (std::abs(moved - double(shift)) > 1e-4 || std::abs(shift) >= width) return;
    const std::size_t block = 4 * (std::size_t(projection_.height) + 2);
    for (std::ptrdiff_t i = 0; i < width; ++i) {
        const auto to = shift >= 0 ? i : width - 1 - i, from = to + shift;   // never over a column still to be moved
        if (from < 0 || from >= width) continue;
        const auto& old = former[std::size_t(from)];
        auto& column = columns_[std::size_t(to)];
        // The columns at the raster's ends may have been cut; rounding may give an orbit to the neighbour.
        if (!old.visited || old.begin != column.begin || old.orbits != column.orbits || old.total != column.total) continue;
        const float left = column.left, right = column.right;
        column = old;
        column.left = left; column.right = right;
        if (shift) std::memmove(sums_.data() + std::size_t(to) * block, sums_.data() + std::size_t(from) * block, block * sizeof(float));
    }
}

void SweepRefiner::keepAsHome() { if (shown_.valid) home_ = shown_; }

// Resamples the pictures at hand onto the new view, each column from the one that covers most of it.
void SweepRefiner::adopt() {
    const auto usable = [&](const Picture& p) { return p.valid && p.mode == mode_ && p.projection.sameAxes(projection_); };
    constexpr int kept = 3;
    const Picture* sources[kept] = {usable(anchor_) ? &anchor_ : nullptr, usable(shown_) ? &shown_ : nullptr, usable(home_) ? &home_ : nullptr};
    if (!sources[0] && !sources[1] && !sources[2]) return;
    const int width = projection_.width, height = projection_.height;
    const auto& v = projection_.view;
    const double dx = (v.x1 - v.x0) / width, dy = (v.y1 - v.y0) / height;
    prior_.pixels.resize(4 * std::size_t(width) * height);
    prior_.samples.assign(width, 0);
    fade_.assign(width, 1);
    struct Row { std::int32_t at; float weight; };
    std::vector<Row> rows[kept];
    double share[kept]{};     // of a column that each source covers
    double sharp[kept]{};     // its pixels per pixel of the view, at most 1
    for (int s = 0; s < kept; ++s) if (sources[s]) {
        const auto& p = sources[s]->projection;
        const double period = std::max(projection_.valuePeriod, p.valuePeriod), oldDy = (p.view.y1 - p.view.y0) / p.height;
        rows[s].resize(height);
        int covered = 0;
        for (int r = 0; r < height; ++r) {
            const double at = (sweepWrappedValue(v.y0 + (r + 0.5) * dy, p.view.y0, period) - p.view.y0) / oldDy;
            if (!(at >= 0 && at <= p.height)) { rows[s][r] = {-1, 0}; continue; }
            const double centre = std::clamp(at - 0.5, 0.0, double(p.height - 1));
            const int low = std::min(int(centre), std::max(0, p.height - 2));
            rows[s][r] = {low, float(centre - low)};
            ++covered;
        }
        share[s] = double(covered) / height;
        sharp[s] = std::min(1.0, dx / ((p.view.x1 - p.view.x0) / p.width) * dy / oldDy);
    }
    // The sharpest picture that covers at least half the rows, else the one that covers most. The rows it lacks are drawn from
    // the samples at once: an enlarged home view in place of a picture that is there already would turn a pan into blocks.
    const auto better = [&](int s, int than) {
        const bool most = share[s] >= 0.5, other = share[than] >= 0.5;
        if (most != other) return most;
        return most && std::abs(sharp[s] - sharp[than]) > 0.01 ? sharp[s] > sharp[than] : share[s] > share[than] + 0.01;
    };
    std::atomic<int> next{0};
    SweepRenderThreads::shared().run([&] {
        for (int begin; (begin = next.fetch_add(16)) < width;) for (int c = begin; c < std::min(width, begin + 16); ++c) {
            const double x = v.x0 + (c + 0.5) * dx;
            int chosen = -1;
            double at = 0;
            for (int s = 0; s < kept; ++s) if (sources[s]) {
                const auto& p = sources[s]->projection;
                const double a = (x - p.view.x0) / (p.view.x1 - p.view.x0) * p.width;
                if (a >= 0 && a <= p.width && share[s] > 0 && (chosen < 0 || better(s, chosen))) { chosen = s; at = a; }
            }
            if (chosen < 0) continue;
            const auto& source = *sources[chosen];
            const auto& p = source.projection;
            const double magnify = dx / ((p.view.x1 - p.view.x0) / p.width) * dy / ((p.view.y1 - p.view.y0) / p.height);
            const double centre = std::clamp(at - 0.5, 0.0, double(p.width - 1));
            const int left = std::min(int(centre), std::max(0, p.width - 2)), right = std::min(left + 1, p.width - 1);
            // A moved or reduced picture is as good as its samples. An enlarged one is blurred: it only fills in until
            // the first few orbits show where the curves and edges are.
            const bool enlarged = magnify < 0.9;
            const float samples = source.samples[std::min(int(at), p.width - 1)] * float(std::min(1.0, magnify));
            prior_.samples[c] = enlarged ? std::min(samples, float(height)) : samples;
            fade_[c] = enlarged ? 1 / (4.0f * height) : 0.0f;
            const auto* a = source.pixels.data() + 4 * std::size_t(left) * p.height;
            const auto* b = source.pixels.data() + 4 * std::size_t(right) * p.height;
            const __m128 scale = _mm_set1_ps(float(magnify)), wx = _mm_set1_ps(float(centre - left));
            const std::size_t up = p.height > 1 ? 4 : 0;
            const auto mix = [](__m128 from, __m128 to, __m128 w) { return _mm_add_ps(from, _mm_mul_ps(_mm_sub_ps(to, from), w)); };
            auto* out = prior_.pixels.data() + 4 * std::size_t(c) * height;
            for (int r = 0; r < height; ++r, out += 4) {
                const auto row = rows[chosen][r];
                if (row.at < 0) { _mm_storeu_ps(out, _mm_set1_ps(-1)); continue; }
                const auto *pa = a + 4 * std::size_t(row.at), *pb = b + 4 * std::size_t(row.at);
                const auto low = mix(_mm_loadu_ps(pa), _mm_loadu_ps(pb), wx), high = mix(_mm_loadu_ps(pa + up), _mm_loadu_ps(pb + up), wx);
                _mm_storeu_ps(out, _mm_mul_ps(mix(low, high, _mm_set1_ps(row.weight)), scale));
            }
        }
    }, background_);
    prior_.valid = true;
}

// Adds the gathered orbits to a column. Orbits of one colour share a histogram, so that each colour touches a pixel once.
void SweepRefiner::paint(std::size_t index, Brush& brush) {
    auto& column = columns_[index];
    auto* sums = accumulator(index);
    if (!column.visited) std::memset(sums, 0, 4 * sizeof(float) * (std::size_t(projection_.height) + 2));
    const std::size_t bins = 2 * std::size_t(projection_.height);
    const std::size_t firstRow = 2 * std::size_t(marginY_), rows = bins - 2 * firstRow;   // the bins that count
    const auto colorOf = [&](std::size_t category) { return _mm_loadu_ps(palette_[category < palette_.size() ? category : 0].data()); };
    std::sort(brush.orbits.begin(), brush.orbits.end(), [](const auto& a, const auto& b) {
        return a.category != b.category ? a.category < b.category : a.columns->high + a.first < b.columns->high + b.first;
    });
    auto* counts = brush.histogram.data();
    std::uint64_t sampled = 0;
    for (std::size_t i = 0; i < brush.orbits.size(); ++i) {
        const auto& orbit = brush.orbits[i];
        const auto& c = *orbit.columns;
        const Bins where(c, orbit.samples->period(), projection_);
        sampled += orbit.count;
        if (orbit.style) {
            const auto bands = orbit.style->bands;
            auto phase = (std::size_t(orbit.sample) + orbit.style->shift) % bands;
            for (std::uint32_t n = 0; n < orbit.count && where.path != Bins::Path::none; ++n, phase = phase + 1 == bands ? 0 : phase + 1) {
                const auto bin = where.path == Bins::Path::fast ? where.fast(c.high[orbit.first + n]) : where.exact(c, orbit.first + n);
                if (bin > bins) continue;
                deposit(sums, std::min<std::size_t>(bin, bins - 1), colorOf(orbit.style->addressBase + phase));
                column.hits += std::min<std::size_t>(bin, bins - 1) - firstRow < rows;
            }
        } else if (where.path == Bins::Path::fast) {
            const auto* codes = c.high + orbit.first;
            for (std::uint32_t n = 0; n < orbit.count; ++n) ++counts[where.fast(codes[n])];
        } else if (where.path == Bins::Path::exact) {
            for (std::uint32_t n = 0; n < orbit.count; ++n) ++counts[where.exact(c, orbit.first + n)];
        }
        if (i + 1 < brush.orbits.size() && brush.orbits[i + 1].category == orbit.category) continue;
        counts[bins - 1] += counts[bins];   // the view's upper edge
        counts[bins] = counts[bins + 1] = 0;
        const auto color = colorOf(orbit.category);
        const __m128i zero = _mm_setzero_si128();
        for (std::size_t b = 0; b < bins; b += 4) {
            auto* four = reinterpret_cast<__m128i*>(counts + b);
            if (_mm_movemask_epi8(_mm_cmpeq_epi32(_mm_loadu_si128(four), zero)) == 0xffff) continue;
            for (std::size_t k = b; k < b + 4; ++k) if (const auto n = counts[k]) {
                deposit(sums, k, _mm_mul_ps(color, _mm_set1_ps(float(n))));
                if (k - firstRow < rows) column.hits += n;
            }
            _mm_storeu_si128(four, zero);
        }
    }
    column.visited += sampled;
    samplesRead_ += std::size_t(sampled);
}

// Brings a column to `target` orbits, or only opens it when the target is 0. False when interrupted.
bool SweepRefiner::advance(std::size_t index, std::uint32_t target, Brush& brush, Clock::time_point deadline,
                           const std::function<bool()>& cancelled) {
    auto& column = columns_[index];
    const bool opening = target == 0;
    if (opening && (column.partial || column.next)) return true;
    target = std::min(opening ? column.orbits : target, column.orbits);
    while (column.next < target) {
        brush.orbits.clear();
        while (column.next < target && brush.orbits.size() < (opening ? 1 : kBatch)) {
            const auto& ref = (*orbits_)[column.begin + std::uint64_t(column.next) * column.stride % column.orbits];
            const auto& part = data_->parts[ref.part];
            const auto& span = part.samples->spans()[ref.span];
            const auto* columns = part.samples->resident();
            if (!columns && !part.samples->failed()) {
                // Reading an archive takes milliseconds: draw what is at hand first when time is up.
                if (!brush.orbits.empty() && Clock::now() > deadline) break;
                columns = part.samples->load();
            }
            if (!columns) {
                std::lock_guard<std::mutex> lock(mutex_);
                if (error_.empty()) error_ = part.samples->error();
                column.total -= span.count;
                ++column.next;
                continue;
            }
            const auto* style = span.orbit < part.styles.size() ? &part.styles[span.orbit] : nullptr;
            // The piece that opened the column is not read twice.
            const auto from = column.partial, count = opening ? std::min(kFirstSamples, span.count) : span.count - from;
            brush.orbits.push_back({columns, part.samples.get(), style && style->perSample(mode_) ? style : nullptr,
                std::uint64_t(span.first) + from, span.sample + from, count, style ? style->category[mode_] : std::uint16_t{0}});
            if (from + count < span.count) column.partial = from + count;
            else { ++column.next; column.partial = 0; ++orbitsRead_; }
        }
        if (!brush.orbits.empty()) paint(index, brush);
        if (opening && !brush.orbits.empty()) return true;
        if (column.next < target && (Clock::now() > deadline || (cancelled && cancelled()))) return false;
    }
    return true;
}

bool SweepRefiner::refine(Clock::time_point deadline, const std::function<bool()>& cancelled) {
    while (!settled_) {
        std::vector<std::uint32_t> resume;
        resume.swap(leftovers_);
        std::atomic<std::size_t> resumed{0};
        std::atomic<bool> stop{false};
        SweepRenderThreads::shared().run([&] {
            Brush brush;
            brush.histogram.assign(2 * std::size_t(projection_.height) + 4, 0);
            while (!stop) {
                std::uint32_t column;
                if (const auto r = resumed.fetch_add(1); r < resume.size()) column = resume[r];
                else if (const auto i = cursor_.fetch_add(1); i < order_.size()) column = order_[i];
                else return;
                if (!advance(column, target_, brush, deadline, cancelled)) {
                    std::lock_guard<std::mutex> lock(mutex_);
                    leftovers_.push_back(column);
                }
                if (Clock::now() > deadline || (cancelled && cancelled())) stop = true;
            }
        }, background_);
        for (auto r = resumed.load(); r < resume.size(); ++r) leftovers_.push_back(resume[r]);
        if (cursor_ >= order_.size() && leftovers_.empty()) {
            ++passes_;
            settled_ = target_ >= most_;
            target_ = target_ ? target_ * 2 : 1;
            cursor_ = 0;
        }
        if (stop) break;
    }
    return settled_;
}

void SweepRefiner::compose(SweepRaster& raster) {
    const int width = projection_.width, height = projection_.height;
    raster.pixels.resize(std::size_t(width) * height);
    if (remember_) {
        shown_.projection = projection_; shown_.mode = mode_;
        shown_.samples.resize(width);
    }
    auto& estimates = remember_ ? shown_.pixels : scratch_;
    estimates.resize(4 * std::size_t(width) * height);
    std::atomic<int> next{0}, mapped{0};
    std::atomic<int> finished{0};
    std::atomic<std::uint64_t> ownShare{0}, drawn{0};   // of columns, in thousandths
    SweepRenderThreads::shared().run([&] {
        constexpr int block = 16;
        const std::size_t bytes = 4 * sizeof(float) * height;
        const __m128 knee = _mm_set_ps(1, 550.0f, 45.0f, 0.20f), share = _mm_set_ps(0, 0.18f * 255, 0.24f * 255, 0.20f * 255);
        for (int begin; (begin = next.fetch_add(block)) < width;) {
            const int end = std::min(width, begin + block);
            for (int c = begin; c < end; ++c) {
                const auto& column = columns_[c];
                auto* out = estimates.data() + 4 * std::size_t(c) * height;
                const double seen = double(column.visited), total = double(column.total);
                const double trust = prior_.valid && seen < total ? prior_.samples[c] * (1 - seen / total) * std::max(0.0, 1 - seen * fade_[c]) : 0;
                if (remember_) shown_.samples[c] = float(std::min(seen + trust, total));
                if (!(total > 0) || !(seen + trust > 0)) { std::memset(out, 0, bytes); continue; }
                ownShare += std::uint64_t(1000 * seen / (seen + trust)); drawn += 1000;
                const auto* sums = accumulator(c) + 4;
                const __m128 alone = _mm_set1_ps(seen > 0 ? float(total / seen) : 0.0f);
                if (!(trust > 0)) {
                    for (int r = 0; r < height; ++r) _mm_storeu_ps(out + 4 * r, _mm_mul_ps(_mm_loadu_ps(sums + 4 * r), alone));
                    continue;
                }
                const __m128 mixed = _mm_set1_ps(float(total / (seen + trust))), old = _mm_set1_ps(float(trust / (seen + trust)));
                const auto* prior = prior_.pixels.data() + 4 * std::size_t(c) * height;
                for (int r = 0; r < height; ++r) {
                    const auto sum = seen > 0 ? _mm_loadu_ps(sums + 4 * r) : _mm_setzero_ps();
                    _mm_storeu_ps(out + 4 * r, prior[4 * r + 3] < 0 ? _mm_mul_ps(sum, alone)
                        : _mm_add_ps(_mm_mul_ps(sum, mixed), _mm_mul_ps(_mm_loadu_ps(prior + 4 * r), old)));
                }
            }
            finished += end - begin;
        }
        while (finished < width) std::this_thread::yield();   // the next step reads across block borders
        for (int begin; (begin = mapped.fetch_add(block)) < width;) {
            const int end = std::min(width, begin + block);
            struct Mix { const float *own, *before, *after; __m128 self, right, left; } mix[block];
            for (int c = begin; c < end; ++c) {
                const auto* own = estimates.data() + 4 * std::size_t(c) * height;
                const bool first = c == 0, last = c == width - 1;
                mix[c - begin] = {own, first ? own : own - 4 * std::size_t(height), last ? own : own + 4 * std::size_t(height),
                    _mm_set1_ps(1 - columns_[c].left - columns_[c].right),
                    _mm_set1_ps(first ? 0 : columns_[c - 1].right), _mm_set1_ps(last ? 0 : columns_[c + 1].left)};
            }
            for (int r = 0; r < height; ++r) {
                auto* row = raster.pixels.data() + std::size_t(height - 1 - r) * width + begin;
                for (int c = 0; c < end - begin; ++c) {
                    const auto& m = mix[c];
                    const __m128 e = _mm_add_ps(_mm_mul_ps(_mm_loadu_ps(m.own + 4 * r), m.self),
                        _mm_add_ps(_mm_mul_ps(_mm_loadu_ps(m.before + 4 * r), m.right), _mm_mul_ps(_mm_loadu_ps(m.after + 4 * r), m.left)));
                    // (b, g, r, n) * 255 sweepOpacity(n) / n: premultiplied colour and alpha in one product.
                    __m128 k = _mm_div_ps(share, _mm_add_ps(_mm_shuffle_ps(e, e, 0xff), knee));
                    k = _mm_add_ps(k, _mm_movehl_ps(k, k));
                    k = _mm_add_ss(k, _mm_shuffle_ps(k, k, 1));
                    const __m128i pixel = _mm_packs_epi32(_mm_cvtps_epi32(_mm_mul_ps(e, _mm_shuffle_ps(k, k, 0))), _mm_setzero_si128());
                    row[c] = static_cast<std::uint32_t>(_mm_cvtsi128_si32(_mm_packus_epi16(pixel, pixel)));
                }
            }
        }
    }, background_);
    if (remember_) { shown_.valid = true; shown_.fresh = settled_ || 2 * ownShare > drawn; }
    double visible = 0;
    for (int c = marginX_; c < width - marginX_; ++c) if (const auto& column = columns_[std::size_t(c)]; column.visited)
        visible += column.visited == column.total ? double(column.hits) : double(column.hits) * double(column.total) / double(column.visited);
    raster.visible = static_cast<std::uint64_t>(visible + 0.5);
    raster.complete = settled_;
    raster.stats = {samplesRead_, orbitsRead_, passes_};
    raster.error = error_;
}
}  // namespace dsl
