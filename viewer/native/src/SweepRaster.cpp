#include "SweepLod.hpp"
#include "SweepOverviewCache.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <future>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
namespace {
bool sameGeometry(const SweepRasterRequest& first, const SweepRasterRequest& second) {
    const auto& a = first.projection;
    const auto& b = second.projection;
    return a.width == b.width && a.height == b.height
        && a.logarithmic == b.logarithmic && a.accumulation == b.accumulation && a.detailPixels == b.detailPixels
        && a.valuePeriod == b.valuePeriod
        && a.view.x0 == b.view.x0 && a.view.x1 == b.view.x1 && a.view.y0 == b.view.y0 && a.view.y1 == b.view.y1;
}

bool sameAppearance(const SweepRasterRequest& first, const SweepRasterRequest& second) {
    return first.saveOverview == second.saveOverview && first.mode == second.mode
        && first.colors == second.colors && first.palettes == second.palettes && sameGeometry(first, second);
}

bool adequatePreview(const SweepRasterRequest& previous, const SweepRasterRequest& next) {
    const auto& a = previous.projection;
    const auto& b = next.projection;
    if (a.logarithmic != b.logarithmic || a.accumulation != b.accumulation) return false;
    // A fitted raster covers a zoomed viewport geometrically, but its pixels
    // can be much larger on screen. Start publishing the new detail early.
    if ((a.view.x1 - a.view.x0) * b.width > 1.25 * (b.view.x1 - b.view.x0) * a.width
        || (a.view.y1 - a.view.y0) * b.height > 1.25 * (b.view.y1 - b.view.y0) * a.height) return false;
    const double width = std::min(a.view.x1, b.view.x1) - std::max(a.view.x0, b.view.x0);
    const double height = std::min(a.view.y1, b.view.y1) - std::max(a.view.y0, b.view.y0);
    return width > 0 && height > 0 && width * height >=
        0.75 * (b.view.x1 - b.view.x0) * (b.view.y1 - b.view.y0);
}
}

bool SweepRasterRequest::operator==(const SweepRasterRequest& other) const {
    return data && other.data && data->revision == other.data->revision
        && sameAppearance(*this, other);
}
namespace {
using RasterPalettes = std::array<const std::vector<std::uint32_t>*, 5>;
RasterPalettes rasterPalettes(const SweepRasterRequest& request) {
    RasterPalettes palettes{};
    if (request.mode >= palettes.size()) throw std::invalid_argument("Invalid sweep colour mode");
    palettes[request.mode] = &request.colors;
    for (std::size_t mode = 0; mode < palettes.size(); ++mode)
        if (mode != request.mode && !request.palettes[mode].empty()) palettes[mode] = &request.palettes[mode];
    return palettes;
}

std::uint32_t colorFor(const std::vector<std::uint32_t>& colors, std::size_t category) {
    return category < colors.size() ? colors[category] : 0xb8b8b8u;
}

constexpr std::uint64_t hashSeed = 1469598103934665603ull;
void mix(std::uint64_t& key, std::uint64_t value) { key = (key ^ value) * 1099511628211ull; }

struct FitIdentities {
    std::uint64_t render{}, revision{};
    std::vector<std::uint64_t> parts;
    std::array<std::vector<std::uint64_t>, 5> colorParts;
};

FitIdentities fitIdentities(const SweepRasterRequest& request) {
    const auto palettes = rasterPalettes(request);
    FitIdentities result;
    result.render = hashSeed;
    std::uint64_t detail{};
    static_assert(sizeof(detail) == sizeof(request.projection.detailPixels));
    std::memcpy(&detail, &request.projection.detailPixels, sizeof(detail));
    mix(result.render, detail);
    result.parts.reserve(request.data->parts.size());
    for (const auto& part : request.data->parts) {
        result.parts.push_back(part.geometrySignature);
        for (std::size_t mode = 0; mode < palettes.size(); ++mode) {
            if (!palettes[mode]) continue;
            auto key = part.geometrySignature;
            const auto& palette = *palettes[mode];
            if (part.styles.empty()) mix(key, colorFor(palette, 0));
            for (const auto& style : part.styles) {
                const auto period = mode == 1 && style.addressBase && style.bands > 1 ? style.bands : 1;
                mix(key, period);
                for (std::size_t sample = 0; sample < period; ++sample)
                    mix(key, colorFor(palette, style.at(mode, sample)));
            }
            result.colorParts[mode].push_back(key);
        }
    }
    result.revision = result.render;
    const auto fingerprint = [&](std::vector<std::uint64_t> sorted) {
        std::sort(sorted.begin(), sorted.end());
        mix(result.revision, sorted.size());
        for (const auto identity : sorted) mix(result.revision, identity);
    };
    fingerprint(result.parts);
    for (const auto& colors : result.colorParts) fingerprint(colors);
    return result;
}

std::shared_ptr<SweepRaster> renderSweepFrames(const SweepRasterRequest& request,
                                               const std::function<bool()>& cancelled,
                                               const SweepRaster* previous = nullptr,
                                               const FitIdentities* fit = nullptr,
                                               const SweepRasterProgress& preview = {}) {
    const auto started = std::chrono::steady_clock::now();
    const bool profile = std::getenv("DYNSYSLAB_SWEEP_PROFILE") != nullptr;
    auto image = std::make_shared<SweepRaster>(); image->request = request;
    const auto& p = request.projection;
    if (!request.data || p.width <= 0 || p.height <= 0 || std::uint64_t(p.width) * p.height > 8u * 1024u * 1024u)
        throw std::invalid_argument("Invalid sweep raster dimensions");
    image->sourceRevision = request.data->revision;

    const auto& v = p.view;
    const double sx = p.width / (v.x1 - v.x0), sy = p.height / (v.y1 - v.y0);
    // Accumulate coverage and colour before compositing. Overlapping sweep categories then
    // contribute in proportion to their density, independent of the index traversal order.
    const auto size = static_cast<std::size_t>(p.width) * p.height;
    auto accumulation = std::make_shared<SweepRasterAccumulation>();
    using RGB = SweepRasterAccumulation::RGB;
    auto& density = accumulation->density;
    auto& sums = accumulation->colors;
    density.resize(size);
    const auto palettes = rasterPalettes(request);
    std::array<bool, 5> hasCategories{};
    for (const auto& part : request.data->parts) for (const auto& style : part.styles) {
        for (std::size_t m = 0; m < hasCategories.size(); ++m) hasCategories[m] |= style.category[m] != 0;
        hasCategories[1] |= style.addressBase != 0;
    }
    std::vector<std::size_t> modes, blended;
    for (std::size_t m = 0; m < palettes.size(); ++m) if (palettes[m]) {
        modes.push_back(m);
        if (fit || (!palettes[m]->empty() && hasCategories[m])) { sums[m].resize(size); blended.push_back(m); }
    }
    const auto channels = [](std::uint32_t rgb) -> RGB {
        return {float((rgb >> 16) & 255), float((rgb >> 8) & 255), float(rgb & 255)};
    };
    const auto* prior = previous ? previous->accumulation.get() : nullptr;
    if (!(prior && fit && prior->renderSignature == fit->render && prior->density.size() == size)) prior = nullptr;
    const auto sort = [](auto values) { std::sort(values.begin(), values.end()); return values; };
    struct PartWork { bool density = true; unsigned colors{}; };
    std::vector<PartWork> work(request.data->parts.size());
    unsigned allColors = 0, incrementalColors = 0;
    for (const auto m : blended) allColors |= 1u << m;
    for (auto& task : work) task.colors = allColors;
    bool incrementalDensity = false;
    if (fit) {
        accumulation->renderSignature = fit->render;
        accumulation->parts = sort(fit->parts);
        const auto reuse = [&](const auto& sorted, const auto& added, auto reused, auto skip) {
            if (!std::includes(sorted.begin(), sorted.end(), reused.begin(), reused.end())) return false;
            for (std::size_t i = 0; i < added.size() && !reused.empty(); ++i) {
                const auto match = std::lower_bound(reused.begin(), reused.end(), added[i]);
                if (match != reused.end() && *match == added[i]) { skip(work[i]); reused.erase(match); }
            }
            return true;
        };
        if (prior && reuse(accumulation->parts, fit->parts, prior->parts, [](PartWork& task) { task.density = false; })) {
            incrementalDensity = true;
            image->visible = previous->visible;
            density = prior->density;
        }
        for (const auto mode : blended) {
            auto& sorted = accumulation->colorParts[mode];
            sorted = sort(fit->colorParts[mode]);
            if (prior && prior->colors[mode].size() == size
                && reuse(sorted, fit->colorParts[mode], prior->colorParts[mode],
                    [mode](PartWork& task) { task.colors &= ~(1u << mode); })) {
                sums[mode] = prior->colors[mode];
                incrementalColors |= 1u << mode;
            }
        }
    }
    if (profile && fit) {
        std::fprintf(stderr, "Sweep fit tile %dx%d: coverage %zu/%zu parts reused, colour mask 0x%x/0x%x\n",
            p.width, p.height, incrementalDensity ? prior->parts.size() : std::size_t{}, work.size(),
            incrementalColors, allColors);
    }
    const auto finishPixels = [&](SweepRaster& frame, unsigned colorMask) {
        std::array<std::vector<std::uint32_t>*, 5> output{};
        std::array<RGB, 5> flat{};
        for (const auto m : modes) {
            if (!(colorMask & (1u << m))) continue;
            output[m] = m == request.mode ? &frame.pixels : &frame.layers[m];
            output[m]->assign(size, 0);
            flat[m] = channels(palettes[m]->empty() ? 0xb8b8b8u : palettes[m]->front());
        }
        for (std::size_t i = 0; i < size; ++i) {
            if ((i & 4095) == 0 && cancelled && cancelled()) return false;
            const auto weight = density[i];
            if (weight <= 0) continue;
            const float opacity = sweepOpacity(weight);
            const auto alpha = std::uint32_t(255 * opacity + 0.5f) << 24;
            const auto weighted = opacity / weight;
            for (const auto m : modes) {
                if (!output[m]) continue;
                const auto& rgb = sums[m].empty() ? flat[m] : sums[m][i];
                const float scale = sums[m].empty() ? opacity : weighted;
                const auto channel = [&](float component) {
                    return static_cast<std::uint32_t>(std::clamp(component * scale + 0.5f, 0.0f, 255.0f));
                };
                (*output[m])[i] = alpha
                    | (channel(rgb[0]) << 16) | (channel(rgb[1]) << 8) | channel(rgb[2]);
            }
        }
        frame.milliseconds = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - started).count();
        return true;
    };

    const auto visit = [&](std::size_t i, bool addDensity, unsigned colorMask) {
        if (!addDensity && !colorMask) return true;
        const auto& part = request.data->parts[i];
        std::vector<std::size_t> active;
        for (const auto m : blended) if (colorMask & (1u << m)) active.push_back(m);
        const SweepPointSink accumulate = [&](const SweepPoint& point, std::uint64_t count) {
            if (addDensity) image->visible += count;
            const double x = std::clamp((p.x(point.x) - v.x0) * sx - 0.5, 0.0, double(p.width - 1));
            const double y = std::clamp((v.y1 - point.y) * sy - 0.5, 0.0, double(p.height - 1));
            const int px = static_cast<int>(x), py = static_cast<int>(y);
            std::array<RGB, 5> colors{};
            for (const auto m : active) {
                const auto category = point.orbit < part.styles.size() ? part.styles[point.orbit].at(m, point.sample) : 0;
                const auto& palette = *palettes[m];
                colors[m] = channels(colorFor(palette, category));
            }
            const double wx[]{1 - (x - px), x - px}, wy[]{1 - (y - py), y - py};
            for (int dy = 0; dy < 2 && py + dy < p.height; ++dy)
                for (int dx = 0; dx < 2 && px + dx < p.width; ++dx) {
                    const auto weight = static_cast<float>(count * wx[dx] * wy[dy]);
                    const auto bin = std::size_t(py + dy) * p.width + px + dx;
                    if (addDensity) density[bin] += weight;
                    for (const auto m : active) {
                        auto& sum = sums[m][bin];
                        for (std::size_t c = 0; c < sum.size(); ++c) sum[c] += weight * colors[m][c];
                    }
                }
        };
        return part.visit(p, accumulate, cancelled, image->stats);
    };
    // Bring the point coverage and unchanged palettes current before touching old
    // samples that only need recolouring. New parts are visited once in either case.
    const bool progressive = preview && incrementalDensity && incrementalColors && incrementalColors != allColors;
    for (std::size_t i = 0; i < work.size(); ++i) {
        auto& task = work[i];
        if (progressive && !task.density && !(task.colors & incrementalColors)) continue;
        if (!visit(i, task.density, task.colors)) return {};
        task = {false, 0};
    }
    if (progressive) {
        auto frame = std::make_shared<SweepRaster>();
        frame->request = request;
        frame->sourceRevision = image->sourceRevision;
        frame->visible = image->visible;
        frame->complete = false;
        if (!finishPixels(*frame, incrementalColors)) return {};
        preview(std::move(frame));
        for (std::size_t i = 0; i < work.size(); ++i)
            if (!visit(i, work[i].density, work[i].colors)) return {};
    }
    if (!finishPixels(*image, 0x1f)) return {};
    if (fit) image->accumulation = std::move(accumulation);
    return image;
}
// Render the fitted plot in independent column ranges with a two-pixel guard at
// each seam. The workers share no mutable buffers and retain only one plot's area.
constexpr int stripes = 4;
using OverviewTiles = std::array<std::shared_ptr<const SweepRaster>, stripes>;
std::shared_ptr<SweepRaster> renderSweepOverview(const SweepRasterRequest& request,
                                                 const std::function<bool()>& cancelled,
                                                 OverviewTiles& previous,
                                                 const SweepRasterProgress& preview = {}) {
    const auto started = std::chrono::steady_clock::now();
    constexpr int guard = 2;
    const auto& p = request.projection;
    const double scale = (p.view.x1 - p.view.x0) / p.width;
    OverviewTiles ready;
    std::array<std::string, stripes> tileKeys;
    std::array<std::future<std::shared_ptr<SweepRaster>>, stripes> slices;
    using TilePreview = std::promise<std::shared_ptr<const SweepRaster>>;
    std::array<std::future<std::shared_ptr<const SweepRaster>>, stripes> early;
    for (int i = 0; i < stripes; ++i) {
        const int begin = p.width * i / stripes, end = p.width * (i + 1) / stripes;
        const int lo = std::max(0, begin - guard), hi = std::min(p.width, end + guard);
        auto tile = request;
        tile.projection.width = hi - lo;
        tile.projection.view.x0 = p.view.x0 + lo * scale;
        tile.projection.view.x1 = hi == p.width ? p.view.x1 : p.view.x0 + hi * scale;
        // Files published outside these columns cannot change their layer pixels.
        // Keep each stripe across live updates, including unrelated pan raster requests.
        auto data = std::make_shared<SweepLodData>();
        for (const auto& part : request.data->parts) {
            const auto bounds = part.bounds();
            if (p.x(bounds.x1) >= tile.projection.view.x0 && p.x(bounds.x0) <= tile.projection.view.x1)
                data->add(part);
        }
        tile.data = std::move(data);
        // The startup fit is a durable four-tile product, so a new process can
        // refine just the stripes that gained orbits since the previous frame.
        auto identities = fitIdentities(tile);
        std::shared_ptr<const SweepRaster> seed;
        if (previous[i] && sameGeometry(previous[i]->request, tile)) {
            if (previous[i]->sourceRevision == identities.revision) { ready[i] = previous[i]; continue; }
            seed = previous[i];
        }
        // A wider interactive viewport can also contain every point. Its
        // geometry still differs from the canonical fitted viewport.
        if (request.saveOverview && !request.data->overviewKey.empty()) {
            tileKeys[i] = request.data->overviewKey + "|fit-tile-" + std::to_string(i);
        }
        if (!seed && !tileKeys[i].empty() && (!cancelled || !cancelled())) {
            SweepView bounds;
            if (auto disk = readSweepOverview(tileKeys[i], bounds)) {
                const auto& a = disk->request.projection;
                const auto& b = tile.projection;
                if (a.width == b.width && a.height == b.height && a.view.x0 == b.view.x0 && a.view.x1 == b.view.x1
                    && a.view.y0 == b.view.y0 && a.view.y1 == b.view.y1 && a.logarithmic == b.logarithmic
                    && a.accumulation == b.accumulation) {
                    if (disk->sourceRevision == identities.revision) { ready[i] = std::move(disk); continue; }
                    seed = std::move(disk);
                }
            }
        }
        auto published = preview ? std::make_shared<TilePreview>() : nullptr;
        if (published) early[i] = published->get_future();
        slices[i] = std::async(std::launch::async, [tile = std::move(tile), seed = std::move(seed), &cancelled,
                identities = std::move(identities), &key = tileKeys[i], published = std::move(published)]() mutable {
#ifdef _WIN32
            SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#endif
            SweepRasterProgress previewTile;
            if (published) previewTile = [&](auto frame) {
                published->set_value(std::move(frame));
                published.reset();
            };
            try {
                auto image = renderSweepFrames(tile, cancelled, seed.get(), &identities, previewTile);
                if (image) {
                    image->sourceRevision = identities.revision;
                    if (!key.empty()) writeSweepOverview(key, tile.data->bounds, *image);
                    image->request.data.reset();
                }
                if (published) published->set_value(image);
                return image;
            } catch (...) {
                if (published) published->set_exception(std::current_exception());
                throw;
            }
        });
    }

    const auto assemble = [&](const OverviewTiles& tiles, bool complete) -> std::shared_ptr<SweepRaster> {
        if (std::any_of(tiles.begin(), tiles.end(), [](const auto& tile) { return !tile; })
            || (cancelled && cancelled())) return {};
        auto overview = std::make_shared<SweepRaster>();
        overview->request = request;
        overview->sourceRevision = request.data->revision;
        overview->complete = complete;
        const auto size = std::size_t(p.width) * p.height;
        for (std::size_t m = 0; m < overview->layers.size(); ++m) {
            if (std::any_of(tiles.begin(), tiles.end(), [m](const auto& tile) { return tile->pixelsFor(m).empty(); }))
                continue;
            auto& destination = m == request.mode ? overview->pixels : overview->layers[m];
            destination.resize(size);
            for (int i = 0; i < stripes; ++i) {
                const int begin = p.width * i / stripes, end = p.width * (i + 1) / stripes;
                const int trim = std::min(begin, guard);
                const auto& source = tiles[i]->pixelsFor(m);
                for (int y = 0; y < p.height; ++y) {
                    std::copy_n(source.data() + std::size_t(y) * tiles[i]->request.projection.width + trim,
                        end - begin, destination.data() + std::size_t(y) * p.width + begin);
                }
            }
        }
        for (const auto& tile : tiles) {
            overview->stats.nodes += tile->stats.nodes;
            overview->stats.samples += tile->stats.samples;
            overview->stats.aggregates += tile->stats.aggregates;
            overview->stats.bytesRead += tile->stats.bytesRead;
        }
        // The overlap guards can count boundary samples twice. Use the full
        // index count for the fitted viewport.
        overview->visible = request.data->count;
        overview->milliseconds = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - started).count();
        return overview;
    };
    if (preview) {
        auto first = ready;
        for (int i = 0; i < stripes; ++i)
            if (!first[i] && early[i].valid()) first[i] = early[i].get();
        if (std::any_of(first.begin(), first.end(), [](const auto& tile) { return tile && !tile->complete; }))
            if (auto frame = assemble(first, false); frame && !frame->pixels.empty())
                preview(std::move(frame));
    }
    for (int i = 0; i < stripes; ++i)
        if (!ready[i]) ready[i] = slices[i].get();
    auto overview = assemble(ready, true);
    if (!overview) return {};
    previous = std::move(ready);
    return overview;
}
} // namespace

std::shared_ptr<SweepRaster> renderSweepRaster(const SweepRasterRequest& request,
                                              const std::function<bool()>& cancelled) {
    return renderSweepFrames(request, cancelled);
}

std::shared_ptr<SweepRaster> renderFittedSweepRaster(const SweepRasterRequest& request,
    const SweepRasterProgress& preview) {
    OverviewTiles cache;
    auto fitted = request;
    fitted.saveOverview = true;
    return renderSweepOverview(fitted, {}, cache, preview);
}

struct SweepRasterWorker::State {
    mutable std::mutex mutex;
    std::condition_variable changed;
    std::atomic<std::uint64_t> generation{0};
    bool stopping{}, busy{};
    std::optional<SweepRasterRequest> wanted;
    std::chrono::steady_clock::time_point readyAt{};
    std::shared_ptr<const SweepRaster> result;
    std::deque<std::shared_ptr<const SweepRaster>> cache;
    std::size_t bytes{};
    OverviewTiles overviewTiles;
    std::thread thread;
    void run() {
#ifdef _WIN32
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#endif
        std::unique_lock<std::mutex> lock(mutex);
        while (!stopping) {
            changed.wait(lock, [&] { return stopping || busy; });
            if (stopping) break;
            if (std::chrono::steady_clock::now() < readyAt) {
                const auto deadline = readyAt;
                changed.wait_until(lock, deadline);
                continue;
            }
            const auto request = *wanted;
            const auto ticket = generation.load();
            const bool preview = request.data && request.data->count > 5000000 &&
                (!result || result->visible == 0 || !result->complete || !adequatePreview(result->request, request));
            lock.unlock();
            const auto cancelled = [&] { return generation.load() != ticket; };
            std::shared_ptr<SweepRaster> image;
            try {
                const auto& p = request.projection;
                const auto b = request.data->bounds;
                const bool fitted = p.view.x0 <= p.x(b.x0) && p.x(b.x1) <= p.view.x1
                    && p.view.y0 <= b.y0 && b.y1 <= p.view.y1;
                const auto publishFrame = [&](auto frame) {
                    frame->complete = false;
                    frame->request.data.reset();
                    std::lock_guard<std::mutex> guard(mutex);
                    if (!stopping && !cancelled()) result = std::move(frame);
                };
                const auto publishPreview = [&](int numerator) {
                    auto coarse = request;
                    coarse.saveOverview = false;
                    coarse.projection.width = (numerator * p.width + 2) / 3;
                    coarse.projection.height = (numerator * p.height + 2) / 3;
                    if (auto frame = renderSweepFrames(coarse, cancelled)) publishFrame(std::move(frame));
                };
                if (!fitted && preview && p.width >= 256 && p.height >= 192) {
                    publishPreview(1);
                    if (p.width >= 640 && p.height >= 384 && !cancelled())
                        publishPreview(2);
                }
                OverviewTiles temporaryTiles;
                image = fitted && request.data->count > 5000000 && p.width >= 64
                    ? renderSweepOverview(request, cancelled,
                        request.saveOverview ? overviewTiles : temporaryTiles, publishFrame)
                    : renderSweepFrames(request, cancelled);
                if (image && request.saveOverview && image->visible == request.data->count && !cancelled())
                    writeSweepOverview(request.data->overviewKey, request.data->bounds, *image);
            } catch (const std::exception& e) {
                image = std::make_shared<SweepRaster>();
                image->request = request;
                image->error = e.what();
            }
            lock.lock();
            if (generation.load() != ticket || stopping) continue;
            // A publication at the same viewport does not invalidate a useful frame.
            // Finish it, then jump directly to the newest revision. Otherwise a
            // stream of arrivals faster than rendering can starve the display.
            busy = !(*wanted == request);
            if (!image) continue;
            // Finished pixels and palettes do not need to retain the old source trees.
            image->request.data.reset();
            result = image;
            const auto size = image->pixelBytes();
            constexpr std::size_t budget = 32u * 1024u * 1024u;
            while (!cache.empty() && bytes + size > budget) {
                bytes -= cache.front()->pixelBytes(); cache.pop_front();
            }
            if (size <= budget && image->error.empty()) { bytes += size; cache.push_back(std::move(image)); }
        }
    }
};
SweepRasterWorker::SweepRasterWorker() : state_(std::make_unique<State>()) {
    state_->thread = std::thread([state = state_.get()] { state->run(); });
}
SweepRasterWorker::~SweepRasterWorker() {
    { std::lock_guard<std::mutex> lock(state_->mutex); state_->stopping = true; ++state_->generation; }
    state_->changed.notify_one(); state_->thread.join();
}
void SweepRasterWorker::request(SweepRasterRequest request) {
    auto& s = *state_; std::lock_guard<std::mutex> lock(s.mutex);
    if (s.wanted && *s.wanted == request) return;
    if (!s.wanted || !sameGeometry(*s.wanted, request)) {
        ++s.generation;
        // Give a large interactive viewport time to settle before opening exact
        // indexes. The Viewer can already transform the cached fitted frame, even
        // when this worker has never published a viewport of its own.
        s.readyAt = std::chrono::steady_clock::now();
        if (request.data && request.data->count > 5000000 && !request.saveOverview)
            s.readyAt += std::chrono::milliseconds(90);
        else if (s.result && !s.result->pixels.empty()) s.readyAt += std::chrono::milliseconds(35);
    }
    s.wanted = request;
    for (auto i = s.cache.begin(); i != s.cache.end(); ++i) if (request.data
        && (*i)->sourceRevision == request.data->revision && sameAppearance((*i)->request, request)) {
        ++s.generation;
        s.result = *i;
        auto hit = *i;
        s.cache.erase(i);
        s.cache.push_back(std::move(hit));
        s.busy = false;
        return;
    }
    s.busy = true; s.changed.notify_one();
}
void SweepRasterWorker::cancel() {
    auto& s = *state_;
    {
        std::lock_guard<std::mutex> lock(s.mutex);
        if (!s.wanted) return;
        ++s.generation;
        s.wanted.reset();
        s.busy = false;
    }
    s.changed.notify_one();
}
std::shared_ptr<const SweepRaster> SweepRasterWorker::latest() const {
    std::lock_guard<std::mutex> lock(state_->mutex); return state_->result;
}
bool SweepRasterWorker::pending() const {
    std::lock_guard<std::mutex> lock(state_->mutex); return state_->busy;
}
} // namespace dsl
