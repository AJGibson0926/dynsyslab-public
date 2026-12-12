#include "../src/SweepLod.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>

namespace {
void require(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
std::shared_ptr<dsl::SweepLodData> data(const std::shared_ptr<const dsl::SweepLodTree>& tree) {
    auto result = std::make_shared<dsl::SweepLodData>();
    dsl::SweepOrbitStyle style; style.category = {0, 1, 2, 3, 4};
    result->add({tree, {style}}); return result;
}
}
int main() {
    try {
        // Releasing the last tree forces acquire() to reopen the index from disk.
        // A cache hit must not call the archive decoder.
        const auto diskKey = "test-reopen-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
        {
            auto first = dsl::SweepLodTree::acquire(diskKey, [] {
                return std::vector<dsl::SweepPoint>{{0.125, 0.75, 0, 0}, {0.875, 0.25, 0, 1}};
            }, true);
            require(first && first->count() == 2, "persistent index initial creation");
        }
        auto reopened = dsl::SweepLodTree::acquire(diskKey, []() -> std::vector<dsl::SweepPoint> {
            throw std::runtime_error("persistent index reopened archive");
        }, true);
        dsl::SweepLodStats reopenStats;
        std::uint64_t found = 0;
        reopened->visit({{0, 1, 0, 1}, 64, 64, false, 0},
            [&](const dsl::SweepPoint&, std::uint64_t count) { found += count; }, {}, reopenStats);
        require(found == 2, "persistent header offset preserves the sample blocks");

        using namespace dsl;
        int decodes = 0;
        auto deferred = SweepLodTree::defer(diskKey + "-deferred", 2, {0, 1, 0, 1}, [&] {
            ++decodes;
            return std::vector<SweepPoint>{{0.125, 0.75, 0, 0}, {0.875, 0.25, 0, 1}};
        });
        auto deferredRequest = SweepRasterRequest{data(deferred), {{2, 3, 2, 3}, 64, 64, false, 0}, {0x257de0}, 0};
        require(renderSweepRaster(deferredRequest)->visible == 0 && decodes == 0,
            "startup metadata and offscreen viewports do not decode the deferred chunk");
        deferredRequest.projection.view = {0, 1, 0, 1};
        require(renderSweepRaster(deferredRequest)->visible == 2 && decodes == 1,
            "the visible viewport lazily acquires the exact index");
        require(renderSweepRaster(deferredRequest)->visible == 2 && decodes == 1,
            "subsequent views retain the acquired index");

        constexpr double period = 6.283185307179586;
        auto wrapped = SweepLodTree::acquire("signed-angle-seam", [] {
            return std::vector<SweepPoint>{{0.4, 3.0, 0, 0}, {0.6, -3.0, 0, 1},
                {0.6, -2.0, 0, 2}, {0.6, 2.0, 0, 3}};
        });
        auto wrappedRequest = SweepRasterRequest{data(wrapped), {{0, 1, 2.75, 3.55}, 64, 64, false, 0}, {0x257de0}, 0};
        wrappedRequest.projection.valuePeriod = period;
        require(renderSweepRaster(wrappedRequest)->visible == 2, "the raster finds samples from both sides of the seam");
        wrappedRequest.projection.view.y1 = wrappedRequest.projection.view.y0 + period;
        require(renderSweepRaster(wrappedRequest)->visible == 4, "a rolled full period includes every sample once");

        auto tree = SweepLodTree::acquire("small-precision", [] {
            return std::vector<SweepPoint>{{1.082840270601, -1, 0, 0}, {1.082840270602, 1, 0, 1},
                {1.082840270601, -1, 0, 2}, {2, 100, 0, 3}, {NAN, 0, 0, 4}};
        });
        require(tree->count() == 4, "nonfinite samples excluded, duplicate samples retained");
        auto reused = SweepLodTree::acquire("small-precision", []() -> std::vector<SweepPoint> {
            throw std::runtime_error("immutable chunk was decoded again");
        });
        require(reused == tree, "live refresh reuses the immutable spatial index");
        SweepRasterRequest request{data(tree), {{1.0828402706005, 1.0828402706025, -2, 2}, 200, 100}, {0x257de0}, 0};
        auto image = renderSweepRaster(request);
        require(image->visible == 3, "viewport excludes off-screen outlier and counts duplicate samples");
        std::size_t left = 0, right = 0;
        for (int y = 0; y < 100; ++y) for (int x = 0; x < 200; ++x)
            if (image->pixels[y * 200 + x]) (x < 100 ? left : right)++;
        require(left && right, "deep zoom retains double precision and separates nearby branches");
        request.projection.view = {9, 10, 9, 10};
        image = renderSweepRaster(request);
        require(image->visible == 0 && image->stats.nodes == 0 && image->stats.bytesRead == 0, "offscreen chunks incur no data reads");

        // Dense branches plus one narrow outlier: overview must retain it, and zoom reveals the
        // original samples rather than a permanently thinned reservoir.
        constexpr std::size_t n = 2u * 1024u * 1024u;
        auto dense = SweepLodTree::acquire("dense", [n] {
            std::vector<SweepPoint> p; p.reserve(n + 1);
            for (std::size_t i = 0; i < n; ++i) p.push_back({double(i % 2048) / 2048, double((i / 2048) % 1024) / 1024, 0, std::uint32_t(i)});
            p.push_back({0.501, 3, 0, 0}); return p;
        });
        request = {data(dense), {{-0.01, 1.01, -0.01, 3.01}, 256, 256}, {0x257de0}, 0};
        image = renderSweepRaster(request);
        require(image->visible == n + 1, "overview accounts for every original sample");
        require(std::none_of(image->pixels.begin(), image->pixels.end(), [](auto pixel) { return (pixel >> 24) > 169; }),
                "the final raster caps display opacity without dropping samples");
        std::cout << "overview work: " << image->stats.samples << " leaves, " << image->stats.aggregates << " aggregates, " << image->milliseconds << " ms\n";
        require(image->stats.aggregates > 0 && image->stats.samples < n / 2, "overview selects a coarser level instead of scanning all samples");
        bool spike = false;
        for (int y = 0; y < 5; ++y) for (int x = 0; x < 256; ++x) spike |= image->pixels[y * 256 + x] != 0;
        require(spike, "isolated thin branch remains visible in overview");
        std::cout << "overview: " << n + 1 << " samples, " << image->stats.samples << " leaf visits, "
            << image->stats.nodes << " nodes, " << image->milliseconds << " ms\n";
        request.projection.view = {0.5, 0.502, 0.5, 0.502};
        image = renderSweepRaster(request);
        std::size_t expected = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double x = double(i % 2048) / 2048, y = double((i / 2048) % 1024) / 1024;
            expected += x >= 0.5 && x <= 0.502 && y >= 0.5 && y <= 0.502;
        }
        require(image->visible == expected, "deep viewport count matches original samples exactly");
        require(image->stats.samples < 1000, "deep zoom reads only nearby leaves");
        std::cout << "detail: " << image->visible << " samples, " << image->stats.samples << " leaf visits, " << image->milliseconds << " ms\n";
        require(SweepLodTree::residentBytes() <= SweepLodTree::cacheBudget, "resident disk pages obey memory budget");
        auto narrow = SweepLodTree::acquire("different-axis-units", [] {
            std::vector<SweepPoint> points;
            for (std::uint32_t i = 0; i < 131072; ++i)
                points.push_back({1 + 1e-9 * double(i % 512) / 512, double(i / 512) / 256, 0, i});
            return points;
        });
        const auto narrowImage = renderSweepRaster({data(narrow), {{1, 1.000000001, 0, 1}, 32, 32}, {0x257de0}, 0});
        require(narrowImage->visible == 131072 && narrowImage->stats.samples < 131072 / 8,
            "spatial hierarchy normalizes different parameter/state units");
        require(!renderSweepRaster(request, [] { return true; }), "cancelled requests produce no stale image");
        auto extra = SweepLodTree::acquire("new-chunk", [] { return std::vector<SweepPoint>{{0.501, 0.501, 0, 0}}; });
        auto grown = data(dense); grown->add({extra, {SweepOrbitStyle{}}});
        require(grown->revision != request.data->revision, "new published chunks invalidate rasters");
        require(grown->parts[0].tree == dense, "new publication shares old index blocks");
        request.data = grown;
        image = renderSweepRaster(request);
        require(image->visible == expected + 1, "live publication appears without losing earlier points");
        request.projection.logarithmic = true; request.projection.accumulation = 0.6;
        request.projection.view = {-7, 7, -1, 4};
        image = renderSweepRaster(request);
        require(image->visible == n + 2, "logarithmic viewport queries preserve all points");
        SweepRasterWorker worker;
        worker.request(request);
        request.projection.view = {5, 6, 10, 11}; // replace a slow full-data query immediately
        worker.request(request);
        for (int i = 0; i < 10000 && worker.pending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        const auto latest = worker.latest();
        require(!worker.pending() && latest && latest->sourceRevision == request.data->revision
            && latest->request.projection.view.x0 == request.projection.view.x0
            && latest->request.projection.view.y0 == request.projection.view.y0,
            "latest viewport wins");
        require(!latest->request.data, "cached pixels do not pin old sweep index files");
        require(worker.latest()->visible == 0, "obsolete render never replaces latest result");
        worker.request(request);
        require(!worker.pending(), "identical view reuses its raster");

        const auto partWithSamples = [](double x, std::uint64_t count, unsigned signature,
                                        std::uint16_t category, unsigned& visits) {
            auto samples = std::make_shared<SweepLodData::Part::Samples>();
            samples->bounds = {x, x, 0.5, 0.5};
            samples->count = count;
            samples->visit = [x, count, &visits](const auto&, const auto& emit, const auto&) {
                ++visits;
                emit({x, 0.5, 0, 0}, count);
                return true;
            };
            SweepLodData::Part part;
            part.samples = std::move(samples);
            part.signature = signature;
            part.styles.resize(1);
            part.styles.front().category[0] = category;
            return part;
        };
        auto fitted = std::make_shared<SweepLodData>();
        fitted->overviewKey = diskKey;
        unsigned initialVisits = 0, extraVisits = 0;
        fitted->add(partWithSamples(0.13, 6000000, 17, 1, initialVisits));
        SweepRasterRequest fitRequest{fitted, {{0, 1, 0, 1}, 192, 96}, {0xb8b8b8, 0x257de0}, 0};
        fitRequest.saveOverview = true;
        const auto initial = renderFittedSweepRaster(fitRequest);
        require(initial && initialVisits == 1, "first fitted overview visits its archive part once");
        SweepRasterWorker fitWorker;
        const auto settleFit = [&] {
            fitWorker.request(fitRequest);
            for (int i = 0; i < 5000 && fitWorker.pending(); ++i)
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            const auto result = fitWorker.latest();
            require(!fitWorker.pending() && result && result->error.empty(), "fitted render completes");
            return result;
        };
        const auto warm = settleFit();
        require(warm->pixels == initial->pixels && initialVisits == 1,
            "background fit reopens durable stripes without traversing old samples");
        auto fittedLive = std::make_shared<SweepLodData>();
        fittedLive->overviewKey = diskKey;
        auto existing = fitted->parts.front();
        existing.styles.front().category[0] = 2;  // new entries renumbered the original blue category
        fittedLive->add(existing);
        fittedLive->add(partWithSamples(0.17, 8192, 23, 1, extraVisits));
        fitRequest.data = fittedLive;
        fitRequest.colors = {0xb8b8b8, 0xf47230, 0x257de0};
        const auto enlarged = settleFit();
        require(enlarged->visible == 6008192 && enlarged->pixels != warm->pixels
            && initialVisits == 1 && extraVisits == 1,
            "a fitted publication and palette renumbering visit only the new samples");
        fitRequest.colors.back() = 0xdc3740;
        const auto recolored = settleFit();
        require(recolored->visible == enlarged->visible && recolored->pixels != enlarged->pixels
            && initialVisits == 2, "a genuine colour change invalidates the affected tile");

        unsigned oldVisits = 0, newVisits = 0;
        auto mixed = std::make_shared<SweepLodData>();
        mixed->overviewKey = diskKey + "-modes";
        auto oldPart = partWithSamples(0.13, 6000000, 33, 1, oldVisits);
        oldPart.styles.front().category[4] = 1;
        mixed->add(oldPart);
        fitRequest.data = mixed;
        fitRequest.palettes[4] = {0xb8b8b8, 0x9d50bf};
        const auto before = renderFittedSweepRaster(fitRequest);
        require(before && oldVisits == 1 && !before->layers[4].empty(), "fit stores each layer's contributions");
        auto appended = std::make_shared<SweepLodData>(*mixed);
        auto newPart = partWithSamples(0.17, 8192, 35, 1, newVisits);
        newPart.styles.front().category[4] = 1;
        appended->add(std::move(newPart));
        fitRequest.data = appended;
        fitRequest.palettes[4][1] = 0x98560a;
        std::shared_ptr<SweepRaster> firstCoverage;
        const auto revised = renderFittedSweepRaster(fitRequest, [&](auto early) { firstCoverage = std::move(early); });
        require(revised && firstCoverage && !firstCoverage->complete && firstCoverage->visible == 6008192
            && firstCoverage->pixels == revised->pixels && firstCoverage->pixels != before->pixels
            && firstCoverage->layers[4].empty() && revised->layers[4] != before->layers[4],
            "new coverage and the unchanged palette publish before the recoloured layer");
        require(oldVisits == 2 && newVisits == 1, "new samples are visited once across both fit passes");
        auto transient = fitRequest;
        transient.saveOverview = false;
        transient.projection.view.x0 = -0.25;  // zoomed out, but still contains every sample
        transient.projection.width = 224;
        SweepRasterWorker temporaryRender;
        temporaryRender.request(transient);
        for (int i = 0; i < 5000 && temporaryRender.pending(); ++i)
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        require(!temporaryRender.pending() && temporaryRender.latest()
            && temporaryRender.latest()->request.projection.width == 224,
            "temporary all-data viewport finishes at its own geometry");
        const auto visitsAfterTransient = oldVisits + newVisits;
        const auto reopenedFit = renderFittedSweepRaster(fitRequest);
        require(reopenedFit && reopenedFit->pixels == revised->pixels
            && oldVisits + newVisits == visitsAfterTransient,
            "temporary zoomed-out viewport leaves the durable fitted stripes intact");
        std::cout << "sweep LOD tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
