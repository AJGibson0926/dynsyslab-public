// The sweep plot's sample store, refiner and worker: every sample counted once at any zoom, frames that only gain
// samples, chunks read when a view needs them, and the newest view winning.
#include "../src/SweepLod.hpp"
#include "../src/SweepRefiner.hpp"
#include "../src/SweepOverviewCache.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <thread>

namespace {
using namespace dsl;
void require(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
std::shared_ptr<SweepLodData> data(const std::shared_ptr<const SweepSamples>& samples) {
    auto result = std::make_shared<SweepLodData>();
    SweepOrbitStyle style; style.category = {0, 1, 2, 3, 4};
    result->add({samples, {style}});
    return result;
}
SweepSamples::Source twoPoints(std::string identity, bool persistent, SweepSamples::Load load) {
    return {std::move(identity), {{0.125, 0, 1, 0, 0}, {0.875, 1, 1, 0, 1}}, 2.0, std::move(load), persistent};
}
void settle(const SweepRasterWorker& worker) {
    for (int i = 0; i < 20000 && worker.pending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    require(!worker.pending(), "the worker settles");
}
double difference(const SweepRaster& a, const SweepRaster& b, std::size_t skippedRows = 0) {   // without that many rows at the top and the bottom
    double sum = 0;
    const std::size_t skip = skippedRows * std::size_t(b.request.projection.width), end = a.pixels.size() - skip;
    for (std::size_t i = skip; i < end; ++i) for (int s = 0; s < 32; s += 8)
        sum += std::abs(int((a.pixels[i] >> s) & 255) - int((b.pixels[i] >> s) & 255));
    return sum / (4.0 * double(end - skip));
}
}

int main() {
    try {
        const auto key = "test-reopen-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count());
        const SweepRasterRequest everything{nullptr, {{0, 1, -1, 1}, 64, 64}, {0x257de0}, 0};
        const auto render = [](SweepRasterRequest request, std::shared_ptr<const SweepLodData> from) {
            request.data = std::move(from);
            return renderSweepRaster(request);
        };

        // Persistent columns survive the object: reopening must not read the archive again.
        {
            const auto first = SweepSamples::open(twoPoints(key, true, [] { return std::vector<double>{0.75, -0.25}; }));
            require(render(everything, data(first))->visible == 2, "columns converted on first use");
        }
        const auto reopened = SweepSamples::open(twoPoints(key, true, []() -> std::vector<double> {
            throw std::runtime_error("cached columns reopened the archive"); }));
        require(render(everything, data(reopened))->visible == 2, "cached columns are complete");
        require(std::abs(reopened->resident()->value(0) - 0.75) < 1e-13, "columns resolve 48 bits of the range");

        int decodes = 0;
        const auto deferred = data(SweepSamples::open(twoPoints(key + "-deferred", false,
            [&] { ++decodes; return std::vector<double>{0.75, -0.25}; })));
        auto request = everything;
        request.projection.view = {2, 3, -1, 1};
        require(render(request, deferred)->visible == 0 && decodes == 0, "a view beside a chunk does not read it");
        require(render(everything, deferred)->visible == 2 && render(everything, deferred)->visible == 2 && decodes == 1,
            "a chunk is read once, when first drawn");

        // An unreadable chunk is reported and the others are drawn.
        auto damaged = data(SweepSamples::open(twoPoints(key + "-damaged", false,
            []() -> std::vector<double> { throw std::runtime_error("damaged chunk"); })));
        damaged->add({reopened, {SweepOrbitStyle{}}});
        const auto partial = render(everything, damaged);
        require(partial->visible == 2 && partial->complete && partial->error == "damaged chunk", "a damaged chunk is named, not fatal");

        // Angles: the seam is the overflow of the fixed-point codes; unwrapped storage gives the same counts.
        constexpr double period = 6.283185307179586;
        for (const double stored : {period, 0.0}) {
            const auto seam = data(SweepSamples::fromPoints({{0.4, 3.0, 0, 0}, {0.6, -3.0, 0, 1}, {0.6, -2.0, 0, 2}, {0.6, 2.0, 0, 3}}, stored));
            auto across = everything;
            across.projection.view = {0, 1, 2.75, 3.55};
            across.projection.valuePeriod = period;
            require(render(across, seam)->visible == 2, "a view across the seam finds samples from both sides");
            across.projection.view.y1 = across.projection.view.y0 + period;
            require(render(across, seam)->visible == 4, "a rolled full period includes every sample once");
        }

        const auto precise = data(SweepSamples::fromPoints({{1.082840270601, -1, 0, 0}, {1.082840270602, 1, 0, 1},
            {1.082840270601, -1, 0, 2}, {2, 100, 0, 3}, {NAN, 0, 0, 4}}));
        require(precise->count == 4, "nonfinite samples excluded, duplicate samples retained");
        request = {nullptr, {{1.0828402706005, 1.0828402706025, -2, 2}, 200, 100}, {0x257de0}, 0};
        const auto deep = render(request, precise);
        require(deep->visible == 3, "viewport excludes off-screen outlier and counts duplicate samples");
        std::size_t left = 0, right = 0;
        for (int y = 0; y < 100; ++y) for (int x = 0; x < 200; ++x) if (deep->pixels[y * 200 + x]) (x < 100 ? left : right)++;
        require(left && right, "deep zoom retains double precision and separates nearby branches");

        // Zooms past the 32-bit plane read the low plane: 1e-11 of the range is still several pixels.
        const auto fine = data(SweepSamples::fromPoints({{0.5, -3, 0, 0}, {0.5, 0.1, 0, 1}, {0.5, 0.1 + 4e-11, 0, 2}, {0.5, 3, 0, 3}}));
        const auto closeUp = render({nullptr, {{0, 1, 0.1 - 2e-11, 0.1 + 6e-11}, 1, 80}, {0x257de0}, 0}, fine);
        std::vector<int> rows;
        for (int y = 0; y < 80; ++y) if (closeUp->pixels[y]) rows.push_back(y);
        require(closeUp->visible == 2 && rows.size() >= 2 && std::abs(rows.back() - rows.front() - 40) <= 2, "the low plane resolves 1e-11 of the range");

        // Dense data with one outlier: exact counts at any view, capped opacity, nothing dropped.
        constexpr std::size_t orbits = 2048, each = 1024;
        std::vector<SweepPoint> points;
        points.reserve(orbits * each + 1);
        for (std::uint32_t o = 0; o < orbits; ++o) for (std::uint32_t i = 0; i < each; ++i)
            points.push_back({double(o) / orbits, double((i * 389) % each) / each, 0, o * std::uint32_t(each) + i});
        points.push_back({0.501, 3, 0, 0});
        const auto dense = data(SweepSamples::fromPoints(points));
        request = {nullptr, {{-0.01, 1.01, -0.01, 3.01}, 256, 256}, {0x257de0}, 0};
        auto image = render(request, dense);
        require(image->visible == orbits * each + 1 && image->stats.samples == orbits * each + 1, "a settled raster reads every sample exactly once");
        require(std::none_of(image->pixels.begin(), image->pixels.end(), [](auto pixel) { return (pixel >> 24) > 169; }),
            "display opacity is capped");
        bool spike = false;
        for (int y = 0; y < 5; ++y) for (int x = 0; x < 256; ++x) spike |= image->pixels[y * 256 + x] != 0;
        require(spike, "an isolated sample remains visible in the overview");
        std::cout << "overview: " << image->visible << " samples, " << image->milliseconds << " ms\n";
        request.projection.view = {0.5, 0.502, 0.5, 0.502};
        image = render(request, dense);
        std::size_t expected = 0;
        for (const auto& p : points) expected += p.x >= 0.5 && p.x <= 0.502 && p.y >= 0.5 && p.y <= 0.502;
        require(image->visible == expected && image->stats.orbits <= 6, "a narrow view reads only its own orbits");

        // Frames improve: each is closer to the settled one than noise of the first, and the estimate is unbiased.
        std::mt19937 random(7);
        std::vector<SweepPoint> noise;
        for (std::uint32_t o = 0; o < 6000; ++o) {
            const double x = o / 6000.0;
            for (std::uint32_t i = 0; i < 512; ++i) {
                const double u = std::uniform_real_distribution<>(0, 1)(random);
                noise.push_back({x, u * u * (0.3 + 0.7 * x), 0, o * 512 + i});
            }
        }
        const auto chaotic = data(SweepSamples::fromPoints(noise));
        request = {chaotic, {{0, 1, 0, 1}, 120, 90}, {0x257de0}, 0};
        const auto exact = renderSweepRaster(request);
        SweepRefiner refiner(true);
        refiner.begin(request);
        std::vector<double> errors;
        SweepRaster frame;
        bool done = false;
        while (!done) {
            done = refiner.refine(SweepRefiner::Clock::now());   // the least work possible per frame
            refiner.compose(frame);
            errors.push_back(difference(frame, *exact));
        }
        require(errors.size() >= 6 && errors.back() == 0 && frame.visible == exact->visible, "refinement ends in the exact raster");
        require(errors[errors.size() / 2] < 0.7 * errors.front(), "intermediate frames approach the exact raster");
        // A pan keeps the picture: its first frame is already close, and what it shows settles to the exact raster.
        auto moved = request;
        moved.projection.view = {0.1, 1.1, 0, 1};
        const auto movedExact = renderSweepRaster(moved);
        refiner.begin(moved);
        refiner.refine(SweepRefiner::Clock::now());
        refiner.compose(frame);
        require(difference(frame, *movedExact) < 0.35 * errors.front(), "a pan starts from the picture already drawn");
        while (!refiner.refine(SweepRefiner::Clock::now() + std::chrono::milliseconds(50))) {}
        refiner.compose(frame);
        require(difference(frame, *movedExact) == 0, "nothing of the earlier picture is left once settled");
        // A pan by whole pixels moves the settled columns: one short step finishes what came in, and the result is exact.
        const auto finish = [&](SweepRefiner& r) { while (!r.refine(SweepRefiner::Clock::now() + std::chrono::milliseconds(50))) {} r.compose(frame); };
        moved.projection.view = {0.2, 1.2, 0, 1};
        refiner.begin(moved);
        refiner.compose(frame);
        require(difference(frame, *renderSweepRaster(moved)) < 1e-6 + 0.02 * errors.front(), "a horizontal pan keeps every drawn column");
        finish(refiner);
        require(difference(frame, *renderSweepRaster(moved)) == 0, "and ends in the exact raster");
        // The margin beside the view is drawn but not counted.
        auto inner = request;
        inner.projection.view = {0.00003, 1.00003, 0.1, 0.6};
        auto wide = inner;
        wide.projection.view = {0.00003 - 10.0 / 120, 1.00003 + 10.0 / 120, 0.1 - 0.05, 0.6 + 0.05};
        wide.projection.width = 140; wide.projection.height = 108; wide.marginX = 10; wide.marginY = 9;
        require(renderSweepRaster(wide)->visible == renderSweepRaster(inner)->visible, "the margin is not counted as in view");
        // After a zoom, a small vertical pan starts from the sharp picture, not from the enlarged home view that covers all of it.
        SweepRefiner homed(true);
        homed.begin(request); finish(homed); homed.keepAsHome();
        auto zoomed = request;
        zoomed.projection.view = {0.4, 0.5, 0.1, 0.2};
        homed.begin(zoomed); finish(homed);
        zoomed.projection.view = {0.4, 0.5, 0.1 + 0.1 * 3 / 90, 0.2 + 0.1 * 3 / 90};
        const auto zoomedExact = renderSweepRaster(zoomed);
        homed.begin(zoomed); homed.compose(frame);
        const double sharp = difference(frame, *zoomedExact, 3);       // the three rows that came in are not drawn yet
        SweepRefiner coarse(true);
        coarse.begin(request); finish(coarse); coarse.keepAsHome();
        coarse.begin(zoomed); coarse.compose(frame);
        const double enlarged = difference(frame, *zoomedExact, 3);
        require(sharp < 0.5 * enlarged, ("a vertical pan keeps the sharp picture: " + std::to_string(sharp) + " against " + std::to_string(enlarged)).c_str());

        // Per-sample colours: an address mode gives each band of an orbit its own category.
        SweepOrbitStyle address;
        address.addressBase = 1; address.bands = 2;
        auto banded = std::make_shared<SweepLodData>();
        banded->add({SweepSamples::fromPoints({{0.5, 0.2, 0, 0}, {0.5, 0.8, 0, 1}, {0.5, 0.2, 0, 2}, {0.5, 0.8, 0, 3}}), {address}});
        image = renderSweepRaster({banded, {{0, 1, 0, 1}, 1, 10}, {0xb8b8b8, 0xff0000, 0x0000ff}, 1});
        require(image->visible == 4 && (image->pixels[7] & 255) == 0 && (image->pixels[1] & 0xff0000) == 0
            && (image->pixels[7] >> 16 & 255) && (image->pixels[1] & 255), "samples take the colour of their band");

        require(!renderSweepRaster(request, [] { return true; }), "cancelled requests produce no stale image");
        auto grown = std::make_shared<SweepLodData>(*dense);
        grown->add({SweepSamples::fromPoints({{0.501, 0.501, 0, 0}}), {SweepOrbitStyle{}}});
        require(grown->revision != dense->revision && grown->parts[0].samples == dense->parts[0].samples
            && grown->orbits()->size() == dense->orbits()->size() + 1, "a publication extends the figure and keeps its columns");
        request = {grown, {{0.5, 0.502, 0.5, 0.502}, 256, 256}, {0x257de0}, 0};
        require(renderSweepRaster(request)->visible == expected + 1, "live publication appears without losing earlier points");
        request.projection.axis.add(0.6);
        request.projection.view = {-7, 7, -1, 4};
        require(renderSweepRaster(request)->visible == orbits * each + 2, "logarithmic views preserve all points");
        const auto columns = data(SweepSamples::fromPoints({{1.082825, 0.2, 0, 0}, {1.08284, -0.24, 0, 1}, {1.08285, -1.2, 0, 2}}));
        SweepRasterRequest centred{columns, {{-1, 2.1, -2, 2}, 256, 96}, {0x257de0}, 0};
        centred.projection.axis.add(1.0828402706);
        require(renderSweepRaster(centred)->visible == 2 && centred.projection.x(1.08284) < 0 && centred.projection.x(1.08285) > 0,
            "a logarithmic view keeps the nearest columns on either side of its centre");
        const auto exported = sweepDisplayPoints(*grown, {{0, 1, 0, 1}, 320, 240}, 0);
        require(exported.size() > 1000 && exported.size() <= 320 * 240, "exports take one sample per occupied pixel");

        SweepRasterWorker worker;
        worker.request(request);
        request.projection.view = {5, 6, 10, 11};   // replaces the full-data view at once
        worker.request(request);
        settle(worker);
        const auto latest = worker.latest();
        require(latest && latest->complete && latest->sourceRevision == grown->revision
            && latest->request.projection == request.projection && latest->visible == 0, "latest viewport wins");
        require(!latest->request.data, "published pictures do not pin the samples");
        worker.request(request);
        require(!worker.pending(), "identical view reuses its raster");
        worker.cancel(true);
        require(!worker.pending() && !worker.latest() && !worker.overview(), "switching sheets clears the old picture at once");
        worker.request(request);
        settle(worker);
        require(worker.latest() && worker.latest()->pixels == latest->pixels, "returning to a sheet draws the same picture");

        // The home view leaves an overview with every mode's colours.
        SweepRasterRequest home{grown, {{0, 1, 0, 1}, 300, 200}, {0x257de0}, 0};
        home.palettes[0] = {0x257de0};
        home.palettes[2] = {0xb8b8b8, 0xb8b8b8, 0xf47230};
        home.saveOverview = true;
        worker.request(home);
        settle(worker);
        for (int i = 0; i < 20000 && (!worker.overview() || worker.overview()->layers[2].empty()); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        const auto overview = worker.overview();
        require(overview && overview->request.projection.width == kSweepOverviewWidth && overview->sourceRevision == grown->revision
            && overview->layers[2].size() == overview->pixels.size() && overview->layers[2] != overview->pixels && overview->layers[1].empty(),
            "idle time completes the overview's other modes");
        {   // Stored with every mode, an overview reads back for the first frame, whichever mode is chosen there.
            const auto local = std::filesystem::temp_directory_path() / "dynsyslab_sweep_lod_overviews";
            std::filesystem::remove_all(local);
            std::filesystem::create_directories(local);
#ifdef _WIN32
            _putenv_s("LOCALAPPDATA", local.string().c_str());
#endif
            SweepRaster all;
            all.request.projection = {{0, 1, 0, 1}, 4, 3};
            all.visible = 5;
            all.pixels.assign(12, 0xff000000u);
            for (std::size_t m = 1; m < kSweepModeCount; ++m) all.layers[m].assign(12, 0xff000000u + unsigned(m));
            writeSweepOverview("overview-test", {0, 1, 0, 1}, all);
            for (const bool first : {true, false}) {
                SweepView box;
                const auto read = readSweepOverview("overview-test", box, first);
                require(read && read->pixels == all.pixels, "an overview with every colour mode reads back");
                for (std::size_t m = 1; m < kSweepModeCount; ++m) require(read->layers[m] == all.layers[m], "every mode of the overview reads back");
            }
            std::filesystem::remove_all(local);
        }
        std::cout << "sweep display tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
