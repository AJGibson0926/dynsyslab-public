#include "../src/DocumentPayload.hpp"
#include "../src/PlotExportData.hpp"
#include "../src/SweepActivity.hpp"
#include "../src/SweepPlot.hpp"
#include "../src/SweepPayload.hpp"
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <thread>

namespace {
namespace fs = std::filesystem;
namespace json = dynsyslab::core::json;
void require(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
void chunk(const fs::path& folder, std::size_t first) {
    dynsyslab::core::SweepChunkRecord r;
    r.sweepId = "streaming-test"; r.firstPoint = first; r.pointCount = 60; r.axisCount = r.dimension = 1;
    for (std::size_t orbit = 0; orbit < 60; ++orbit) {
        r.orbitPoints.push_back(double(first + orbit)); r.orbitStarts.push_back(0);
        r.orbitCoordinates.push_back(1 + double(first + orbit) / 120);
        r.initialStates.push_back(0); r.finalStates.push_back(0); r.sampleCounts.push_back(1024);
        for (std::size_t sample = 0; sample < 1024; ++sample) {
            const double y = std::sin(double(sample + orbit));
            r.sampleOrbits.push_back(double(orbit)); r.sampleTimes.push_back(double(sample));
            r.sampleStates.push_back(y); r.values.push_back(y);
        }
    }
    r.metadata = json::parse(R"({"sweep":{"value_component":0,"wrap_period":0}})");
    dynsyslab::core::writeSweepChunk(folder / "chunks" / dynsyslab::core::sweepChunkFileName(first, first + 59), r);
}

void probeLiveComposite(const fs::path& path, const std::string& view, bool startupOnly) {
    using Clock = std::chrono::steady_clock;
    const auto elapsed = [](auto start) {
        return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    };
    const auto initialLoad = Clock::now();
    const auto status = json::load(path.wstring());
    const auto statusOnly = dsl::buildSweepPayload(status, path.u8string(), view, true);
    const auto& cached = statusOnly.figures.at(0).sweepData;
    dsl::SweepPlot plot;
    constexpr int width = 1440, height = 900;
    std::vector<std::uint32_t> pixels(std::size_t(width) * height);
    Gdiplus::Bitmap bitmap(width, height, width * 4, PixelFormat32bppARGB, reinterpret_cast<BYTE*>(pixels.data()));
    Gdiplus::Graphics graphics(&bitmap);
    const auto paint = [&] {
        plot.paint(graphics, pixels.data(), width, {0, 0, float(width), float(height)}, true);
        graphics.Flush();
    };
    if (cached && cached->startupOverview) {
        plot.load(statusOnly.figures.at(0), path.u8string());
        paint();
        require(plot.pointsInView() == cached->count && !plot.detailPending(),
            "a new Viewer paints the archived composite before opening any exact index");
        const auto colored = std::count_if(pixels.begin() + 180 * width, pixels.begin() + 750 * width, [](auto pixel) {
            const auto red = (pixel >> 16) & 255, green = (pixel >> 8) & 255, blue = pixel & 255;
            return std::max({red, green, blue}) - std::min({red, green, blue}) > 20;
        });
        require(colored > 250, "the cached frame paints sample colors in the plot area");
        const auto firstPaint = elapsed(initialLoad);
        std::cout << "Persistent whole-composite first frame: " << firstPaint
                  << " ms from start of load, " << cached->count << " samples" << std::endl;
        if (startupOnly) {
            const auto& firstFigure = statusOnly.figures.at(0);
            const auto* capture = std::getenv("DYNSYSLAB_SWEEP_3D_CAPTURE");
            const auto saveCapture = [&](const char* suffix) {
                if (!capture) return;
                auto path = fs::u8path(capture);
                if (*suffix) path.replace_filename(path.stem().u8string() + suffix + path.extension().u8string());
                std::ofstream image(path, std::ios::binary);
                image << "P6\n" << width << ' ' << height << "\n255\n";
                for (const auto pixel : pixels) {
                    const char rgb[]{char(pixel >> 16), char(pixel >> 8), char(pixel)};
                    image.write(rgb, sizeof(rgb));
                }
                require(image.good(), "save the optional startup capture");
            };
            if (capture) {
                dsl::Figure activity;
                dsl::addSweepActivity(activity, status, fs::u8path(status.at("archive_root").string()), true);
                plot.updateActivity(std::move(activity));
                paint();
                saveCapture("-flat");
            }
            if (firstFigure.sweepVolumeSource && firstFigure.sweepWrapPeriod > 0.0) {
                const auto toggle = [&](const std::wstring& prefix) {
                    for (const auto& [rect, tip] : plot.toolbarTooltips())
                        if (tip.rfind(prefix, 0) == 0)
                            return plot.pointerDown({(rect.left + rect.right) / 2, (rect.top + rect.bottom) / 2}, false);
                    return false;
                };
                const auto spatialColors = [&] {
                    return std::count_if(pixels.begin() + 225 * width, pixels.begin() + 725 * width, [](auto pixel) {
                        const auto r = (pixel >> 16) & 255, g = (pixel >> 8) & 255, b = pixel & 255;
                        return std::max({r, g, b}) - std::min({r, g, b}) > 20;
                    });
                };
                auto start = Clock::now();
                require(toggle(L"Domain"), "circular domain control is visible");
                paint();
                require(plot.circleDomain() && !plot.detailPending() && spatialColors() > 250,
                    "circular plot immediately displays the shared composite without fetching a second copy");
                std::cout << "Cached circle switch and first paint: " << elapsed(start) << " ms" << std::endl;
                saveCapture("-circle");
                require(toggle(L"Domain"), "Cartesian domain control remains visible");
                paint();
                start = Clock::now();
                require(toggle(L"2D / 3D"), "3D control stays visible");
                paint();
                require(plot.volumeShown() && spatialColors() > 250,
                    "3D draws its shared anchor sheet while new parameter slices load");
                std::cout << "Cached 3D anchor switch and first paint: " << elapsed(start) << " ms" << std::endl;
                if (capture) {
                    const auto deadline = Clock::now() + std::chrono::seconds(12);
                    while (plot.detailPending() && Clock::now() < deadline) {
                        if (plot.detailChanged()) paint();
                        std::this_thread::sleep_for(std::chrono::milliseconds(16));
                    }
                    paint();
                    saveCapture("");
                }
            }
            require(firstPaint < 2000, "cached full composite startup exceeds two seconds");
            return;
        }
    }
    require(!startupOnly, "no startup cache for the scoped composite");
    auto current = dsl::buildSweepPayload(status, path.u8string(), view, false, [&](dsl::Payload progress) {
        if (!progress.figures.at(0).sweepData->startupOverview) return;
        plot.load(progress.figures.at(0), path.u8string());
        paint();
        std::cout << "Current fit available after " << elapsed(initialLoad)
                  << " ms from start of load, " << plot.pointsInView() << " samples" << std::endl;
    });
    const auto& figure = current.figures.at(0);
    require(figure.sweepData && figure.sweepData->count > 50000, "live composite resolved to indexed sweep data");
    require(current.warnings.empty(), "live composite loaded without archive warnings");
    std::cout << "Composite indexed: " << figure.sweepData->count << " samples, " << figure.sweepData->parts.size()
              << " indexes, " << elapsed(initialLoad) << " ms" << std::endl;
    plot.load(figure, path.u8string());
    const auto waitForDetail = [&] {
        const auto deadline = Clock::now() + std::chrono::seconds(90);
        const auto start = Clock::now();
        bool firstFrame = true;
        while (plot.detailPending() && Clock::now() < deadline) {
            if (plot.detailChanged()) {
                paint();
                if (firstFrame && plot.pointsInView() != 0) {
                    std::cout << "First available raster: " << elapsed(start) << " ms" << std::endl;
                    firstFrame = false;
                }
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        require(!plot.detailPending(), "live raster did not settle within 90 seconds");
        paint();
    };
    const auto overviewStart = Clock::now();
    paint();
    waitForDetail();
    std::cout << "Full overview raster: " << plot.pointsInView() << " samples, " << elapsed(overviewStart) << " ms render, " << elapsed(initialLoad) << " ms from start of load" << std::endl;
    require(plot.pointsInView() == figure.sweepData->count, "overview count covers the full composite");

    std::vector<double> times;
    for (int frame = 0; frame < 30; ++frame) {
        const auto start = Clock::now();
        require(plot.wheel({700, 460}, frame < 15 ? 24 : -24, false, false), "wheel gesture did not hit the plot");
        paint();
        times.push_back(elapsed(start));
    }
    require(plot.pointerDown({700, 460}, false), "pan did not start");
    for (int frame = 0; frame < 30; ++frame) {
        const auto start = Clock::now();
        require(plot.pointerMove({700 + 3 * frame, 460 + frame}), "pan did not move");
        paint();
        times.push_back(elapsed(start));
    }
    plot.pointerUp({787, 489});
    const auto beforeRefresh = plot.view();
    const auto reloadStart = Clock::now();
    auto updated = dsl::buildSweepPayload(json::load(path.wstring()), path.u8string(), view, false,
        [&](dsl::Payload previewPayload) {
            const auto& preview = previewPayload.figures.at(0).sweepData;
            if (preview && preview->startupOverview)
                std::cout << "Updated fit available after " << elapsed(reloadStart) << " ms, "
                          << preview->count << " samples" << std::endl;
        });
    plot.load(updated.figures.at(0), path.u8string());
    require(plot.view().x0 == beforeRefresh.x0 && plot.view().y1 == beforeRefresh.y1,
            "live refresh moved the actual composite viewport");
    const auto resetStart = Clock::now();
    plot.reset();
    paint();
    const auto resetPaint = elapsed(resetStart);
    waitForDetail();
    require(plot.pointsInView() == updated.figures.at(0).sweepData->count, "Reset covers the refreshed full composite");
    std::sort(times.begin(), times.end());
    std::cout << "Updated count: " << plot.pointsInView() << ", refresh and Reset settled in "
              << elapsed(reloadStart) << " ms; Reset paint " << resetPaint << " ms\n"
              << "Zoom and pan paint median " << times[30] << " ms, p95 " << times[57]
              << " ms, max " << times.back() << " ms" << std::endl;
}
}
int main(int argc, char** argv) {
    const auto root = fs::temp_directory_path() / ("dynsyslab-streaming-test-" + std::to_string(GetTickCount64()));
    ULONG_PTR token{}; Gdiplus::GdiplusStartupInput startup;
    int result = 0;
    try {
        require(Gdiplus::GdiplusStartup(&token, &startup, nullptr) == Gdiplus::Ok, "GDI startup");
        if (argc >= 2) {
            probeLiveComposite(fs::u8path(argv[1]), argc >= 3 ? argv[2] : "sweep_composite",
                argc >= 4 && std::string(argv[3]) == "startup-cache");
            Gdiplus::GdiplusShutdown(token);
            return 0;
        }
        {
            const auto document = json::parse(R"({"schema":"dynsyslab.map-shadow-curves/v1",
                "family":{"name":"myrberg"},"samples":[[-1,1],[-1,1]],
                "p_curves":{"curves":[{"period":1,"x":[-2,-1],"y":[0.5,0.5]}]},
                "q_curves":{"x":[-2,-1],"curves":[{"y":[-0.5,-0.5]}]}})");
            const auto payload = dsl::buildDocumentPayload(document, "document", "shadow-curves");
            dsl::SweepPlot map;
            map.load(payload.figures.front(), payload.source);
            std::vector<std::uint32_t> pixels(640 * 480);
            Gdiplus::Bitmap bitmap(640, 480, 640 * 4, PixelFormat32bppARGB, reinterpret_cast<BYTE*>(pixels.data()));
            Gdiplus::Graphics graphics(&bitmap);
            const auto paint = [&] {
                map.paint(graphics, pixels.data(), 640, {0, 0, 640, 480}, true);
                graphics.Flush();
                return std::vector<std::uint32_t>(pixels.begin() + 120 * 640, pixels.begin() + 370 * 640);
            };
            const auto toggle = [&](const std::wstring& name) {
                for (const auto& [r, tip] : map.toolbarTooltips()) if (tip.rfind(name, 0) == 0) {
                    require(map.pointerDown({(r.left + r.right) / 2, (r.top + r.bottom) / 2}, false), "curve control hit");
                    return;
                }
                throw std::runtime_error("curve control missing");
            };
            const auto both = paint();
            toggle(L"P-curves");
            const auto onlyQ = paint();
            toggle(L"Q-curves");
            const auto neither = paint();
            toggle(L"P-curves");
            const auto onlyP = paint();
            toggle(L"Q-curves");
            require(both == paint() && onlyQ != neither && onlyP != neither && onlyP != onlyQ,
                "P- and Q-curves are visible and toggle independently");
        }
        const auto folder = dynsyslab::core::sweepDirectory(root, "streaming-test");
        chunk(folder, 0);
        const auto selected = dynsyslab::core::readNpzSelectedStored(folder / "chunks" / "points-000000-000059.npz", {"sample_count", "not_present"});
        require(selected.arrays.size() == 1 && selected.at("sample_count").doubles().size() == 60,
            "selective NPZ read omits raw samples and tolerates absent optional arrays");
        auto status = json::parse(R"({"schema":"dynsyslab.sweep-status/v1","sweep_id":"streaming-test",
            "state":"running","update_counter":1,"points":{"total":120,"done":60},
            "results":["chunks/points-000000-000059.npz"],"sweep":{"sampling":"stroboscopic",
            "value_label":"theta","axes":[{"label":"gamma","points":120,"first":1,"last":2}]}})");
        const auto path = folder / "status.json";
        const auto publish = [&] { std::ofstream(path) << json::dump(status); };
        publish();
        const auto loading = dsl::buildSweepPayload(status, path.u8string(), "sweep_bifurcation", true);
        require(loading.figures.size() == 1 && loading.figures[0].sweepRuns.size() == 1
            && loading.figures[0].sweepData->count == 0, "job board is available before sample indexing");
        std::shared_ptr<const dsl::SweepLodData> progress;
        const auto first = dsl::buildSweepPayload(status, path.u8string(), "sweep_bifurcation", false,
            [&](dsl::Payload partial) { progress = partial.figures.at(0).sweepData; });
        require(!progress, "indexing must not publish an incomplete subset of the viewport");
        const auto& figure = first.figures.at(0);
        require(figure.sweepData && figure.sweepData->count == 61440, "large archive sample count");
        for (const auto& trace : figure.traces) require(trace.x.empty() && trace.y.empty(), "large payload must not duplicate raw samples");
        status.at("update_counter") = 2.0; publish();
        const auto heartbeat = dsl::buildDocumentPayload(path, "sweep_bifurcation");
        require(heartbeat.figures[0].sweepData->parts[0].tree == figure.sweepData->parts[0].tree, "heartbeat shares spatial index");
        require(heartbeat.figures[0].sweepData->revision == figure.sweepData->revision, "heartbeat preserves raster revision");
        chunk(folder, 60);
        status.at("results") = json::Value::Array{"chunks/points-000000-000059.npz", "chunks/points-000060-000119.npz"};
        status.at("update_counter") = 3.0; publish();
        const auto grown = dsl::buildDocumentPayload(path, "sweep_bifurcation");
        require(grown.figures[0].sweepData->count == 122880, "new chunk adds exact sample count");
        require(grown.figures[0].sweepData->parts[0].tree == figure.sweepData->parts[0].tree, "append retains existing index");
        dsl::SweepPlot plot; plot.load(figure, "streaming"); plot.setView({1.1, 1.2, -0.5, 0.5}); plot.setMode(2);
        plot.load(grown.figures[0], "streaming");
        require(plot.view().x0 == 1.1 && plot.view().y1 == 0.5 && plot.mode() == 2, "live append preserves navigation and colour mode");
        const auto exported = dsl::exportSelection(grown, {}, 320, 240);
        std::size_t exportedSamples = 0;
        for (const auto& trace : exported.figures[0].traces) exportedSamples += trace.x.size();
        require(exportedSamples > 0 && exportedSamples <= 320 * 240, "vector export contains bounded visible samples");

        {
            auto incoming = std::make_shared<dsl::SweepLodData>();
            std::atomic<bool> allowDetail{false};
            std::atomic<bool> detailCancelled{false};
            for (double x : {0.25, 0.75}) {
                auto samples = std::make_shared<dsl::SweepLodData::Part::Samples>();
                samples->bounds = {x, 2, 0, 1};
                samples->count = 3000000;
                samples->visit = [x, &allowDetail, &detailCancelled](const dsl::SweepProjection& projection,
                    const dsl::SweepPointSink& emit, const std::function<bool()>& cancelled) {
                    while (projection.width > 200 && !allowDetail) {
                        if (cancelled()) { detailCancelled = true; return false; }
                        std::this_thread::sleep_for(std::chrono::milliseconds(1));
                    }
                    emit({x, 0.5, 0, 0}, 3000000);
                    return true;
                };
                incoming->add({{}, {}, static_cast<std::uint64_t>(x * 100), samples});
            }
            dsl::SweepRasterWorker worker;
            dsl::SweepRasterRequest request{incoming, {{0, 1, 0, 1}, 384, 256}, {0x2488ff}, 0};
            worker.request(request);
            for (int i = 0; i < 4000 && !worker.latest(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
            const auto preview = worker.latest();
            require(preview && !preview->complete && preview->visible == 6000000 &&
                    preview->request.projection.width == 128, "coarse frame covers both ends of the viewport");
            request.colors = {0xf47230};
            worker.request(request);
            std::this_thread::sleep_for(std::chrono::milliseconds(30));
            require(!detailCancelled, "live label changes do not cancel refinement at the same viewport");
            allowDetail = true;
            for (int i = 0; i < 4000 && worker.pending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
            const auto detail = worker.latest();
            require(detail && detail->complete && detail->visible == preview->visible &&
                    detail->request.projection.width == 384 && detail->request.colors == request.colors,
                    "the full-resolution frame catches up to the latest color revision");
        }

        // Measure the UI path while a two-million-sample render is in flight. No timing assertion:
        // loaded build hosts vary; correctness requires the paint path to leave refinement pending.
        auto dense = std::make_shared<dsl::SweepLodData>();
        dense->add({dsl::SweepLodTree::acquire("ui-benchmark", [] {
            std::vector<dsl::SweepPoint> samples; samples.reserve(2097152);
            for (std::uint32_t i = 0; i < 2097152; ++i)
                samples.push_back({double(i % 2048) / 2048, double(i / 2048) / 1024, 0, i});
            return samples;
        }), {dsl::SweepOrbitStyle{}}});
        auto large = figure; large.sweepData = dense;
        large.sweepModes[1].colors = {"#f47230"};
        plot.load(large, "benchmark");
        std::vector<std::uint32_t> pixels(1280 * 720);
        Gdiplus::Bitmap bitmap(1280, 720, 1280 * 4, PixelFormat32bppARGB, reinterpret_cast<BYTE*>(pixels.data()));
        Gdiplus::Graphics graphics(&bitmap);
        const auto paint = [&] { plot.paint(graphics, pixels.data(), 1280, {0, 0, 1280, 720}, true); graphics.Flush(); };
        paint(); require(plot.detailPending(), "interactive first paint schedules asynchronous detail");
        for (int i = 0; i < 20000 && plot.detailPending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        require(!plot.detailPending(), "overview worker completes"); paint();
        const auto blue = pixels;
        plot.setMode(1);
        paint();
        require(!plot.detailPending(), "switching colour modes schedules no new geometry");
        const auto middle = std::size_t(300) * 1280 + 600;
        require(pixels[middle] != blue[middle] && (pixels[middle] >> 16 & 255) > (pixels[middle] & 255),
            "the first paint after a mode switch recolors the existing points");
        plot.setMode(0);
        paint();
        // Capture a strip outside the zoom. Then append a chunk so Reset requests a new
        // revision. Its first paint still needs the earlier overview in that strip.
        const auto colouredPixels = [&] {
            int total = 0;
            for (int y = 180; y < 240; ++y) for (int x = 150; x < 250; ++x) {
                const auto rgb = pixels[std::size_t(y) * 1280 + x];
                total += int(rgb & 255) - int((rgb >> 16) & 255) > 20;
            }
            return total;
        };
        const auto overviewPixels = colouredPixels();
        require(overviewPixels > 100, "overview test strip contains data");
        plot.setView({0.4, 0.5, 0.4, 0.5});
        paint();
        for (int i = 0; i < 20000 && plot.detailPending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        require(!plot.detailPending(), "zoom worker completes");
        paint();
        auto appended = std::make_shared<dsl::SweepLodData>(*dense);
        appended->add({dsl::SweepLodTree::acquire("reset-test-append", [] {
            return std::vector<dsl::SweepPoint>{{0.47, 0.47, 0, 0}};
        }), {dsl::SweepOrbitStyle{}}});
        auto live = large;
        live.sweepData = appended;
        plot.load(live, "benchmark");
        require(plot.view().x0 == 0.4, "live update preserves zoom before Reset");
        plot.reset();
        paint();
        require(colouredPixels() > overviewPixels / 2, "first Reset frame restores plot outside the old zoom");
        std::vector<double> times;
        for (int frame = 0; frame < 60; ++frame) {
            const auto begin = std::chrono::steady_clock::now();
            plot.wheel({640, 360}, frame < 30 ? 40 : -40, false, false);
            paint();
            times.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - begin).count());
        }
        std::sort(times.begin(), times.end());
        std::cout << "2M samples, 1280x720 UI paint: median " << times[30] << " ms, p95 " << times[57]
                  << " ms, max " << times.back() << " ms\nstreaming tests passed\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; result = 1; }
    if (token) Gdiplus::GdiplusShutdown(token);
    std::error_code ignored; fs::remove_all(root, ignored);
    return result;
}
