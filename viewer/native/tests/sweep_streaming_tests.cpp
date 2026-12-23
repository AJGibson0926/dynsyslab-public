#include "dynsyslab_viewer/SweepFigure.hpp"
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
    const auto& cached = statusOnly.figures.at(0).sweep().sweepData;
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
            if (firstFigure.sweep().sweepVolumeSource && firstFigure.sweep().sweepWrapPeriod > 0.0) {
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
                    require(toggle(L"Domain"), "3D can switch to a circular domain");
                    paint();
                    require(plot.volumeShown() && plot.circleDomain() && spatialColors() > 250,
                        "circular 3D draws its anchor while radial sheets load");
                    const auto early = Clock::now();
                    while (plot.detailPending() && !plot.detailChanged() && elapsed(early) < 2000)
                        std::this_thread::sleep_for(std::chrono::milliseconds(16));
                    paint();
                    saveCapture("-nested-first");
                    std::cout << "First opportunity to paint other cylinders: " << elapsed(early) << " ms" << std::endl;
                    const auto settle = [&] {
                        const auto deadline = Clock::now() + std::chrono::seconds(30);
                        while (plot.detailPending() && Clock::now() < deadline) {
                            if (plot.detailChanged()) paint();
                            std::this_thread::sleep_for(std::chrono::milliseconds(16));
                        }
                        paint();
                    };
                    settle();
                    saveCapture("-nested");
                    require(toggle(L"Domain"), "3D can restore the Cartesian domain");
                    paint();
                    saveCapture("");
                }
            }
            require(firstPaint < 2000, "cached full composite startup exceeds two seconds");
            return;
        }
    }
    require(!startupOnly, "no startup cache for the scoped composite");
    auto current = dsl::buildSweepPayload(status, path.u8string(), view);
    const auto& figure = current.figures.at(0);
    require(figure.sweep().sweepData && figure.sweep().sweepData->count > 50000, "live composite resolved to indexed sweep data");
    require(current.warnings.empty(), "live composite loaded without archive warnings");
    std::cout << "Composite indexed: " << figure.sweep().sweepData->count << " samples, " << figure.sweep().sweepData->parts.size()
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
    require(plot.pointsInView() == figure.sweep().sweepData->count, "overview count covers the full composite");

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
    auto updated = dsl::buildSweepPayload(json::load(path.wstring()), path.u8string(), view);
    plot.load(updated.figures.at(0), path.u8string());
    require(plot.view().x0 == beforeRefresh.x0 && plot.view().y1 == beforeRefresh.y1,
            "live refresh moved the actual composite viewport");
    const auto resetStart = Clock::now();
    plot.reset();
    paint();
    const auto resetPaint = elapsed(resetStart);
    waitForDetail();
    require(plot.pointsInView() == updated.figures.at(0).sweep().sweepData->count, "Reset covers the refreshed full composite");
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
                // Include both curves at the current plot height while excluding
                // the toolbar, whose icons also change when curves are toggled.
                return std::vector<std::uint32_t>(pixels.begin() + 120 * 640, pixels.end());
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

            auto sine = document;
            sine.at("family").at("name") = "negative_sine";
            sine.at("q_curves") = json::parse(R"({
                "family":{"name":"negative_sine"},
                "critical_points":[1.5707963267948966,-1.5707963267948966],
                "x":[-2,-1],"curves":[{"label":"Q1","y":[-0.4,-0.4]},{"label":"K1","y":[0.4,0.4]}]
            })");
            const auto sinePayload = dsl::buildDocumentPayload(sine, "document", "negative-sine");
            map.load(sinePayload.figures.front(), sinePayload.source);
            const auto all = paint();
            toggle(L"Q-curves");
            const auto withoutQ = paint();
            toggle(L"K-curves");
            const auto periodic = paint();
            toggle(L"Q-curves");
            const auto withoutK = paint();
            toggle(L"K-curves");
            require(all == paint() && withoutQ != periodic && withoutK != periodic && withoutK != withoutQ,
                "the two sine-map critical families are visible and toggle independently");

            sine.at("q_curves").object().erase("critical_points");
            const auto undocumented = dsl::buildDocumentPayload(sine, "document", "undocumented-sine");
            map.load(undocumented.figures.front(), undocumented.source);
            paint();
            for (const auto& tool : map.toolbarTooltips())
                require(tool.second.rfind(L"K-curves", 0) != 0, "K requires an explicit second critical family");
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
        require(loading.figures.size() == 1 && loading.figures[0].sweep().sweepRuns.size() == 1
            && loading.figures[0].sweep().sweepData->count == 0, "job board is available before sample indexing");
        const auto first = dsl::buildSweepPayload(status, path.u8string());
        const auto& figure = first.figures.at(0);
        require(figure.sweep().sweepData && figure.sweep().sweepData->count == 61440, "large archive sample count");
        for (const auto& trace : figure.traces) require(trace.x.empty() && trace.y.empty(), "large payload must not duplicate raw samples");
        status.at("update_counter") = 2.0; publish();
        const auto heartbeat = dsl::buildDocumentPayload(path, "sweep_bifurcation");
        require(heartbeat.figures[0].sweep().sweepData->parts[0].samples == figure.sweep().sweepData->parts[0].samples, "heartbeat shares spatial index");
        require(heartbeat.figures[0].sweep().sweepData->revision == figure.sweep().sweepData->revision, "heartbeat preserves raster revision");
        chunk(folder, 60);
        status.at("results") = json::Value::Array{"chunks/points-000000-000059.npz", "chunks/points-000060-000119.npz"};
        status.at("update_counter") = 3.0; publish();
        const auto grown = dsl::buildDocumentPayload(path, "sweep_bifurcation");
        require(grown.figures[0].sweep().sweepData->count == 122880, "new chunk adds exact sample count");
        require(grown.figures[0].sweep().sweepData->parts[0].samples == figure.sweep().sweepData->parts[0].samples, "append retains existing index");
        dsl::SweepPlot plot; plot.load(figure, "streaming"); plot.setView({1.1, 1.2, -0.5, 0.5}); plot.setMode(2);
        plot.load(grown.figures[0], "streaming");
        require(plot.view().x0 == 1.1 && plot.view().y1 == 0.5 && plot.mode() == 2, "live append preserves navigation and colour mode");
        const auto exported = dsl::exportSelection(grown, {}, 320, 240);
        std::size_t exportedSamples = 0;
        for (const auto& trace : exported.figures[0].traces) exportedSamples += trace.x.size();
        require(exportedSamples > 0 && exportedSamples <= 320 * 240, "vector export contains bounded visible samples");

        // Measure the UI path while a two-million-sample render is in flight. No timing assertion:
        // loaded build hosts vary; correctness requires the paint path to leave refinement pending.
        auto dense = std::make_shared<dsl::SweepLodData>();
        dense->add({dsl::SweepSamples::fromPoints([] {
            std::vector<dsl::SweepPoint> samples; samples.reserve(2097152);
            for (std::uint32_t i = 0; i < 2097152; ++i)
                samples.push_back({double(i % 2048) / 2048, double(i / 2048) / 1024, 0, i});
            return samples;
        }()), {dsl::SweepOrbitStyle{}}});
        auto large = figure; large.sweep().sweepData = dense;
        large.sweep().sweepModes[1].colors = {"#f47230"};
        plot.load(large, "benchmark");
        std::vector<std::uint32_t> pixels(1280 * 720);
        Gdiplus::Bitmap bitmap(1280, 720, 1280 * 4, PixelFormat32bppARGB, reinterpret_cast<BYTE*>(pixels.data()));
        Gdiplus::Graphics graphics(&bitmap);
        const auto paint = [&] { plot.paint(graphics, pixels.data(), 1280, {0, 0, 1280, 720}, true); graphics.Flush(); };
        paint(); require(plot.detailPending(), "interactive first paint schedules asynchronous detail");
        for (int i = 0; i < 20000 && plot.detailPending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
        require(!plot.detailPending(), "overview worker completes"); paint();
        const auto blue = pixels;
        // At home another colour mode comes from the overview, which the worker completes once the view has settled.
        const auto middle = std::size_t(300) * 1280 + 600;
        const auto settle = [&] {
            for (int i = 0; i < 20000 && plot.detailPending(); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(1));
            require(!plot.detailPending(), "worker settles");
            paint();
        };
        plot.setMode(1);
        paint();
        settle();
        require(pixels[middle] != blue[middle] && (pixels[middle] >> 16 & 255) > (pixels[middle] & 255),
            "a mode switch recolors the existing points");
        plot.setMode(0);
        paint();
        require(!plot.detailPending(), "returning to a mode reuses its picture");
        require(pixels[middle] == blue[middle], "and shows it unchanged");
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
        appended->add({dsl::SweepSamples::fromPoints({{0.47, 0.47, 0, 0}}), {dsl::SweepOrbitStyle{}}});
        auto live = large;
        live.sweep().sweepData = appended;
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
