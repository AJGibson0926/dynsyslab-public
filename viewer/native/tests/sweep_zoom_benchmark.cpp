// Interactive benchmark of the sweep plot on a real archive, not a pass/fail test:
//   dynsyslab_sweep_zoom_benchmark <sweeps/<id>/status.json> [view] [capture folder]
// Each scenario lands a view change (wheel bursts, box zooms, pans, Reset) exactly as the canvas does and
// then repaints whenever the plot reports a newer frame. Every painted frame is compared with the settled
// one, so the table says how soon the picture is good and how long nothing visibly improved, rather than
// only when the worker finished. A random walk follows, until 200 gestures have landed on a million samples or more; every tenth
// settled picture is compared with the one a new plot draws of the same view.
#include "../src/SweepPayload.hpp"
#include "../src/SweepPlot.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <stdexcept>
#include <thread>
#include <windows.h>
#include <psapi.h>

namespace {
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
double since(Clock::time_point start) { return std::chrono::duration<double, std::milli>(Clock::now() - start).count(); }
constexpr int width = 1900, height = 1050;

struct Bench {
    dsl::SweepPlot plot;
    std::vector<std::uint32_t> pixels = std::vector<std::uint32_t>(std::size_t(width) * height);
    HDC memory = CreateCompatibleDC(nullptr);
    void* bits{};
    std::string capture;
    std::vector<double> paints;

    Bench() {   // the surface of PlotCanvas::paintSweep
        BITMAPINFO info{};
        info.bmiHeader = {sizeof(BITMAPINFOHEADER), width, -height, 1, 32, BI_RGB};
        SelectObject(memory, CreateDIBSection(memory, &info, DIB_RGB_COLORS, &bits, nullptr, 0));
    }
    double paint() {
        const auto start = Clock::now();
        {
            Gdiplus::Graphics graphics(memory);
            graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
            graphics.SetTextRenderingHint(Gdiplus::TextRenderingHintAntiAliasGridFit);
            plot.paint(graphics, static_cast<std::uint32_t*>(bits), width, {0, 0, float(width), float(height)}, true);
        }
        GdiFlush();
        paints.push_back(since(start));
        const auto* drawn = static_cast<const std::uint32_t*>(bits);
        std::copy(drawn, drawn + pixels.size(), pixels.begin());
        return paints.back();
    }
    // Mean absolute channel difference over the plot area.
    static double difference(const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b) {
        double sum = 0;
        std::size_t n = 0;
        for (int y = 160; y < height - 90; ++y) for (int x = 100; x < width - 20; ++x, ++n) {
            const auto p = a[std::size_t(y) * width + x], q = b[std::size_t(y) * width + x];
            for (int shift : {0, 8, 16}) sum += std::abs(int((p >> shift) & 255) - int((q >> shift) & 255));
        }
        return sum / (3.0 * n);
    }
    void save(const std::string& name) const {
        if (capture.empty()) return;
        std::ofstream file(fs::u8path(capture) / (name + ".ppm"), std::ios::binary);
        file << "P6\n" << width << ' ' << height << "\n255\n";
        std::vector<char> row(width * 3);
        for (int y = 0; y < height; ++y) {
            for (int x = 0; x < width; ++x) {
                const auto p = pixels[std::size_t(y) * width + x];
                row[3 * x] = char(p >> 16); row[3 * x + 1] = char(p >> 8); row[3 * x + 2] = char(p);
            }
            file.write(row.data(), row.size());
        }
    }
    struct Outcome { double first, good, settled, dead; };   // ms; good: 80 % of the initial error is gone
    template<class Land> Outcome scenario(const std::string& name, Land land, bool print = true) {
        land();
        const auto landed = Clock::now();
        struct Frame { double time; std::vector<std::uint32_t> pixels; };
        std::vector<Frame> frames;
        paint();
        frames.push_back({since(landed), pixels});
        if (!capture.empty()) save(name + "-000");
        while (plot.detailPending() && since(landed) < 60000) {
            if (plot.detailChanged()) {
                paint();
                if (frames.size() < 160) {
                    frames.push_back({since(landed), pixels});
                    if (frames.size() == 2 || frames.size() == 4) save(name + (frames.size() == 2 ? "-001" : "-003"));
                }
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        paint();
        const double settled = since(landed);
        frames.push_back({settled, pixels});
        save(name + "-final");
        std::vector<double> errors;
        for (const auto& frame : frames) errors.push_back(difference(frame.pixels, pixels));
        const double start = std::max(errors.front(), 1e-9);
        const auto reached = [&](double fraction) {
            for (std::size_t i = 0; i < errors.size(); ++i) {
                bool stays = true;
                for (std::size_t j = i; j < errors.size(); ++j) stays &= errors[j] <= fraction * start;
                if (stays) return frames[i].time;
            }
            return settled;
        };
        // Dead time: the longest wait between visibly different frames while the picture is still wrong.
        double dead = 0, last = 0;
        for (std::size_t i = 1; i < frames.size(); ++i) {
            if (errors[i - 1] < 0.35) break;
            if (std::abs(errors[i] - errors[i - 1]) < 0.02 * start) continue;
            dead = std::max(dead, frames[i].time - last);
            last = frames[i].time;
        }
        const Outcome outcome{frames.size() > 1 ? frames[1].time : settled, reached(0.2), settled, dead};
        if (print) std::printf("%-26s start err %6.2f | first %7.0f | 50%% %7.0f | 80%% %7.0f | 95%% %7.0f | settled %7.0f | dead %7.0f ms | %3zu frames | %.3g pts\n",
            name.c_str(), errors.front(), outcome.first, reached(0.5), outcome.good, reached(0.05),
            settled, dead, frames.size(), double(plot.pointsInView()));
        std::fflush(stdout);
        return outcome;
    }
};
}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) { std::puts("usage: dynsyslab_sweep_zoom_benchmark <status.json> [view] [capture folder]"); return 2; }
    ULONG_PTR token{};
    Gdiplus::GdiplusStartupInput startup;
    Gdiplus::GdiplusStartup(&token, &startup, nullptr);
    try {
        const auto path = fs::u8path(argv[1]);
        const std::string view = argc > 2 ? argv[2] : "sweep_composite";
        const auto load = Clock::now();
        auto payload = dsl::buildSweepPayload(dynsyslab::core::json::load(path.wstring()), path.u8string(), view);
        const auto& figure = payload.figures.at(0);
        Bench bench;
        if (argc > 3) bench.capture = argv[3];
        bench.plot.load(figure, path.u8string());
        std::printf("payload %.0f ms, %zu samples\n", since(load), bench.plot.sampleCount());
        std::fflush(stdout);
        // "chaos-first" in the environment: straight into a dense region whose chunks no view has read yet.
        if (std::getenv("COLD")) bench.scenario("cold chaos 1.17-1.21", [&] { bench.plot.setView({1.17, 1.21, -3.14, 3.14}); });
        bench.scenario("home", [] {});
        const auto wheel = [&](POINT at, int notches) {
            for (int i = 0; i < std::abs(notches) * 4; ++i) {
                bench.plot.wheel(at, notches > 0 ? 30 : -30, false, false);
                bench.paint();
                std::this_thread::sleep_for(std::chrono::milliseconds(8));
            }
        };
        const auto pan = [&](int dx, int dy) {
            bench.plot.pointerDown({900, 560}, false);
            for (int i = 1; i <= 12; ++i) {
                bench.plot.pointerMove({900 + dx * i / 12, 560 + dy * i / 12});
                bench.paint();
                std::this_thread::sleep_for(std::chrono::milliseconds(8));
            }
            bench.plot.pointerUp({900 + dx, 560 + dy});
        };
        const double pi = 3.14159265358979323846;
        const auto look = [&](double x0, double x1, double y0, double y1) { bench.plot.setView({x0, x1, y0, y1}); };
        bench.scenario("wheel-in 8 (home)", [&] { wheel({900, 500}, 8); });
        bench.scenario("wheel-in 8 more", [&] { wheel({700, 450}, 8); });
        bench.scenario("pan dense", [&] { pan(-320, 60); });
        bench.scenario("wheel-out 6", [&] { wheel({900, 500}, -6); });
        bench.scenario("reset", [&] { bench.plot.reset(); });
        bench.scenario("box chaos 1.10-1.14", [&] { look(1.10, 1.14, -pi, pi); });
        bench.scenario("pan chaos", [&] { pan(400, 0); });
        bench.scenario("box chaos corner", [&] { look(1.111, 1.114, 0.2, 1.4); });
        bench.scenario("reset again", [&] { bench.plot.reset(); });
        bench.scenario("box cascade", [&] { look(1.060, 1.095, -2.4, -0.4); });
        bench.scenario("box accumulation", [&] { look(1.0825, 1.0835, -2.2, -1.2); });
        bench.scenario("box deep accumulation", [&] { look(1.08283, 1.08286, -1.9, -1.6); });
        bench.scenario("wheel-out 10", [&] { wheel({900, 500}, -10); });
        bench.scenario("value-only stretch", [&] { look(0.95, 1.45, 0.4, 0.9); });
        bench.scenario("reset final", [&] { bench.plot.reset(); });
        {
            std::mt19937 random(20261212);
            const auto uniform = [&](double a, double b) { return a + (b - a) * (random() / 4294967296.0); };
            std::vector<double> first, good, settled, dead, points;
            double worst = 0;
            const auto capture = std::exchange(bench.capture, {});
            for (int i = 0; first.size() < 200 && i < 2000; ++i) {
                const auto v = bench.plot.view();
                const double range = v.x1 - v.x0;
                // Start again from a random dense region when a walk has left the data or become too deep.
                const bool jump = i % 12 == 0 || bench.plot.pointsInView() < 1000000;
                const int kind = static_cast<int>(uniform(0, 4));
                const auto result = bench.scenario("walk", [&] {
                    if (jump) {
                        const double x = uniform(1.085, 1.42), w = std::pow(10, uniform(-2.5, -0.8)), y = uniform(-pi, pi), h = uniform(0.3, pi);
                        look(x - w / 2, x + w / 2, y - h, y + h);
                    } else if (kind == 0) wheel({LONG(uniform(200, 1700)), LONG(uniform(250, 900))}, int(uniform(2, 9)));
                    else if (kind == 1) wheel({LONG(uniform(200, 1700)), LONG(uniform(250, 900))}, -int(uniform(2, 7)));
                    else pan(int(uniform(-700, 700)), int(uniform(-300, 300)));
                }, false);
                if (bench.plot.pointsInView() < 1000000) continue;
                points.push_back(double(bench.plot.pointsInView()));
                first.push_back(result.first); good.push_back(result.good); settled.push_back(result.settled); dead.push_back(result.dead);
                if (first.size() % 10 == 0) {
                    const auto shown = bench.pixels;
                    Bench fresh;
                    fresh.plot.load(figure, path.u8string());
                    const auto same = bench.plot.view();
                    fresh.plot.setView(same);
                    fresh.scenario("fresh", [] {}, false);
                    worst = std::max(worst, Bench::difference(shown, fresh.pixels));
                }
            }
            bench.capture = capture;
            const auto print = [](const char* name, std::vector<double> t) {
                std::sort(t.begin(), t.end());
                std::printf("walk %-8s median %6.0f | p90 %6.0f | p99 %6.0f | max %6.0f ms\n", name,
                    t[t.size() / 2], t[t.size() * 9 / 10], t[t.size() * 99 / 100], t.back());
            };
            print("first", first); print("80%", good); print("settled", settled); print("dead", dead);
            std::sort(points.begin(), points.end());
            std::printf("walk: %zu views, median %.3g samples, most %.3g\n", points.size(), points[points.size() / 2], points.back());
            std::printf("walk: largest difference from a new plot's settled picture %.4f (of 255)\n", worst);
            PROCESS_MEMORY_COUNTERS_EX memory{};
            GetProcessMemoryInfo(GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&memory), sizeof(memory));
            std::printf("private memory %.0f MB\n", double(memory.PrivateUsage) / 1048576);
            std::fflush(stdout);
        }
        // What painting costs while nothing else runs.
        std::this_thread::sleep_for(std::chrono::seconds(1));
        std::vector<double> quiet;
        for (int i = 0; i < 50; ++i) quiet.push_back(bench.paint());
        std::sort(quiet.begin(), quiet.end());
        std::printf("paint with idle workers: median %.1f ms, max %.1f ms\n", quiet[25], quiet.back());
        auto& t = bench.paints;
        std::sort(t.begin(), t.end());
        std::printf("UI paint: median %.1f ms, p95 %.1f ms, max %.1f ms (%zu paints)\n", t[t.size() / 2], t[t.size() * 95 / 100], t.back(), t.size());
    } catch (const std::exception& error) {
        std::fprintf(stderr, "benchmark: %s\n", error.what());
        return 1;
    }
    return 0;
}
