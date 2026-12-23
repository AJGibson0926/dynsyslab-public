// Selecting components of a bifurcation diagram with the mouse (DiagramSelection.hpp, SweepPlotSelection.cpp): the logistic map (May
// 1976, Nature 261) with a second attractor above it.
#include "../src/SweepPlot.hpp"

#include <chrono>
#include <iostream>
#include <stdexcept>
#include <thread>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
double other(double r) { return 1.5 + 0.1 * (r - 3); }

std::shared_ptr<dsl::SweepLodData> diagram(int values) {
    constexpr int kept = 200;
    std::vector<double> samples;
    dsl::SweepSamples::Source source{"logistic " + std::to_string(values), {}, 0, {}, false};
    for (int i = 0; i <= values; ++i) for (int start = 0; start < 2; ++start) {
        const double r = 2.8 + 1.2 * i / values;
        source.spans.push_back({r, std::uint32_t(samples.size()), kept, std::uint32_t(source.spans.size()), 0});
        double x = 0.31;
        for (int k = 0; k < 3000 + kept; ++k) { x = r * x * (1 - x); if (k >= 3000) samples.push_back(start ? other(r) : x); }
    }
    source.load = [samples] { return samples; };
    auto data = std::make_shared<dsl::SweepLodData>();
    data->add({dsl::SweepSamples::open(source), {}});
    return data;
}
}  // namespace

int main() try {
    Gdiplus::GdiplusStartupInput input;
    ULONG_PTR token{};
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    {
        dsl::DiagramSelection selection;
        selection.setData(diagram(1500), 0);
        selection.prepare();
        const auto wait = [&] { while (!selection.poll()) { require(selection.busy(), "the graph is computed"); std::this_thread::sleep_for(std::chrono::milliseconds(5)); } };
        wait();
        const auto view = [](double x0, double x1, double y0, double y1) {
            return dsl::DiagramSelection::View{{x0, x1, y0, y1}, {0, 0, 900, 600}, 0, 1, false, [](double r) { return r; }};
        };
        const auto whole = view(2.8, 4, 0, 1.7);
        const auto pick = [&](const dsl::DiagramSelection::View& v, double r, double x) {
            return selection.at({LONG(std::lround(v.x(r))), LONG(std::lround(v.y(x)))}, v);
        };
        using Change = dsl::DiagramSelection::Change;
        const auto fixed = [](double r) { return 1 - 1 / r; };
        require(!pick(whole, 3.0, 1.2), "nothing is under a white place");
        const auto line = pick(whole, 2.9, fixed(2.9)), upper = pick(whole, 3.4, other(3.4));
        require(line && upper, "both attractors are found under the pointer");
        selection.change(*line, false, Change::replace, whole);
        require(selection.contains(2.9, {fixed(2.9)}) && !selection.contains(3.4, {other(3.4)}), "a click takes one component");
        require(!selection.picks(3.9, 0.5).empty() && selection.picks(3.9, 0.5).size() == 1, "through its chaos");
        selection.change(*upper, false, Change::add, whole);
        require(selection.contains(3.4, {other(3.4)}) && selection.picks(3.4, 1.5).size() == 2 && selection.picks(3.4, 1.5).front() > 1.4, "Shift adds the other");
        selection.change(*line, false, Change::remove, whole);
        require(!selection.contains(2.9, {fixed(2.9)}) && selection.contains(3.4, {other(3.4)}), "Alt removes the first");
        selection.change(*line, true, Change::replace, whole);
        require(selection.contains(2.9, {fixed(2.9)}) && selection.picks(3.2, 0.5).empty(), "Ctrl takes the branch up to its flip only");
        const auto main = selection.cascades(3.9, 4);  // of the selected branch, wherever the view is
        require(!main.empty() && std::abs(main[0].accumulation - 3.5699457) < 0.01, "the log axis is about the selected cascade");
        const auto revision = selection.revision();
        selection.setData(diagram(1700), 0);          // more runs arrive
        selection.prepare();
        wait();
        require(selection.revision() != revision && selection.contains(2.85, {fixed(2.85)}) && selection.picks(3.3, 0.5).empty(), "the selection stays with its branch");
        Gdiplus::Bitmap picture(900, 600, PixelFormat32bppARGB);
        Gdiplus::Graphics g(&picture);
        g.Clear(Gdiplus::Color::White);
        selection.draw(g, whole);
        Gdiplus::Color drawn, blank;
        picture.GetPixel(INT(whole.x(2.9)), INT(whole.y(fixed(2.9))), &drawn);
        picture.GetPixel(INT(whole.x(3.4)), INT(whole.y(other(3.4))), &blank);
        require(drawn.GetR() < 200 && blank.GetR() == 255, "and is drawn over the diagram");
        require(selection.clear() && selection.empty() && !selection.clear(), "a click on white clears it");
    }
    Gdiplus::GdiplusShutdown(token);
    std::cout << "diagram selection tests passed\n";
    return 0;
} catch (const std::exception& error) { std::cerr << error.what() << "\n"; return 1; }
