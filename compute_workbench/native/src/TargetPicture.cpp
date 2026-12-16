#include "TargetPicture.hpp"

#include "dynsyslab_viewer/CurveSeparation.hpp"
#include "dynsyslab_viewer/MathText.hpp"

#include <dynsyslab/core/DiscreteFourier.hpp>
#include <dynsyslab/core/Targets.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/ControlTargets.hpp>
#include <dynsyslab/workflow/TargetMotion.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <stdexcept>

namespace dsl::compute {
namespace {
constexpr const char* kColors[] = {"#0B6FBF", "#E8745B", "#2E8B57", "#B384E0", "#C79A2B", "#5A6B7B"};

std::string symbol(const std::vector<std::string>& labels, std::size_t j) {
    return j < labels.size() ? dsl::axisSymbol(labels[j]) : "x_{" + std::to_string(j + 1) + "}";
}
std::wstring number(double value) {
    char out[40];
    std::snprintf(out, sizeof out, "%.4g", value);
    const std::string text = out;
    const auto e = text.find('e');
    return dsl::wide(e == std::string::npos ? text : text.substr(0, e) + " \\times 10^{" + std::to_string(std::stoi(text.substr(e + 1))) + "}");
}
InlineSetting fact(std::wstring label, std::wstring value, bool math) {
    InlineSetting out;
    out.label = std::move(label); out.value = std::move(value); out.math = math;
    return out;
}
// The part of a run worth drawing, and how finely. Sines whose frequencies have a common period repeat after it; others never
// do, and are drawn for a dozen turns of the slowest. A formula or a trajectory is drawn for 25 turns at its mean frequency
// rms(x') / rms(x - mean), or the whole run when that is shorter.
enum class After { end, repeats, never, goesOn };
struct Drawn { double stop; std::size_t samples; After after; };
Drawn drawnTurns(const dynsyslab::core::SystemConfiguration& system, const dsl::json::Value& target, double start, double stop) {
    constexpr std::size_t probes = 400;
    const double step = 1e-3 * std::min(1.0, stop - start);
    const auto at = dynsyslab::workflow::resolveControlTarget(target, dynsyslab::core::createSystem(system)->descriptor().stateDimension);
    std::vector<double> mean, square, rate;
    for (std::size_t k = 0; k < probes; ++k) {
        const double t = start + (stop - start) * std::fmod(double(k) * 0.6180339887498949, 1.0);   // no common step with the target
        const auto x = at(t), next = at(t + step);
        mean.resize(x.size()); square.resize(x.size()); rate.resize(x.size());
        for (std::size_t j = 0; j < x.size(); ++j) { mean[j] += x[j] / probes; square[j] += x[j] * x[j] / probes; rate[j] += std::pow((next[j] - x[j]) / step, 2) / probes; }
    }
    double fastest = 0;
    for (std::size_t j = 0; j < mean.size(); ++j)
        if (const double spread = square[j] - mean[j] * mean[j]; spread > 1e-18 * (1 + square[j])) fastest = std::max(fastest, std::sqrt(rate[j] / spread));
    const double end = fastest > 0 ? std::min(stop, start + 25 * 6.283185307179586 / fastest) : stop;
    return {end, 3000, end < stop ? After::goesOn : After::end};
}
Drawn drawn(const dynsyslab::core::SystemConfiguration& system, const dsl::json::Value& target, double start, double stop) {
    constexpr double turn = 6.283185307179586476925286766559;
    std::vector<double> rates;
    if (target.at("kind").string() == "rpe_canonical") rates = dynsyslab::core::rpeControlTarget(target.at("name").string()).angularFrequencies;
    for (const auto& w : target.at("angular_frequencies").array()) rates.push_back(std::abs(w.number()));
    rates.erase(std::remove(rates.begin(), rates.end(), 0.0), rates.end());
    const double span = dynsyslab::workflow::targetSpan(target);
    if (span == 0) return {start + 1, 2, After::end};   // a point
    if (rates.empty() || !std::isfinite(span)) return drawnTurns(system, target, start, stop);
    const double slow = *std::min_element(rates.begin(), rates.end()), fast = *std::max_element(rates.begin(), rates.end());
    const double ramp = span - turn / slow;
    int turns = 1;
    const auto whole = [&](double w) { const double k = turns * w / slow; return std::abs(k - std::round(k)) < 1e-9 * k; };
    while (turns <= 40 && !std::all_of(rates.begin(), rates.end(), whole)) ++turns;
    const bool repeats = turns <= 40;
    const double wanted = start + ramp + (repeats ? turns : 12) * turn / slow, end = std::min(stop, wanted);
    return {end, std::size_t(std::clamp(80 * (end - start) * fast / turn, 800.0, 20000.0)), end < wanted ? After::end : repeats ? After::repeats : After::never};
}
// The motion without its ramp: what it settles to.
dsl::json::Value settled(const dsl::json::Value& target) {
    auto out = target;
    if (std::holds_alternative<dsl::json::Value::Object>(out.storage())) out.object().erase("ramp");
    return out;
}
// The amplitude of each state against the angular frequency. A motion that repeats is transformed over one period, so a sine
// of amplitude A is one line of height A at its frequency; the rest over the part drawn, with a Hann window (F. J. Harris, Proc. IEEE
// 66:51-83, 1978) scaled to the same height.
dsl::Figure amplitudes(const TargetView& view, const dsl::json::Value& target, double start, double length, std::size_t samples, bool repeats) {
    const auto at = dynsyslab::workflow::resolveControlTarget(target, dynsyslab::core::createSystem(view.system)->descriptor().stateDimension);
    const auto count = std::clamp<std::size_t>(samples, 512, 8192);
    std::vector<std::vector<double>> states;
    for (std::size_t k = 0; k < count; ++k) states.push_back(at(start + length * double(k) / double(count)));
    dsl::Figure figure;
    figure.kind = "spectrum_lines";
    figure.automaticInset = false;
    figure.xLabel = "\\omega";
    figure.yLabel = "\\mathrm{amplitude}";
    constexpr double turn = 6.283185307179586476925286766559;
    double top = 0, first = double(count), last = 0;
    std::vector<std::vector<double>> sizes;
    for (std::size_t s = 0; s < states.front().size() && s < 6; ++s) {
        double mean = 0;
        for (const auto& x : states) mean += x[s] / double(count);
        std::vector<std::complex<double>> signal(count);
        for (std::size_t k = 0; k < count; ++k) signal[k] = (states[k][s] - mean) * (repeats ? 1.0 : 1 - std::cos(turn * double(k) / double(count)));
        const auto transform = dynsyslab::core::discreteFourierTransform(signal);
        std::vector<double> size;
        for (std::size_t k = 0; k < count / 2; ++k) size.push_back(2 * std::abs(transform[k]) / double(count));
        top = std::max(top, *std::max_element(size.begin(), size.end()));
        sizes.push_back(std::move(size));
    }
    for (const auto& size : sizes) for (std::size_t k = 0; k < size.size(); ++k) if (size[k] > 2e-3 * top) { first = std::min(first, double(k)); last = std::max(last, double(k)); }
    // The frequencies in the middle, with a fifth of their span around them; a single one has half its value on both sides.
    first = std::min(first, last);
    const double unit = turn / length, middle = unit * (first + last) / 2, spread = unit * (last - first) / 2;
    const double half = std::max({1.2 * spread, spread > 0 ? 0.15 * middle : 0.5 * middle, 2 * unit * (repeats ? 0.25 : 1.0)});
    for (std::size_t s = 0; s < sizes.size(); ++s) {
        dsl::Trace trace;
        trace.label = symbol(view.labels, s);
        trace.color = kColors[s];
        trace.lineWidthPoints = 1.8;
        for (std::size_t k = 0; k < sizes[s].size() && double(k) <= 1.25 * last + 3; ++k) {
            const double w = turn * double(k) / length;
            if (!repeats) { trace.x.push_back(w); trace.y.push_back(sizes[s][k]); continue; }
            if (sizes[s][k] < 1e-6 * top) continue;   // a line up from the axis at each frequency that is there
            const double shift = 0.008 * half * (double(s) - 0.5 * double(sizes.size() - 1));   // side by side
            trace.x.insert(trace.x.end(), {w + shift, w + shift, std::nan("")});
            trace.y.insert(trace.y.end(), {0.0, sizes[s][k], std::nan("")});
        }
        if (trace.x.empty()) continue;
        figure.traces.push_back(std::move(trace));
    }
    figure.focusX = {std::max(0.0, middle - half), middle + half};
    return figure;
}
}  // namespace

std::wstring stateSymbol(const std::vector<std::string>& labels, std::size_t state) { return dsl::wide(symbol(labels, state)); }

std::string TargetView::key() const {
    std::string out = dsl::json::dump(target) + '\n' + system.identifier + '\n' + system.preset;
    const auto add = [&](double v) { char text[40]; std::snprintf(text, sizeof text, "|%.17g", v); out += text; };
    for (const auto& [name, value] : system.parameters) { out += name; add(value); }
    add(start); add(stop);
    return out;
}

TargetPicture targetPicture(const TargetView& view) {
    TargetPicture out;
    out.key = view.key();
    try {
        auto target = view.target;
        if (target.at("kind").string() == "from_state") { auto inner = target.at("state_target"); target = std::move(inner); }
        else if (target.at("space").string() == "observable") throw std::invalid_argument("Given in the K-ROM's lifted coordinates: it has no path in phase space before a run");
        const double stop = view.stop > view.start ? view.stop : view.start + 10;
        const auto part = drawn(view.system, target, view.start, stop);
        const auto motion = dynsyslab::workflow::targetMotion(view.system, target, view.start, part.stop, part.samples);
        const auto n = motion.dimension, count = motion.time.size();
        const auto at = [&](std::size_t k, std::size_t j) { return motion.states[k * n + j]; };

        dsl::Figure figure;
        figure.automaticInset = false;
        figure.kind = "time";
        figure.xLabel = "t";
        figure.yLabel = "x^{*}(t)";
        for (std::size_t s = 0; s < n && s < 6; ++s) {
            dsl::Trace trace;
            trace.label = symbol(view.labels, s);
            trace.color = kColors[s];
            for (std::size_t k = 0; k < count; ++k) { trace.x.push_back(motion.time[k]); trace.y.push_back(at(k, s)); }
            figure.traces.push_back(std::move(trace));
        }
        if (n == 2) (void)dsl::splitOrdinates(figure);   // two states rarely share a range
        out.payload = std::make_shared<dsl::Payload>();
        out.payload->view = "target";
        out.payload->layoutColumns = 1;   // the states above their spectrum
        out.payload->figures.push_back(std::move(figure));

        // The path, thinned to what a plot can show, and the middle the mouse turns it about.
        const std::size_t points = motion.moves ? std::min<std::size_t>(count, 1500) : 1;
        for (std::size_t k = 0; k < points; ++k) {
            const auto row = points > 1 ? k * (count - 1) / (points - 1) : 0;
            out.curve.path.emplace_back(motion.states.begin() + std::ptrdiff_t(row * n), motion.states.begin() + std::ptrdiff_t((row + 1) * n));
        }
        const auto still = settled(target);
        const auto settledPart = drawn(view.system, still, view.start, std::max(stop, view.start + 1));
        const auto kind = target.at("kind").string();
        if (kind == "waveform" || kind == "constant") {   // exactly the centre that is entered
            auto middle = still;
            if (kind == "waveform") for (auto& amplitude : middle.at("amplitudes").array()) amplitude = 0.0;
            out.curve.centre = dynsyslab::workflow::resolveControlTarget(middle, n)(0);
        } else {
            const auto settledMotion = dynsyslab::workflow::resolveControlTarget(still, n);
            out.curve.centre.assign(n, 0.0);
            for (std::size_t k = 0; k < 2000; ++k) {
                const auto x = settledMotion(view.start + (settledPart.stop - view.start) * (double(k) + 0.5) / 2000);
                for (std::size_t s = 0; s < n; ++s) out.curve.centre[s] += x[s] / 2000;
            }
        }
        if (const bool repeats = settledPart.after == After::repeats; motion.moves && settledPart.stop > view.start)
            out.payload->figures.push_back(amplitudes(view, still, view.start, settledPart.stop - view.start, settledPart.samples, repeats));

        InlineSettingGroup facts{motion.moves ? L"This target" : L"This point", {}};
        for (std::size_t s = 0; motion.moves && s < n && s < 6; ++s) {
            double low = at(0, s), high = low;
            for (std::size_t k = 1; k < count; ++k) { low = std::min(low, at(k, s)); high = std::max(high, at(k, s)); }
            facts.items.push_back(fact(stateSymbol(view.labels, s), number(low) + L"\\;\\ldots\\;" + number(high), true));
        }
        if (!motion.hasInput) facts.items.push_back(fact(L"Input", L"this system has none", false));
        else if (motion.followable) facts.items.push_back(motion.moves ? fact(L"\\max\\,|u^{*}|", number(motion.largestInput), true) : fact(L"u^{*}", number(motion.input.front()), true));
        facts.items.push_back(fact(L"Can be followed", motion.followable
            ? (motion.largestInput > 1e-9 ? motion.moves ? L"yes, by the input u*(t)" : L"yes, held by the input u*" : L"yes, with no input")
            : motion.moves ? L"not exactly: no input moves the system along it" : L"no: no input holds the system here", false));
        if (motion.moves && part.stop < stop) facts.items.push_back(fact(L"\\mathrm{Drawn}", L"t = " + number(view.start) + L"\\;\\ldots\\;" + number(part.stop)
            + (part.after == After::repeats ? L"\\;\\mathrm{(then\\;it\\;repeats)}" : part.after == After::never ? L"\\;\\mathrm{(it\\;never\\;repeats)}" : L"\\;\\mathrm{(it\\;goes\\;on)}"), true));
        out.facts.push_back(std::move(facts));
    } catch (const std::exception& error) {
        out.payload.reset();
        out.error = dynsyslab::core::wide(error.what());
    }
    return out;
}

}  // namespace dsl::compute
