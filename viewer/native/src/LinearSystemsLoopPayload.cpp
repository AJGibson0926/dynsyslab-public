#include "LinearSystemsLoopPayload.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace dsl {
namespace {

using dynsyslab::core::NpzRecord;
namespace json = dynsyslab::core::json;
using Cx = std::complex<double>;

constexpr const char* kBlue = "#004DB8";
constexpr const char* kRed = "#D8242A";
constexpr const char* kGold = "#DE9B00";
constexpr const char* kGrey = "#5B6270";
constexpr double kPi = 3.14159265358979323846;
constexpr double kNyquistRadius = 10.0;  // |L| beyond this is not drawn (zoom with axis ranges)
const double kNaN = std::numeric_limits<double>::quiet_NaN();

std::string fmt(double v) { std::ostringstream t; t.precision(3); t << v; return t.str(); }
std::string plain(std::string s) { std::replace(s.begin(), s.end(), '_', ' '); return s; }  // '_' would subscript

struct Loop {
    std::string name, label, color, style;
    double opacity = 1.0;
    std::vector<double> w;
    std::vector<Cx> l;
    const json::Value* summary = nullptr;
};

std::string describe(const std::string& name, const json::Value& s) {
    if (name == "lqr_input") return "LQR, plant input";
    if (name == "kalman_output") return "Kalman filter, plant output";
    if (name == "lqg_input") return "LQG (KLQE->KLQR), plant input";
    if (name == "lqg_output") return "LQG (KLQE->KLQR), plant output";
    if (name.rfind("ltr_", 0) == 0) return "LTR q^2 = " + fmt(s.at("ltr_weight").number()) + ", plant input";
    return name;
}

std::vector<Loop> loops(const NpzRecord& r, const json::Value& meta) {
    std::vector<Loop> out;
    const auto& names = meta.at("loop_names").array();
    std::size_t ltr = 0, ltrCount = 0;
    for (const auto& n : names) if (n.string().rfind("ltr_", 0) == 0) ++ltrCount;
    for (const auto& n : names) {
        Loop loop; loop.name = n.string();
        const std::string prefix = "loop__" + loop.name + "__";
        if (!r.contains(prefix + "response")) continue;
        loop.summary = &meta.at("loop_robustness").at(loop.name);
        loop.w = r.at(prefix + "frequencies").doubles();
        const auto v = r.at(prefix + "response").doubles();
        for (std::size_t k = 0; k + 1 < v.size(); k += 2) loop.l.emplace_back(v[k], v[k + 1]);
        const double alpha = loop.summary->at("minimum_return_difference").number();
        const auto given = loop.summary->at("label").string();  // loop_analysis names its own loops
        loop.label = (given.empty() ? describe(loop.name, *loop.summary) : plain(given)) + " (min|1+L| " + fmt(alpha) + ")";
        if (loop.name == "lqr_input") { loop.color = kBlue; loop.style = "solid"; }
        else if (loop.name == "kalman_output") { loop.color = kGold; loop.style = "solid"; }
        else if (loop.name == "lqg_input") { loop.color = kRed; loop.style = "solid"; }
        else if (loop.name == "lqg_output") { loop.color = kRed; loop.style = "dash"; }
        else if (loop.name.rfind("ltr_", 0) == 0) { loop.color = kGold; loop.style = "dash"; loop.opacity = 0.35 + 0.6 * double(++ltr) / double(std::max<std::size_t>(ltrCount, 1)); }
        else {
            const char* colors[] = {kBlue, kRed, kGold, "#1E8C5A", "#7A3FB0", kGrey};
            loop.color = colors[out.size() % 6]; loop.style = (out.size() / 6) % 2 ? "dash" : "solid";
        }
        out.push_back(std::move(loop));
    }
    return out;
}

// Loops are broken at the plant input unless named otherwise.
bool inputSide(const Loop& l) { return l.name.find("_output") == std::string::npos; }

Trace line(const std::string& label, const char* color, const std::string& style, double opacity = 1.0) {
    Trace t; t.label = label; t.color = color; t.lineStyle = style; t.opacity = opacity; return t;
}

Trace criticalPoint() {
    Trace t = line("-1", kGrey, "none"); t.marker = true; t.x = {-1.0}; t.y = {0.0}; return t;
}
Trace guaranteeDisk() {  // |1 + L| = 1: the LQR / Kalman loops never enter it
    Trace t = line("|1 + L| = 1 (LQR, Kalman guarantee)", kGrey, "dot");
    for (int k = 0; k <= 360; ++k) { const double a = 2 * kPi * k / 360; t.x.push_back(-1 + std::cos(a)); t.y.push_back(std::sin(a)); }
    return t;
}

// loop_analysis archives are drawn close to -1, where the stability question is.
Figure nyquistFigure(const std::vector<Loop>& all, bool input, double radius) {
    Figure f{input ? "nyquist_input" : "nyquist_output",
             std::string("Nyquist, loops broken at the plant ") + (input ? "input" : "output") +
             " (|L| > " + fmt(radius) + " not drawn; mirror image dotted)", "Re L(j omega)", "Im L(j omega)", true};
    f.traces.push_back(guaranteeDisk());
    for (const auto& loop : all) {
        if (inputSide(loop) != input) continue;
        Trace t = line(loop.label, loop.color.c_str(), loop.style, loop.opacity);
        Trace m = line("", loop.color.c_str(), "dot", 0.45 * loop.opacity);
        for (const auto& l : loop.l) {
            const bool keep = std::abs(l) <= radius;
            t.x.push_back(keep ? l.real() : kNaN); t.y.push_back(keep ? l.imag() : kNaN);
        }
        for (std::size_t k = loop.l.size(); k-- > 0;) {
            const auto l = std::conj(loop.l[k]);
            const bool keep = std::abs(l) <= radius;
            m.x.push_back(keep ? l.real() : kNaN); m.y.push_back(keep ? l.imag() : kNaN);
        }
        f.traces.push_back(std::move(t));
        if (!m.x.empty()) f.traces.push_back(std::move(m));
    }
    f.traces.push_back(criticalPoint());
    return f;
}

std::vector<double> log10w(const std::vector<double>& w) {
    std::vector<double> x;
    for (double v : w) x.push_back(v > 0 ? std::log10(v) : kNaN);
    return x;
}

std::vector<double> unwrap(const std::vector<Cx>& v) {
    std::vector<double> out; double prev = 0, offset = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        const double raw = std::arg(v[i]) * 180 / kPi;
        if (i) { double step = raw + offset - prev; while (step > 180) { offset -= 360; step -= 360; } while (step < -180) { offset += 360; step += 360; } }
        prev = raw + offset; out.push_back(prev);
    }
    return out;
}

double db(double v) { return 20.0 * std::log10(std::max(v, 1e-300)); }

Payload bodePlant(Payload p, const NpzRecord& r, const json::Value& meta) {
    if (!r.contains("bode_magnitude_db")) throw std::runtime_error("archive has no Bode data (rerun linear_systems with inputs and outputs)");
    const auto x = log10w(r.at("bode_frequencies").doubles());
    const auto& mag = r.at("bode_magnitude_db"); const auto& ph = r.at("bode_phase_deg");
    const std::size_t channels = mag.shape.size() > 1 ? mag.shape[1] : 1;
    const auto m = mag.doubles(), a = ph.doubles();
    const char* colors[] = {kBlue, kRed, kGold};
    Figure fm{"bode_magnitude", "Bode magnitude of the plant channels", "log10 omega (rad per model time unit)", "|G| (dB)", false};
    Figure fp{"bode_phase", "Bode phase of the plant channels (unwrapped)", "log10 omega (rad per model time unit)", "phase (deg)", false};
    const auto& names = meta.at("bode_channels").array();
    const auto& tfs = meta.at("transfer_functions").array();
    for (std::size_t c = 0; c < channels; ++c) {
        std::string label = c < names.size() ? plain(names[c].string()) : "channel " + std::to_string(c);
        if (c < tfs.size())
            label += ", gain " + fmt(tfs[c].at("gain").number()) + ", relative degree " + fmt(tfs[c].at("relative_degree").number());
        Trace tm = line(label, colors[c % 3], c < 3 ? "solid" : "dash"), tp = tm;
        tm.x = x; tp.x = x;
        for (std::size_t k = 0; k < x.size(); ++k) { tm.y.push_back(m[k * channels + c]); tp.y.push_back(a[k * channels + c]); }
        fm.traces.push_back(std::move(tm)); fp.traces.push_back(std::move(tp));
    }
    p.figures.push_back(std::move(fm)); p.figures.push_back(std::move(fp));
    p.columns = 1;
    return p;
}

Payload loopBode(Payload p, const std::vector<Loop>& all) {
    Figure fm{"loop_bode_magnitude", "Open-loop magnitude |L(j omega)|", "log10 omega (rad per model time unit)", "|L| (dB)", false};
    Figure fp{"loop_bode_phase", "Open-loop phase (unwrapped)", "log10 omega (rad per model time unit)", "phase (deg)", false};
    for (const auto& loop : all) {
        Trace tm = line(loop.label, loop.color.c_str(), loop.style, loop.opacity), tp = tm;
        tm.x = tp.x = log10w(loop.w);
        for (const auto& l : loop.l) tm.y.push_back(db(std::abs(l)));
        tp.y = unwrap(loop.l);
        fm.traces.push_back(std::move(tm)); fp.traces.push_back(std::move(tp));
    }
    p.figures.push_back(std::move(fm)); p.figures.push_back(std::move(fp));
    return p;
}

Payload sensitivity(Payload p, const std::vector<Loop>& all) {
    Figure fs{"sensitivity", "Sensitivity |S| = 1/|1 + L| (peak = 1 / min|1 + L|; 0 dB line = LQR guarantee)",
              "log10 omega (rad per model time unit)", "|S| (dB)", false};
    Figure ft{"complementary_sensitivity", "Complementary sensitivity |T| = |L / (1 + L)|",
              "log10 omega (rad per model time unit)", "|T| (dB)", false};
    for (const auto& loop : all) {
        Trace ts = line(loop.label, loop.color.c_str(), loop.style, loop.opacity), tt = ts;
        ts.x = tt.x = log10w(loop.w);
        for (const auto& l : loop.l) { ts.y.push_back(db(1.0 / std::abs(1.0 + l))); tt.y.push_back(db(std::abs(l / (1.0 + l)))); }
        fs.traces.push_back(std::move(ts)); ft.traces.push_back(std::move(tt));
    }
    p.figures.push_back(std::move(fs)); p.figures.push_back(std::move(ft));
    return p;
}

// |S|, |T|, |PS|, |CS| per loop; with several plant outputs PS and CS show the row-vector norm.
Payload gangOfFour(Payload p, const NpzRecord& r, const std::vector<Loop>& all) {
    const char* keys[] = {"sensitivity", "complementary_sensitivity", "load_sensitivity", "control_sensitivity"};
    const char* titles[] = {"|S| = |1 / (1 + L)|", "|T| = |L / (1 + L)|", "|PS|: input disturbance to outputs",
                            "|CS|: output noise to input"};
    for (int q = 0; q < 4; ++q) {
        Figure f{keys[q], titles[q], "log10 omega (rad per model time unit)", "gain (dB)", false};
        for (const auto& loop : all) {
            const std::string name = "loop__" + loop.name + "__" + keys[q];
            if (!r.contains(name)) continue;
            const auto& array = r.at(name);
            const std::size_t columns = array.shape.size() == 3 ? array.shape[1] : 1;
            const auto v = array.doubles();
            const auto shortLabel = plain(loop.summary->at("label").string(loop.name));
            Trace t = line(shortLabel, loop.color.c_str(), loop.style, loop.opacity);
            t.x = log10w(loop.w);
            for (std::size_t k = 0; k < loop.w.size(); ++k) {
                double sum = 0;
                for (std::size_t c = 0; c < 2 * columns; ++c) sum += v[2 * columns * k + c] * v[2 * columns * k + c];
                t.y.push_back(db(std::sqrt(sum)));
            }
            f.traces.push_back(std::move(t));
        }
        if (f.traces.empty()) throw std::runtime_error("archive has no gang-of-four data (use loop_analysis)");
        p.figures.push_back(std::move(f));
    }
    p.columns = 2;
    return p;
}

// One figure per loop: branches of 1 + k L = 0, open-loop poles (x), zeros (o) and the poles at k = 1.
Payload rootLocusFigures(Payload p, const NpzRecord& r, const std::vector<Loop>& all) {
    for (const auto& loop : all) {
        const std::string prefix = "loop__" + loop.name + "__";
        if (!r.contains(prefix + "root_locus_poles")) continue;
        const auto& array = r.at(prefix + "root_locus_poles");
        const std::size_t order = array.shape.size() == 3 ? array.shape[1] : 1;
        const auto v = array.doubles();
        const auto label = loop.summary->at("label").string(loop.name);
        Figure f{"root_locus_" + loop.name, "Root locus, " + plain(label), "Re s", "Im s", true};
        for (std::size_t b = 0; b < order; ++b) {
            Trace t = line(b ? "" : "branches, k = 0 upward", kBlue, "solid");
            for (std::size_t k = 0; k < array.shape[0]; ++k) {
                t.x.push_back(v[2 * (k * order + b)]); t.y.push_back(v[2 * (k * order + b) + 1]);
            }
            f.traces.push_back(std::move(t));
        }
        const auto points = [&](const char* key, const std::string& name, const char* color, const char* shape) {
            if (!r.contains(prefix + key)) return;
            const auto z = r.at(prefix + key).doubles();
            if (z.empty()) return;
            Trace t = line(name, color, "none"); t.marker = true; t.markerShape = shape;
            for (std::size_t k = 0; k + 1 < z.size(); k += 2) { t.x.push_back(z[k]); t.y.push_back(z[k + 1]); }
            f.traces.push_back(std::move(t));
        };
        points("open_loop_poles", "open-loop poles", kGrey, "cross");
        points("open_loop_zeros", "open-loop zeros", kGrey, "open-circle");
        points("closed_loop_poles", "closed loop, k = 1", kRed, "diamond");
        p.figures.push_back(std::move(f));
    }
    if (p.figures.empty()) throw std::runtime_error("archive has no root locus (use loop_analysis with a delay-free loop)");
    p.columns = p.figures.size() > 1 ? 2 : 1;
    return p;
}

// Reference step (output, input) and input-disturbance step (output, input), one trace per entry.
Payload stepResponses(Payload p, const NpzRecord& r, const json::Value& meta) {
    const char* keys[] = {"step_output", "step_input", "disturbance_output", "disturbance_input"};
    const char* titles[] = {"Unit reference step: output", "Unit reference step: plant input",
                            "Unit input disturbance: output", "Unit input disturbance: plant input"};
    const char* colors[] = {kBlue, kRed, kGold, "#1E8C5A", "#7A3FB0", kGrey};
    for (int q = 0; q < 4; ++q) {
        Figure f{keys[q], titles[q], "time", q % 2 ? "input u" : "output y", false};
        std::size_t k = 0;
        if (!meta.at("response_names").isNull())
            for (const auto& n : meta.at("response_names").array()) {
                const std::string prefix = "loop__" + n.string() + "__";
                if (!r.contains(prefix + keys[q])) continue;
                Trace t = line(plain(meta.at("loop_robustness").at(n.string()).at("label").string(n.string())),
                               colors[k % 6], (k / 6) % 2 ? "dash" : "solid");
                t.x = r.at(prefix + "step_time").doubles();
                t.y = r.at(prefix + keys[q]).doubles();
                f.traces.push_back(std::move(t));
                ++k;
            }
        if (f.traces.empty()) throw std::runtime_error("archive has no step responses (set loop_analysis step_responses)");
        p.figures.push_back(std::move(f));
    }
    p.columns = 2;
    return p;
}

}  // namespace

bool isClassicalLinearSystemsView(const std::string& view) {
    return view == "bode" || view == "nyquist" || view == "loop_bode" || view == "sensitivity"
        || view == "gang_of_four" || view == "root_locus" || view == "step_response";
}

Payload buildClassicalLinearSystemsPayload(const std::filesystem::path& source, const std::string& view,
                                           const NpzRecord& record, const json::Value& meta) {
    Payload p{source.u8string(), view, meta.at("label").string(source.stem().u8string()), 1};
    if (view == "bode") return bodePlant(std::move(p), record, meta);
    if (view == "step_response") return stepResponses(std::move(p), record, meta);
    if (meta.at("loop_names").array().empty())
        throw std::runtime_error("archive has no loop analysis (give linear_systems LQR and/or LQE weights with a single input)");
    const auto all = loops(record, meta);
    if (view == "nyquist") {
        const double radius = meta.at("response_names").isNull() ? kNyquistRadius : 3.0;
        p.figures.push_back(nyquistFigure(all, true, radius));
        if (std::any_of(all.begin(), all.end(), [](const Loop& l) { return !inputSide(l); }))
            p.figures.push_back(nyquistFigure(all, false, radius));
        p.columns = int(p.figures.size());
        return p;
    }
    if (view == "loop_bode") return loopBode(std::move(p), all);
    if (view == "sensitivity") return sensitivity(std::move(p), all);
    if (view == "gang_of_four") return gangOfFour(std::move(p), record, all);
    if (view == "root_locus") return rootLocusFigures(std::move(p), record, all);
    throw std::runtime_error("unknown classical linear-systems view: " + view);
}

}  // namespace dsl
