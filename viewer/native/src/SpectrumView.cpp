// The "spectrum" view (SpectrumView.hpp): any archive's Spectrum, whatever produced it.
#include "SpectrumView.hpp"
#include "dynsyslab_viewer/MathText.hpp"

#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>
#include <dynsyslab/core/Integrator.hpp>

#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "ComplexHeatmap.hpp"
#include "EigenfunctionPanel.hpp"
#include "SpectrumEigenfunctions.hpp"
#include "KromParentSpectrum.hpp"
#include "KromTraining.hpp"
#include "SpectrumPseudospectrum.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <deque>
#include <limits>
#include <mutex>
#include <numeric>
#include <regex>

namespace dsl {
namespace {
namespace c = dynsyslab::core;
constexpr double pi = 3.14159265358979323846;
constexpr double kDefaultStep = 0.01;   // the step of multipliers e^{lambda dt} when the spectrum has none of its own
// Regions are coloured by function space, the first in red (its boundary, such as Re lambda = nu/2, reads at once); the
// outermost point region is a pale neutral area. Fitted eigenvalues are blue and exact pairs black.
const char* regionColors[] = {"#D8242A", "#3E9B57", "#8E5CC2", "#D9921E", "#2A9D9A", "#7A7A7A"};
const char* regionFill = "#8FA8CC";
const char* fittedColor = "#1F5FBF";

// The plotted plane: lambda (continuous) or z = exp(lambda dt) (discrete).
struct Plane {
    bool discrete{};
    double dt{};
    std::complex<double> map(std::complex<double> lambda) const { return discrete ? std::exp(lambda * dt) : lambda; }
    // Every rate that lands on a display point (discrete: the logarithm's branches within the window of rates).
    std::vector<std::complex<double>> rates(std::complex<double> point, double imagReach) const {
        if (!discrete) return {point};
        std::vector<std::complex<double>> out;
        if (std::abs(point) == 0) return out;
        const auto base = std::log(point) / dt;
        const auto turns = int(std::ceil(imagReach * dt / (2 * pi))) + 1;
        for (int k = -turns; k <= turns; ++k) out.push_back(base + std::complex<double>(0, 2 * pi * k / dt));
        return out;
    }
};

Trace line(std::string label, const std::string& color, const std::string& style) {
    Trace t; t.label = std::move(label); t.color = color; t.lineStyle = style; return t;
}

// A region's statement about lambda as one about the multiplier mu = e^{lambda dt}: Re lambda (<, =, >) c becomes
// |mu| (<, =, >) e^{c dt} (1 when c is 0), and lambda = 0 becomes mu = 1. A statement of another form keeps lambda,
// prefixed by the map so its role is plain; a set given by its values (no lambda at all) is said to be of lambda.
std::string multiplierLabel(std::string label) {
    static const std::regex real(R"(\\mathrm\{Re\}\\,\\lambda\s*(<|>|=|\\le|\\ge)\s*(\S+))");
    static const std::regex zero(R"(\\lambda\s*=\s*0(?![.0-9]))");
    std::smatch m;
    while (std::regex_search(label, m, real)) {
        const auto c = m[2].str();
        const bool simple = std::all_of(c.begin(), c.end(), [](char x) { return std::isalnum(static_cast<unsigned char>(x)) || x == '.'; });
        const auto bound = c == "0" ? std::string("1") : "e^{" + (simple ? c : "(" + c + ")") + "\\Delta t}";
        label = m.prefix().str() + "|\\mu| " + m[1].str() + " " + bound + m.suffix().str();
    }
    label = std::regex_replace(label, zero, "\\mu = 1");
    if (label.find("\\lambda") != std::string::npos) return "\\mu = e^{\\lambda\\Delta t}:  " + label;
    // A set given by its values (a lattice i n omega + m kappa): those are rates; say so.
    if (label.find("\\mu") == std::string::npos) return "\\mu = e^{\\lambda\\Delta t},  \\lambda = " + label;
    return label;
}

// A fit's eigenvalues over a reference spectrum, those in the window `box` (x0, x1, y0, y1): bold blue crosses; when
// there are many (an H-DMD fit), small dots with its leading pair (the first listed, and its conjugate) as crosses. The
// leading eigenvalue and its residual go in the figure's note box.
void appendFitted(const c::Spectrum& own, const Plane& plane, std::array<double, 4> box, Figure& figure, Payload& payload) {
    const auto at = [&](std::size_t j) {
        return plane.discrete && own.sampleInterval() > 0 && std::abs(plane.dt - own.sampleInterval()) < 1e-12 * plane.dt
            ? own.discreteMultipliers()[j]
            : plane.map(own.sampleInterval() > 0 ? std::log(own.discreteMultipliers()[j]) / own.sampleInterval() : own.continuousRates().at(j));
    };
    const auto inside = [&](std::complex<double> z) { return z.real() >= box[0] && z.real() <= box[1] && z.imag() >= box[2] && z.imag() <= box[3]; };
    std::vector<std::size_t> shown;
    std::size_t outside = 0;
    for (std::size_t j = 0; j < own.size(); ++j) (inside(at(j)) ? shown.push_back(j) : void(++outside));
    const bool many = shown.size() > 30;
    std::vector<std::size_t> leading{0};   // the first listed and, for a pair, its conjugate
    for (std::size_t j = 1; j < own.size(); ++j)
        if (std::abs(at(j) - std::conj(at(0))) < 1e-9 * std::max(1.0, std::abs(at(0))) && std::abs(at(0).imag()) > 0) { leading.push_back(j); break; }
    Trace dots; dots.label = "Fitted eigenvalues"; dots.color = fittedColor; dots.marker = true; dots.opacity = 0.55; dots.lineStyle = "none";
    Trace crosses; crosses.label = many ? "Leading fitted pair" : "Fitted eigenvalues"; crosses.color = fittedColor; crosses.marker = true;
    crosses.markerShape = "large-cross"; crosses.lineStyle = "none";
    for (const auto j : shown) {
        const auto z = at(j);
        auto& t = !many || std::find(leading.begin(), leading.end(), j) != leading.end() ? crosses : dots;
        t.x.push_back(z.real()); t.y.push_back(z.imag());
        t.selectionIds.push_back(int(payload.spectralChoices.size()));
        payload.spectralChoices.push_back({payload.source, j, {}, 0});
    }
    if (!dots.x.empty()) figure.traces.push_back(std::move(dots));
    if (!crosses.x.empty()) figure.traces.push_back(std::move(crosses));
    if (outside) payload.warnings.push_back(std::to_string(outside) + " fitted eigenvalues lie outside the window and are not drawn.");
    // The note: the non-constant eigenvalue of least residual, else the leading one (upper half plane), and its residual.
    std::size_t lead = leading[0];
    for (const auto j : leading) if (at(j).imag() > at(lead).imag()) lead = j;
    bool least = false;
    if (own.hasResiduals()) {
        const std::complex<double> constant = plane.discrete ? 1.0 : 0.0;
        double best = INFINITY;
        for (std::size_t j = 0; j < own.size(); ++j)
            if (const auto& r = own.residual(j); r && r->value < best && at(j).imag() >= 0 && std::abs(at(j) - constant) > 1e-6) { best = r->value; lead = j; least = true; }
    }
    const auto z = at(lead);
    char text[160];
    if (plane.discrete) std::snprintf(text, sizeof text, "%s\\mu = %.5f %s %.5f\\,i", least ? "lowest-residual non-constant:  " : "fitted ", z.real(), z.imag() < 0 ? "−" : "+", std::abs(z.imag()));
    else std::snprintf(text, sizeof text, "%s\\lambda = %.4g %s %.4g\\,i", least ? "lowest-residual non-constant:  " : "fitted ", z.real(), z.imag() < 0 ? "−" : "+", std::abs(z.imag()));
    std::string note = text;
    if (const auto& r = own.residual(lead)) { std::snprintf(text, sizeof text, ",  residual %.3g", r->value); note += text; }
    figure.notes.push_back(note);
}

}  // namespace

Payload buildSpectrumPayload(const std::filesystem::path& source, const KromWorkspaceOptions& options) {
    // `own`: the source's spectrum, whose pseudospectrum, eigenfunctions and (beside a reference) eigenvalues are drawn.
    // `spectrum`: the one whose regions, lattices and pairs are drawn: the reference when given (a system's known spectrum
    // from a library load), else the source's own.
    const auto own = loadSpectrum(source);
    const auto spectrum = options.referenceSpectrum.empty() ? own : loadSpectrum(options.referenceSpectrum);
    const bool referenced = !options.referenceSpectrum.empty();
    Payload payload{source.u8string(), "spectrum", source.stem().u8string(), 1};
    Plane plane;
    plane.dt = options.deltaT > 0 ? options.deltaT : own.sampleInterval() > 0 ? own.sampleInterval() : spectrum.sampleInterval();
    // Multipliers are the default, over the spectrum's own step or, for rates known in closed form, over kDefaultStep. A
    // pseudospectrum computed in rates keeps its plane.
    const bool ratesComputed = own.pseudospectrum() && !own.pseudospectrum()->empty() && !(own.sampleInterval() > 0);
    plane.discrete = options.timeDomain == "discrete" || (options.timeDomain.empty() && !ratesComputed);
    if (!(plane.dt > 0)) plane.dt = kDefaultStep;
    if (options.timeDomain != "" && options.timeDomain != "continuous" && options.timeDomain != "discrete")
        throw std::invalid_argument("time-domain must be continuous or discrete");
    std::vector<std::complex<double>> rates;
    if (spectrum.hasContinuousRates()) rates = spectrum.continuousRates();
    else if (!plane.discrete) throw std::invalid_argument("This spectrum has no continuous rates; view it in discrete time");
    // Lattice points sum_j n_j lambda_j up to the requested order.
    struct LatticePoint { std::vector<std::size_t> exponents; std::complex<double> rate; std::size_t lattice; };
    std::vector<LatticePoint> lattice;
    // A lattice of g generators has (order + g choose g) members: the order is lowered until they can be drawn.
    auto latticeOrder = std::max<std::size_t>(1, options.latticeOrder);
    const auto members = [&](std::size_t order) {
        double total = 0;
        for (const auto& L : spectrum.lattices()) {
            double count = 1;
            for (std::size_t g = 1; g <= L.generators.size(); ++g) count *= double(order + g) / double(g);
            total += count;
        }
        return total;
    };
    while (latticeOrder > 1 && members(latticeOrder) > 20000) --latticeOrder;
    if (!spectrum.lattices().empty() && latticeOrder < options.latticeOrder)
        payload.warnings.push_back("The lattice is drawn to order " + std::to_string(latticeOrder) + ": a higher one has more than 20000 members");
    for (std::size_t l = 0; l < spectrum.lattices().size(); ++l) {
        const auto& L = spectrum.lattices()[l];
        for (const auto& n : L.exponents(latticeOrder)) lattice.push_back({n, spectrum.latticeRate(L, n), l});
    }
    // The window: the pairs, the lattice points and the regions' finite bounds (continuous); the unit disc and beyond (discrete).
    double xLow = 0, xHigh = 0, yReach = 1;
    for (const auto r : rates) { xLow = std::min(xLow, r.real()); xHigh = std::max(xHigh, r.real()); yReach = std::max(yReach, std::abs(r.imag())); }
    for (const auto& p : lattice) { xLow = std::min(xLow, p.rate.real()); xHigh = std::max(xHigh, p.rate.real()); yReach = std::max(yReach, std::abs(p.rate.imag())); }
    for (const auto& region : spectrum.regions())
        for (const auto& piece : region.pieces) {
            for (const double v : {piece.realLow, piece.realHigh}) if (std::isfinite(v)) { xLow = std::min(xLow, v); xHigh = std::max(xHigh, v); }
            for (const double v : {piece.imagLow, piece.imagHigh}) if (std::isfinite(v)) yReach = std::max(yReach, std::abs(v));
        }
    const double width = std::max(xHigh - xLow, 0.02 * yReach);
    xLow -= 0.25 * width; xHigh += 0.25 * width; yReach *= 1.15;
    double reach = 1.0;   // discrete: the largest |z| shown
    if (plane.discrete) {
        for (const auto r : rates) reach = std::max(reach, std::abs(plane.map(r)));
        for (const auto& region : spectrum.regions())
            for (const auto& piece : region.pieces) if (std::isfinite(piece.realHigh)) reach = std::max(reach, std::exp(piece.realHigh * plane.dt));
        reach *= 1.2;
    }
    // Multipliers of a short step crowd near 1: the plot opens on them, not on the whole circle (a double click resets). The
    // box is square; its scales differ.
    std::optional<std::array<double, 4>> focus;
    if (plane.discrete) {
        double low = 1, high = 1, side = 0;
        const auto include = [&](std::complex<double> rate) {
            const auto z = plane.map(rate);
            low = std::min(low, z.real()); high = std::max(high, z.real()); side = std::max(side, std::abs(z.imag()));
        };
        for (const auto r : rates) include(r);
        for (const auto& p : lattice) include(p.rate);
        if (high - low < 0.4 && side < 0.5 && low > 0) {
            const double width = std::max({1.25 * (high - low), 0.8 * side, 0.004}), half = std::max(1.08 * side, 0.5 * width);
            focus = {high - 0.9 * width, high + 0.1 * width, -half, half};
        }
    }
    const double x0 = plane.discrete ? -reach : xLow, x1 = plane.discrete ? reach : xHigh;
    const double y0 = plane.discrete ? -reach : -yReach, y1 = plane.discrete ? reach : yReach;

    // "<system> spectrum (continuous time)", the system's short name when the spectrum belongs to one.
    std::string system;
    try {
        if (c::dataObjectKind(c::readNpz(source).metadataJson()) == c::object_kind::krom) {
            const auto id = c::loadKoopmanModel(source).systemConfiguration().identifier;
            for (const auto& d : c::systemCatalog())
                if (d.identifier == id) system = d.shortLabel.empty() ? d.label : d.shortLabel;
        }
    } catch (const std::exception&) {}
    // Known in closed form (a library load, or the reference), not computed from data: its pairs are exact, and with a lattice
    // so is the pseudospectrum on the span of the lattice's eigenfunctions.
    const bool exact = referenced || !spectrum.regions().empty() || !spectrum.lattices().empty();
    const bool computed = own.pseudospectrum() && !own.pseudospectrum()->empty(), analytic = !computed && !referenced && exact && rates.size();
    const bool shade = (computed || analytic) && options.pseudospectrum.value_or(computed);
    const auto title = (system.empty() ? std::string{} : system + " ") + (shade ? system.empty() ? "Pseudospectrum" : "pseudospectrum" : "Koopman spectrum")
                     + (plane.discrete ? ",  \\Delta t = " + shortNumber(plane.dt) : "");
    Figure figure{"spectrum", title,
                  plane.discrete ? "\\mathrm{Re}\\,\\mu" : "\\mathrm{Re}\\,\\lambda", plane.discrete ? "\\mathrm{Im}\\,\\mu" : "\\mathrm{Im}\\,\\lambda",
                  false};   // not square: the plot takes the card's width, the legend sits below it in columns
    figure.automaticInset = false;
    double shownX0 = x0, shownX1 = x1, shownY0 = y0, shownY1 = y1;   // the window and the pseudospectrum's grid
    // The pseudospectrum beneath everything, in banded viridis (SpectrumPseudospectrum.hpp); regions then show as edges only.
    bool shaded = false;
    if (shade) {
        std::string why;
        std::optional<Trace> t;
        if (computed) t = pseudospectrumTrace(own, plane.discrete, plane.dt, why);
        else {
            std::vector<std::complex<double>> values;
            for (const auto r : rates) values.push_back(plane.map(r));
            for (const auto& p : lattice) values.push_back(plane.map(p.rate));
            t = exactPseudospectrumTrace(std::move(values), focus.value_or(std::array<double, 4>{x0, x1, y0, y1}));
        }
        if (t) {
            shownX0 = std::min(shownX0, t->x.front()); shownX1 = std::max(shownX1, t->x.back());
            shownY0 = std::min(shownY0, t->y.front()); shownY1 = std::max(shownY1, t->y.back());
            figure.colorLabel = "\\log_{10} smallest residual (pseudospectrum)";
            figure.traces.push_back(std::move(*t));
            figure.traces.push_back(pseudospectrumContourKey());
            shaded = true;
        } else payload.warnings.push_back(why);
    }
    figure.legendPlacement = "bottom";
    figure.legendColumns = 2;   // as with the pseudospectrum, so the plot keeps its size when that is turned off
    if (focus) { figure.focusX = {(*focus)[0], (*focus)[1]}; figure.focusY = {(*focus)[2], (*focus)[3]}; }
    if (plane.discrete) {
        auto circle = line("Unit circle", "#777777", "dash");
        for (int i = 0; i <= 360; ++i) { circle.x.push_back(std::cos(2 * pi * i / 360)); circle.y.push_back(std::sin(2 * pi * i / 360)); }
        figure.traces.push_back(std::move(circle));
    } else {
        auto axis = line("Imaginary axis", "#777777", "dash");
        axis.x = {0, 0}; axis.y = {y0, y1};
        figure.traces.push_back(std::move(axis));
    }
    // Regions: the first function space's point region as a pale hatched area in a heavy edge, and the continuous ones as
    // solid lines, one colour per function space. Another space's point region (C0 inside L2) would cover both; it is listed
    // with the payload's messages. Over a pseudospectrum, whose contours are red too, none is drawn.
    bool filled = false;
    std::vector<std::string> spaces;
    for (const auto& region : spectrum.regions())
        if (std::find(spaces.begin(), spaces.end(), region.functionSpace) == spaces.end()) spaces.push_back(region.functionSpace);
    for (std::size_t r = 0; r < spectrum.regions().size(); ++r) {
        const auto& region = spectrum.regions()[r];
        const auto spaceIndex = std::size_t(std::find(spaces.begin(), spaces.end(), region.functionSpace) - spaces.begin());
        const auto color = regionColors[spaceIndex % 6];
        const bool point = region.part == c::region_part::point;
        if (shaded || (point && spaceIndex > 0)) continue;
        // Short: the space up to its qualifiers, and the description up to its comment.
        const auto space = region.functionSpace.substr(0, std::min({region.functionSpace.find(" ("), region.functionSpace.find(" of "), region.functionSpace.find(" on "), region.functionSpace.find(" with ")}));
        const auto what = region.description.substr(0, std::min(region.description.find(':'), region.description.find(" (")));
        // TeX labels when the region has them (the catalogue's "label", "space_label").
        const auto name = (region.spaceLabel.empty() ? space : region.spaceLabel) + (point ? " eigenvalues:  " : " continuous:  ")
                        + (region.label.empty() ? what : plane.discrete ? multiplierLabel(region.label) : region.label);
        // A point region (every point an eigenvalue) is a pale solid area when nothing covers the plane; each piece, a
        // rectangle in lambda, is outlined through the map (a disc or annulus in mu).
        Trace fill; fill.label = name; fill.color = regionFill; fill.opacity = 0.22; fill.lineStyle = "none"; fill.fillArea = true; fill.hatched = true;
        const auto clip = [&](double v, double lo, double hi) { return std::clamp(v, lo, hi); };
        const double realFloor = plane.discrete ? std::log(1e-3) / plane.dt : x0, realCeiling = plane.discrete ? std::log(reach) / plane.dt : x1;
        const double reachImag = plane.discrete ? pi / plane.dt : yReach;
        if (point && !filled)
            for (const auto& piece : region.pieces) {
                if (piece.realLow == piece.realHigh || piece.imagLow == piece.imagHigh) continue;   // a point or a line: nothing to fill
                const double rl = clip(piece.realLow, realFloor, realCeiling), rh = clip(piece.realHigh, realFloor, realCeiling);
                const double il = clip(piece.imagLow, -reachImag, reachImag), ih = clip(piece.imagHigh, -reachImag, reachImag);
                const std::complex<double> corner[5] = {{rl, il}, {rh, il}, {rh, ih}, {rl, ih}, {rl, il}};
                for (int s = 0; s < 4; ++s)
                    for (int k = 0; k < 240; ++k) {
                        const auto z = plane.map(corner[s] + (corner[s + 1] - corner[s]) * (k / 240.0));
                        fill.x.push_back(z.real()); fill.y.push_back(z.imag());
                    }
            }
        bool drawn = false;
        for (const auto& piece : region.pieces) {
            const double rl = clip(piece.realLow, realFloor, realCeiling), rh = clip(piece.realHigh, realFloor, realCeiling);
            const double il = clip(piece.imagLow, -reachImag, reachImag), ih = clip(piece.imagHigh, -reachImag, reachImag);
            const auto edge = [&](std::complex<double> a, std::complex<double> b, const std::string& label, const std::string& style) {
                auto t = line(label, color, style);
                t.lineWidthPoints = 2.2;
                for (int k = 0; k <= 240; ++k) { const auto z = plane.map(a + (b - a) * (k / 240.0)); t.x.push_back(z.real()); t.y.push_back(z.imag()); }
                figure.traces.push_back(std::move(t));
            };
            if (piece.realLow == piece.realHigh && piece.imagLow == piece.imagHigh) {   // one point
                const auto z = plane.map({piece.realLow, piece.imagLow});
                Trace t; t.label = drawn || !fill.x.empty() ? std::string{} : name; t.color = color; t.marker = true; t.markerShape = "open-circle"; t.lineStyle = "none"; t.x = {z.real()}; t.y = {z.imag()};
                figure.traces.push_back(std::move(t)); drawn = true; continue;
            }
            // The region's name goes on the first edge drawn (a half plane has only one), unless its area carries it.
            std::string pending = drawn || (point && !fill.x.empty()) ? std::string{} : name;
            const auto take = [&] { auto label = std::move(pending); pending.clear(); return label; };
            const auto style = "solid";
            if (std::isfinite(piece.realLow) || piece.realLow == piece.realHigh) edge({rl, il}, {rl, ih}, take(), style);
            if (std::isfinite(piece.realHigh) && piece.realHigh != piece.realLow) edge({rh, il}, {rh, ih}, take(), style);
            if (std::isfinite(piece.imagLow) && piece.imagLow != piece.imagHigh) edge({rl, il}, {rh, il}, take(), style);
            if (std::isfinite(piece.imagHigh) && piece.imagLow != piece.imagHigh) edge({rl, ih}, {rh, ih}, take(), style);
            drawn = true;
        }
        if (point && !fill.x.empty()) { figure.traces.insert(figure.traces.begin(), std::move(fill)); filled = true; }   // beneath everything
    }
    // Bands with a grid: their points on the support.
    for (const auto& band : spectrum.bands()) {
        if (band.grid.empty()) continue;
        auto t = line("band " + band.name, "#e9ba51", "solid");
        for (const double p : band.grid) {
            const auto lambda = band.support == c::band_support::imaginaryAxis ? std::complex<double>(0, p) : std::log(std::polar(1.0, p)) / (plane.dt > 0 ? plane.dt : 1.0);
            const auto z = band.support == c::band_support::unitCircle && plane.discrete ? std::polar(1.0, p) : plane.map(lambda);
            t.x.push_back(z.real()); t.y.push_back(z.imag());
        }
        figure.traces.push_back(std::move(t));
    }
    // Every eigenvalue drawn below is selectable: what each stands for is in payload.spectralChoices.
    const auto shownSource = referenced ? options.referenceSpectrum.u8string() : source.u8string();
    if (!referenced) {   // the eigenvalues left in the K-ROM this one was extracted from
        std::vector<std::complex<double>> own;
        for (const auto r : rates) own.push_back(plane.map(r));
        try {
            auto left = parentEigenvalues(json::parse(c::readNpz(source).metadataJson()), own, [&](const std::filesystem::path& parent) {
                std::vector<std::complex<double>> out;
                for (const auto r : loadSpectrum(parent).continuousRates()) out.push_back(plane.map(r));
                return out;
            });
            if (!left.x.empty()) figure.traces.push_back(std::move(left));
        } catch (const std::exception&) {}
    }
    // Lattice points (smooth eigenfunctions), then the pairs.
    for (std::size_t l = 0; l < spectrum.lattices().size(); ++l) {
        const auto& space = spectrum.lattices()[l].functionSpace;
        const auto& L = spectrum.lattices()[l];
        std::string sum;
        for (std::size_t g = 0; g < L.generators.size(); ++g) {   // n0 lambda0 + n1 lambda1; in multipliers mu0^n0 mu1^n1
            const auto n = std::to_string(g), id = std::to_string(L.generators[g]);
            sum += plane.discrete ? std::string(g ? "\\," : "") + "\\mu_{" + id + "}^{n_{" + n + "}}"
                                  : std::string(g ? " + " : "") + "n_{" + n + "}\\lambda_{" + id + "}";
        }
        Trace t; t.label = "Other exact " + (L.spaceLabel.empty() ? space.substr(0, space.find(" (")) : L.spaceLabel) + " lattice modes " + sum
                         + ",  \\Sigma n \\leq " + std::to_string(latticeOrder);
        t.color = "#111111"; t.marker = true; t.markerShape = "open-circle"; t.lineStyle = "none";
        for (const auto& p : lattice) if (p.lattice == l) {
            const auto z = plane.map(p.rate);
            t.x.push_back(z.real()); t.y.push_back(z.imag());
            const auto order = std::accumulate(p.exponents.begin(), p.exponents.end(), std::size_t{0});
            t.selectionIds.push_back(order ? int(payload.spectralChoices.size()) : -1);   // the constant function is no choice
            if (!order) continue;
            SpectralChoice choice{shownSource, 0, p.exponents, l};
            if (order == 1) {   // a generator is the pair itself
                const auto g = std::size_t(std::find(p.exponents.begin(), p.exponents.end(), std::size_t{1}) - p.exponents.begin());
                if (const auto mode = spectrum.modeIndex(L.generators.at(g))) choice = {shownSource, *mode, {}, 0};
            }
            payload.spectralChoices.push_back(std::move(choice));
        }
        if (!t.x.empty()) figure.traces.push_back(std::move(t));
    }
    // Exact pairs are black stars; a fit's eigenvalues blue crosses.
    if (exact && spectrum.size()) {
        Trace t; t.color = "#111111"; t.marker = true; t.markerShape = "star"; t.lineStyle = "none";
        std::string names;
        for (std::size_t j = 0; j < spectrum.size(); ++j) {
            const auto z = !plane.discrete ? rates.at(j) : spectrum.sampleInterval() > 0 && std::abs(plane.dt - spectrum.sampleInterval()) < 1e-12 * plane.dt
                ? spectrum.discreteMultipliers()[j] : plane.map(rates.at(j));
            t.x.push_back(z.real()); t.y.push_back(z.imag());
            t.selectionIds.push_back(int(payload.spectralChoices.size()));
            payload.spectralChoices.push_back({shownSource, j, {}, 0});
            if (j < 4) names += (j ? ", " : "") + std::string(plane.discrete ? "\\mu_{" : "\\lambda_{") + std::to_string(spectrum.modeId(j)) + "}";
        }
        const bool pair = spectrum.size() == 2 && !spectrum.lattices().empty() && std::abs(rates.at(0) - std::conj(rates.at(1))) < 1e-9 * std::abs(rates.at(0));
        t.label = (pair ? "Exact principal pair " : "Exact eigenvalues ") + names + (spectrum.size() > 4 ? ", ..." : "");
        figure.traces.push_back(std::move(t));
    }
    if (referenced && own.size()) appendFitted(own, plane, {shownX0, shownX1, shownY0, shownY1}, figure, payload);
    else if (!exact && own.size()) appendFitted(own, plane, {-INFINITY, INFINITY, -INFINITY, INFINITY}, figure, payload);
    // The eigenvalues a K-ROM keeps (the pair used for control): small diamonds above everything.
    if (!options.keptSpectrum.empty()) {
        const auto kept = loadSpectrum(options.keptSpectrum);
        Trace t; t.label = "Kept by the K-ROM"; t.color = "#D2691E"; t.marker = true; t.markerShape = "diamond"; t.lineStyle = "none";
        for (std::size_t j = 0; j < kept.size(); ++j) {
            const auto z = plane.map(kept.sampleInterval() > 0
                ? std::log(kept.discreteMultipliers()[j]) / kept.sampleInterval() : kept.continuousRates().at(j));
            t.x.push_back(z.real()); t.y.push_back(z.imag());
        }
        // The note then describes the kept pair (upper half plane), not the fit's first listed eigenvalue; its
        // residual is the fit's, at the nearest fitted eigenvalue.
        if (!t.x.empty()) {
            std::size_t up = 0;
            for (std::size_t j = 1; j < t.y.size(); ++j) if (t.y[j] > t.y[up]) up = j;
            const std::complex<double> z{t.x[up], t.y[up]};
            char text[160];
            std::snprintf(text, sizeof text, "kept by the K-ROM: %s = %.5f %s %.5f\\,i", plane.discrete ? "\\mu" : "\\lambda",
                          z.real(), z.imag() < 0 ? "−" : "+", std::abs(z.imag()));
            std::string note = text;
            for (std::size_t j = 0; j < own.size(); ++j) {
                const auto w = plane.map(own.sampleInterval() > 0
                    ? std::log(own.discreteMultipliers()[j]) / own.sampleInterval() : own.continuousRates().at(j));
                if (std::abs(w - z) < 1e-8 * std::max(1.0, std::abs(z)) && own.residual(j)) {
                    std::snprintf(text, sizeof text, ",  residual %.3g", own.residual(j)->value);
                    note += text;
                    break;
                }
            }
            if (referenced) figure.notes.assign(1, note);
        }
        figure.traces.push_back(std::move(t));
    }
    payload.figures.push_back(std::move(figure));
    payload.eigenpairView.emplace();
    payload.eigenpairView->discrete = plane.discrete; payload.eigenpairView->deltaT = plane.dt;
    payload.eigenpairView->latticeOrder = spectrum.lattices().empty() ? 0 : latticeOrder;
    payload.eigenpairView->hasContinuous = spectrum.hasContinuousRates(); payload.eigenpairView->hasDiscrete = true;
    payload.eigenpairView->hasPseudospectrum = computed || analytic; payload.eigenpairView->pseudospectrum = shaded;
    payload.eigenpairView->pseudospectrumNote = computed ? "The smallest residual at each point, as the method computed it: " + own.pseudospectrum()->definition
        : analytic ? "The exact pseudospectrum on the span of the eigenfunctions drawn, where they are orthonormal: the distance to the nearest eigenvalue"
        : "Not available: the method that made this spectrum computed none (ResDMD with a residual grid does), and its eigenvalues are not known in closed form";
    describeMeasures("select an eigenvalue", *payload.eigenpairView);
    payload.eigenpairView->measure = options.measure;   // kept while nothing is selected
    if (options.eigenpairs) {
        payload.layout = "eigenpairs";
        payload.complexDisplay = options.complexDisplay;
        // An id stands for another eigenvalue once the lattice order changed: `chosen` says which one was meant.
        const auto same = [](const SpectralChoice& a, const SpectralChoice& b) {
            return a.source == b.source && a.mode == b.mode && a.exponents == b.exponents && a.lattice == b.lattice;
        };
        const auto& choices = payload.spectralChoices;
        for (std::size_t k = 0; k < options.selection.size(); ++k) {
            auto id = options.selection[k];
            if (k < options.chosen.size() && !(id < choices.size() && same(choices[id], options.chosen[k])))
                id = std::size_t(std::find_if(choices.begin(), choices.end(), [&](const auto& c) { return same(c, options.chosen[k]); }) - choices.begin());
            if (id < choices.size()) payload.selectedModes.push_back(id);
        }
        const auto chosen = [&](int id) { return id >= 0 && std::find(payload.selectedModes.begin(), payload.selectedModes.end(), std::size_t(id)) != payload.selectedModes.end(); };
        for (auto& t : payload.figures.front().traces) {
            t.selected = chosen(t.selectionId);
            t.selectedPoints.clear();
            for (std::size_t k = 0; k < t.selectionIds.size(); ++k) {
                const int id = t.selectionIds[k];
                t.selectedPoints.push_back(chosen(id));
                if (!t.selectedPoints.back() || !payload.spectralChoices[std::size_t(id)].exponents.empty()) continue;
                const auto& of = payload.spectralChoices[std::size_t(id)].source == shownSource ? spectrum : own;
                payload.figures.front().annotations.push_back({t.x[k], t.y[k], (plane.discrete ? "\\mu_{" : "\\lambda_{") + std::to_string(of.modeId(payload.spectralChoices[std::size_t(id)].mode)) + "}"});
            }
        }
        appendEigenpairs(payload.selectedModes, options, payload);
        shareColorKey(payload);
    } else appendEigenfunctions(source, own, options, payload);
    // Each figure on its own page: the plane, then every eigenfunction field.
    for (std::size_t k = 0; k < payload.figures.size(); ++k) payload.figures[k].dashboardPage = int(k);
    payload.figures.front().gridSpan = 2;
    for (const auto& region : spectrum.regions())
        payload.warnings.push_back(region.name + ": " + region.description + " [" + region.functionSpace
                                   + (region.multiplicity.empty() ? "" : "; multiplicity " + region.multiplicity) + "]");
    return payload;
}

}  // namespace dsl
