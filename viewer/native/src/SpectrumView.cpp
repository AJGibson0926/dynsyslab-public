// The "spectrum" view (SpectrumView.hpp): any archive's Spectrum, whatever produced it.
#include "SpectrumView.hpp"

#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/Integrator.hpp>

#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "KromTraining.hpp"
#include "SpectrumPseudospectrum.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <limits>
#include <regex>

namespace dsl {
namespace {
namespace c = dynsyslab::core;
constexpr double pi = 3.14159265358979323846;
// Regions are coloured by function space, the first in red (its boundary, such as Re lambda = nu/2, reads at once); the
// outermost point region is a pale neutral area. Fitted eigenvalues are blue and exact pairs black.
const char* regionColors[] = {"#D8242A", "#3E9B57", "#8E5CC2", "#D9921E", "#2A9D9A", "#7A7A7A"};
const char* regionFill = "#8FA8CC";
const char* fittedColor = "#1F5FBF";
const char* pairColors[] = {"#3bbfb8", "#e8745b", "#4e8bdd", "#b384e0", "#e9ba51", "#64be7a"};

c::Spectrum loadSpectrum(const std::filesystem::path& source) {
    const auto archive = c::readNpz(source);
    if (c::dataObjectKind(archive.metadataJson()) == c::object_kind::krom) return c::loadKoopmanModel(source).spectrum();
    if (!c::hasSpectrumArrays(archive)) throw std::invalid_argument("This archive holds no spectrum");
    return c::readSpectrumArrays(archive);
}

std::string number(double v) {
    char text[32];
    std::snprintf(text, sizeof text, "%.4g", v);
    return text;
}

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

// Pairs (options.modes) and lattice members (options.latticeFunctions) as complex fields on a box of the state. A lattice
// member is the product of its generators' eigenfunctions, psi = prod_j psi_j^{n_j}, with eigenvalue sum_j n_j lambda_j.
void appendEigenfunctions(const std::filesystem::path& source, const c::Spectrum& spectrum, const KromWorkspaceOptions& options, Payload& payload) {
    const bool pairs = options.modes && !options.modes->empty();
    if (!pairs && !options.allModes && options.latticeFunctions.empty()) return;
    const auto archive = composedKrom(source, c::readNpz(source));
    if (c::dataObjectKind(archive.metadataJson()) != c::object_kind::krom)
        throw std::invalid_argument("Eigenfunctions are drawn from a K-ROM; this spectrum archive holds none");
    const auto metadata = json::parse(archive.metadataJson());
    const auto model = loadKromEigenfunctions(source, archive, metadata);
    if (model.stateDimension() != 2 || model.requiresExternalCoordinates())
        throw std::invalid_argument("Eigenfunction fields need a K-ROM of a two-state system");
    std::vector<double> box = options.domain;
    if (box.size() == 2) {
        // Only the first axis given: the second spans what the free dynamics spend most of their time in. Runs start at rest at
        // its ends and its middle and last two periods of the fastest pair (or 20 time units). The box holds half the time the
        // runs spend, rounded up to 1, 2 or 5 times a power of ten: brief excursions (a bubble's collapse) do not set it.
        if (model.systemConfiguration().identifier.empty())
            throw std::invalid_argument("A first-axis domain needs the K-ROM's system to find the second axis; give x0:x1,y0:y1");
        auto plant = c::createSystem(model.systemConfiguration());
        double period = 20;
        for (const auto rate : spectrum.continuousRates()) if (std::abs(rate.imag()) > 0) period = std::min(period, 4 * 3.14159265358979 / std::abs(rate.imag()));
        c::IntegrationOptions run;
        run.finalTime = period; run.outputStep = period / 400; run.method = c::IntegrationMethod::dormandPrince45;
        run.relativeTolerance = 1e-8; run.absoluteTolerance = 1e-10; run.truncateOnFailure = true;
        const std::vector<double> starts{box[0], 0, 0.5 * (box[0] + box[1]), 0, box[1], 0};
        const auto solved = c::integrate(*plant, starts, 3, run);
        std::vector<double> speeds;
        for (std::size_t k = 0; k + 1 < solved.values.size(); k += 2)
            if (std::isfinite(solved.values[k + 1])) speeds.push_back(std::abs(solved.values[k + 1]));
        if (speeds.empty()) throw std::invalid_argument("The free runs from the first axis reach no range of the second; give x0:x1,y0:y1");
        std::nth_element(speeds.begin(), speeds.begin() + speeds.size() / 2, speeds.end());
        const double held = speeds[speeds.size() / 2];
        if (!(held > 0)) throw std::invalid_argument("The free runs from the first axis stay at rest; give x0:x1,y0:y1");
        const double decade = std::pow(10.0, std::floor(std::log10(held)));
        const double reach = (held <= decade ? 1 : held <= 2 * decade ? 2 : held <= 5 * decade ? 5 : 10) * decade;
        box = {box[0], box[1], -reach, reach};
    }
    if (box.empty()) {   // the training states, padded
        const auto training = readKromTraining(source, archive, metadata, model);
        const auto states = training.states.doubles();
        box = {INFINITY, -INFINITY, INFINITY, -INFINITY};
        for (std::size_t k = 0; k + 1 < states.size(); k += 2) {
            box[0] = std::min(box[0], states[k]); box[1] = std::max(box[1], states[k]);
            box[2] = std::min(box[2], states[k + 1]); box[3] = std::max(box[3], states[k + 1]);
        }
        if (!(box[1] > box[0]) || !(box[3] > box[2])) throw std::invalid_argument("Give --domain x0:x1,y0:y1 for the eigenfunction fields");
        const double px = 0.06 * (box[1] - box[0]), py = 0.06 * (box[3] - box[2]);
        box = {box[0] - px, box[1] + px, box[2] - py, box[3] + py};
    }
    if (box.size() != 4 || !(box[1] > box[0]) || !(box[3] > box[2])) throw std::invalid_argument("domain is x0:x1 or x0:x1,y0:y1 with x0 < x1, y0 < y1");
    struct Wanted { std::string name; std::complex<double> rate; std::vector<std::pair<std::size_t, std::size_t>> factors; };  // (position, power)
    std::vector<Wanted> wanted;
    std::vector<std::size_t> modes = options.modes.value_or(std::vector<std::size_t>{});
    if (options.allModes) { modes.clear(); for (std::size_t j = 0; j < spectrum.size(); ++j) modes.push_back(j); }
    for (const auto j : modes) {
        if (j >= spectrum.size()) throw std::out_of_range("A mode index is outside the spectrum");
        wanted.push_back({"\\psi_{" + std::to_string(spectrum.modeId(j)) + "}", spectrum.continuousRates().at(j), {{j, 1}}});
    }
    if (!options.latticeFunctions.empty()) {
        if (spectrum.lattices().empty()) throw std::invalid_argument("This spectrum has no lattice");
        const auto& lattice = spectrum.lattices().front();
        for (const auto& n : options.latticeFunctions) {
            if (n.size() != lattice.generators.size())
                throw std::invalid_argument("Give one exponent per lattice generator (" + std::to_string(lattice.generators.size()) + ")");
            Wanted w{"", spectrum.latticeRate(lattice, n), {}};
            for (std::size_t g = 0; g < n.size(); ++g) {
                if (!n[g]) continue;
                const auto at = *spectrum.modeIndex(lattice.generators[g]);
                w.factors.push_back({at, n[g]});
                w.name += "\\psi_{" + std::to_string(lattice.generators[g]) + "}" + (n[g] > 1 ? "^{" + std::to_string(n[g]) + "}" : "");
            }
            if (w.factors.empty()) w.name = "1";
            wanted.push_back(std::move(w));
        }
    }
    // Axis labels: the system's display symbols (r, \dot{r}), else its state names.
    std::vector<std::string> axes{"x_1", "x_2"};
    try {
        const auto labels = readKromTraining(source, archive, metadata, model).coordinates.stateLabels;
        if (labels.size() == 2) axes = labels;
    } catch (const std::exception&) {
        if (!model.systemConfiguration().identifier.empty()) axes = c::createSystem(model.systemConfiguration())->descriptor().stateNames;
    }
    const auto grid = c::DomainGrid::box(c::FunctionDomain::physicalState(2), {box[0], box[2]}, {box[1], box[3]}, 101);
    const auto field = c::evaluateOnGrid([&](const double* x) { return model.evaluate(x); }, model.liftedDimension(), grid);
    const auto xs = field.grid.axisValues(0), ys = field.grid.axisValues(1);
    const auto display = options.complexDisplay.empty() ? std::string("domain-coloring") : options.complexDisplay;
    for (const auto& w : wanted) {
        std::vector<std::complex<double>> values(field.grid.size());
        std::vector<double> sizes;  // brightness saturates at the 95th percentile of |psi|, so a corner where it grows fast
        for (std::size_t k = 0; k < field.grid.size(); ++k) {  // does not darken the rest of the box
            std::complex<double> v = 1;
            for (const auto& [at, power] : w.factors) v *= std::pow(field.value(k, at), double(power));
            values[k] = v;
            if (std::isfinite(std::abs(v))) sizes.push_back(std::abs(v));
        }
        double scale = 1;
        if (!sizes.empty()) {
            std::nth_element(sizes.begin(), sizes.begin() + (sizes.size() - 1) * 95 / 100, sizes.end());
            if (const double s = sizes[(sizes.size() - 1) * 95 / 100]; s > 0) scale = s;
        }
        const auto title = w.name + ":   \\lambda = " + number(w.rate.real())
                         + (std::abs(w.rate.imag()) < 1e-12 * std::max(1.0, std::abs(w.rate)) ? std::string{}
                            : (w.rate.imag() < 0 ? " − " : " + ") + number(std::abs(w.rate.imag())) + "\\,i");
        for (unsigned part = 0; part < (display == "domain-coloring" ? 1u : 2u); ++part) {
            Figure f{"krom_heatmap", display == "domain-coloring" ? title : (part ? "\\mathrm{Im}\\," : "\\mathrm{Re}\\,") + w.name + ":   " + title.substr(title.find("\\lambda")),
                     axes[0], axes[1], false};
            f.colorLabel = display == "domain-coloring" ? "arg \\psi" : (part ? "\\mathrm{Im}\\,\\psi" : "\\mathrm{Re}\\,\\psi");
            Trace t; t.label = w.name; t.heatmap = true; t.x = xs; t.y = ys;
            t.zShape = {int(ys.size()), int(xs.size())};
            t.encoding = display == "domain-coloring" ? "domain-color" : "scalar";
            for (const auto v : values) {
                t.z.push_back(display == "domain-coloring" ? std::arg(v) : part ? v.imag() : v.real());
                if (display == "domain-coloring") t.magnitudes.push_back(std::abs(v) / scale);
            }
            f.traces.push_back(std::move(t));
            payload.figures.push_back(std::move(f));
        }
    }
    if (const auto blank = field.count(c::GridStatus::undefined))
        payload.warnings.push_back(std::to_string(blank) + " grid points could not be evaluated and are left blank.");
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
    Trace dots; dots.label = "fitted eigenvalues"; dots.color = fittedColor; dots.marker = true; dots.opacity = 0.55; dots.lineStyle = "none";
    Trace crosses; crosses.label = many ? "leading fitted pair" : "fitted eigenvalues"; crosses.color = fittedColor; crosses.marker = true;
    crosses.markerShape = "large-cross"; crosses.lineStyle = "none";
    for (const auto j : shown) {
        const auto z = at(j);
        auto& t = !many || std::find(leading.begin(), leading.end(), j) != leading.end() ? crosses : dots;
        t.x.push_back(z.real()); t.y.push_back(z.imag());
    }
    if (!dots.x.empty()) figure.traces.push_back(std::move(dots));
    if (!crosses.x.empty()) figure.traces.push_back(std::move(crosses));
    if (outside) payload.warnings.push_back(std::to_string(outside) + " fitted eigenvalues lie outside the window and are not drawn.");
    // The note: the leading eigenvalue (upper half plane) and its residual.
    std::size_t lead = leading[0];
    for (const auto j : leading) if (at(j).imag() > at(lead).imag()) lead = j;
    const auto z = at(lead);
    char text[160];
    if (plane.discrete) std::snprintf(text, sizeof text, "fitted \\mu = %.5f %s %.5f\\,i", z.real(), z.imag() < 0 ? "−" : "+", std::abs(z.imag()));
    else std::snprintf(text, sizeof text, "fitted \\lambda = %.4g %s %.4g\\,i", z.real(), z.imag() < 0 ? "−" : "+", std::abs(z.imag()));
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
    plane.discrete = options.timeDomain == "discrete" || (options.timeDomain.empty() && own.sampleInterval() > 0);
    if (options.timeDomain != "" && options.timeDomain != "continuous" && options.timeDomain != "discrete")
        throw std::invalid_argument("time-domain must be continuous or discrete");
    if (plane.discrete && !(plane.dt > 0)) throw std::invalid_argument("A discrete-time view needs a sample interval: give --delta-t");
    std::vector<std::complex<double>> rates;
    if (spectrum.hasContinuousRates()) rates = spectrum.continuousRates();
    else if (!plane.discrete) throw std::invalid_argument("This spectrum has no continuous rates; view it in discrete time");
    // Lattice points sum_j n_j lambda_j up to the requested order.
    struct LatticePoint { std::string label; std::complex<double> rate; std::size_t lattice; };
    std::vector<LatticePoint> lattice;
    for (std::size_t l = 0; l < spectrum.lattices().size(); ++l) {
        const auto& L = spectrum.lattices()[l];
        for (const auto& n : L.exponents(options.latticeOrder)) {
            std::string label = "(";
            for (std::size_t j = 0; j < n.size(); ++j) label += (j ? "," : "") + std::to_string(n[j]);
            lattice.push_back({label + ")", spectrum.latticeRate(L, n), l});
        }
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
    const auto title = (system.empty() ? std::string("Spectrum") : system + " spectrum")
                     + (plane.discrete ? " (discrete time:  \\mu = e^{\\lambda\\Delta t},  \\Delta t = " + number(plane.dt) + ")" : " (continuous time)");
    Figure figure{"spectrum", title,
                  plane.discrete ? "\\mathrm{Re}\\,\\mu" : "\\mathrm{Re}\\,\\lambda", plane.discrete ? "\\mathrm{Im}\\,\\mu" : "\\mathrm{Im}\\,\\lambda", plane.discrete};
    figure.automaticInset = false;
    double shownX0 = x0, shownX1 = x1, shownY0 = y0, shownY1 = y1;   // the window and the pseudospectrum's grid
    // The pseudospectrum beneath everything, in banded viridis (SpectrumPseudospectrum.hpp); regions then show as edges only.
    bool shaded = false;
    if (const auto& p = own.pseudospectrum(); p && !p->empty() && options.pseudospectrum) {
        std::string why;
        if (auto t = pseudospectrumTrace(own, plane.discrete, plane.dt, why)) {
            shownX0 = std::min(shownX0, t->x.front()); shownX1 = std::max(shownX1, t->x.back());
            shownY0 = std::min(shownY0, t->y.front()); shownY1 = std::max(shownY1, t->y.back());
            figure.colorLabel = "\\log_{10} res.";
            figure.traces.push_back(std::move(*t));
            shaded = true;
        } else payload.warnings.push_back(why);
    }
    figure.legendPlacement = "bottom";
    figure.legendColumns = 2;
    if (plane.discrete) {
        auto circle = line("unit circle", "#777777", "dash");
        for (int i = 0; i <= 360; ++i) { circle.x.push_back(std::cos(2 * pi * i / 360)); circle.y.push_back(std::sin(2 * pi * i / 360)); }
        figure.traces.push_back(std::move(circle));
    } else {
        auto axis = line("imaginary axis", "#777777", "dash");
        axis.x = {0, 0}; axis.y = {y0, y1};
        figure.traces.push_back(std::move(axis));
    }
    // Regions: the first point region as a pale area (nested ones, C0 inside L2, would muddy it), every region's edges and
    // the continuous ones as solid lines, one colour per function space in order of first appearance.
    bool filled = false;
    std::vector<std::string> spaces;
    for (const auto& region : spectrum.regions())
        if (std::find(spaces.begin(), spaces.end(), region.functionSpace) == spaces.end()) spaces.push_back(region.functionSpace);
    for (std::size_t r = 0; r < spectrum.regions().size(); ++r) {
        const auto& region = spectrum.regions()[r];
        const auto spaceIndex = std::size_t(std::find(spaces.begin(), spaces.end(), region.functionSpace) - spaces.begin());
        const auto color = regionColors[spaceIndex % 6];
        const bool point = region.part == c::region_part::point;
        // Short: the space up to its qualifiers, and the description up to its comment.
        const auto space = region.functionSpace.substr(0, std::min({region.functionSpace.find(" ("), region.functionSpace.find(" of "), region.functionSpace.find(" on "), region.functionSpace.find(" with ")}));
        const auto what = region.description.substr(0, std::min(region.description.find(':'), region.description.find(" (")));
        // TeX labels when the region has them (the catalogue's "label", "space_label").
        const auto name = (region.spaceLabel.empty() ? space : region.spaceLabel) + (point ? " eigenvalues:  " : " continuous:  ")
                        + (region.label.empty() ? what : plane.discrete ? multiplierLabel(region.label) : region.label);
        // A point region (every point an eigenvalue) is a pale solid area when nothing covers the plane; each piece, a
        // rectangle in lambda, is outlined through the map (a disc or annulus in mu).
        Trace fill; fill.label = name; fill.color = regionFill; fill.opacity = 0.22; fill.lineStyle = "none"; fill.fillArea = true;
        const auto clip = [&](double v, double lo, double hi) { return std::clamp(v, lo, hi); };
        const double realFloor = plane.discrete ? std::log(1e-3) / plane.dt : x0, realCeiling = plane.discrete ? std::log(reach) / plane.dt : x1;
        const double reachImag = plane.discrete ? pi / plane.dt : yReach;
        if (point && !shaded && !filled)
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
        Trace t; t.label = (L.spaceLabel.empty() ? space.substr(0, space.find(" (")) : L.spaceLabel) + " lattice:  " + sum
                         + "  (Σn ≤ " + std::to_string(options.latticeOrder) + ")";
        t.color = shaded ? "#FFFFFF" : "#111827"; t.marker = true; t.markerShape = "open-circle"; t.lineStyle = "none";
        for (const auto& p : lattice) if (p.lattice == l) { const auto z = plane.map(p.rate); t.x.push_back(z.real()); t.y.push_back(z.imag()); }
        if (!t.x.empty()) figure.traces.push_back(std::move(t));
    }
    for (std::size_t j = 0; j < spectrum.size(); ++j) {
        const auto z = plane.discrete ? (spectrum.sampleInterval() > 0 && std::abs(plane.dt - spectrum.sampleInterval()) < 1e-12 * plane.dt
                                         ? spectrum.discreteMultipliers()[j] : plane.map(rates.at(j)))
                                      : rates.at(j);
        const auto id = std::to_string(spectrum.modeId(j));
        // Beside a fit the reference's pairs are the exact ones: black stars, named in the legend. Alone, each pair is a
        // selectable point in its own colour, named beside it.
        Trace t; t.label = (referenced ? std::string("exact ") : std::string{}) + "\\psi_{" + id + "}:  " + (plane.discrete ? "\\mu_{" + id + "}" : "\\lambda_{" + id + "}");
        t.marker = true; t.markerShape = referenced ? "star" : "filled"; t.selectionId = referenced ? -1 : int(j);
        if (!referenced)
            figure.annotations.push_back({z.real(), z.imag(), std::string(plane.discrete ? "\\mu_{" : "\\lambda_{") + std::to_string(spectrum.modeId(j)) + "}"});
        t.color = referenced ? "#111111" : pairColors[j % 6]; t.lineStyle = "none"; t.x = {z.real()}; t.y = {z.imag()};
        figure.traces.push_back(std::move(t));
    }
    if (referenced && own.size()) appendFitted(own, plane, {shownX0, shownX1, shownY0, shownY1}, figure, payload);
    // The eigenvalues a K-ROM keeps (the pair used for control): small diamonds above everything.
    if (!options.keptSpectrum.empty()) {
        const auto kept = loadSpectrum(options.keptSpectrum);
        Trace t; t.label = "kept by the K-ROM"; t.color = "#D2691E"; t.marker = true; t.markerShape = "diamond"; t.lineStyle = "none";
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
    appendEigenfunctions(source, own, options, payload);
    // Each figure on its own page: the plane, then every eigenfunction field.
    for (std::size_t k = 0; k < payload.figures.size(); ++k) payload.figures[k].dashboardPage = int(k);
    payload.figures.front().gridSpan = 2;
    for (const auto& region : spectrum.regions())
        payload.warnings.push_back(region.name + ": " + region.description + " [" + region.functionSpace
                                   + (region.multiplicity.empty() ? "" : "; multiplicity " + region.multiplicity) + "]");
    return payload;
}

}  // namespace dsl
