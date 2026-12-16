#include "SpectrumEigenfunctions.hpp"

#include "ComplexHeatmap.hpp"
#include "ConjugateChoices.hpp"
#include "EigenfunctionPanel.hpp"
#include "KromTraining.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"

#include "dynsyslab_viewer/MathText.hpp"

#include <dynsyslab/core/DataObject.hpp>
#include <dynsyslab/core/DynamicalKnowledge.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/SpectrumArchive.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <deque>
#include <mutex>

namespace dsl {
namespace c = dynsyslab::core;

c::Spectrum loadSpectrum(const std::filesystem::path& source) {
    const auto archive = c::readNpz(source);
    if (c::dataObjectKind(archive.metadataJson()) == c::object_kind::krom) return c::loadKoopmanModel(source).spectrum();
    if (!c::hasSpectrumArrays(archive)) throw std::invalid_argument("This archive holds no spectrum");
    return c::readSpectrumArrays(archive);
}

std::string shortNumber(double v) {
    char text[32];
    std::snprintf(text, sizeof text, "%.4g", v);
    return text;
}

namespace {
// Where a K-ROM's eigenfunctions are drawn: a box of its two-state domain with the axes' names, and the fields on it.
struct EigenfunctionPlane { std::shared_ptr<EigenfunctionFields> fields; std::vector<std::string> axes; std::vector<double> rest; };   // rest: the system's rest state, when inside the box

EigenfunctionPlane eigenfunctionPlane(const std::filesystem::path& source, const c::Spectrum& spectrum, const std::vector<double>& domain) {
    const auto archive = composedKrom(source, c::readNpz(source));
    if (c::dataObjectKind(archive.metadataJson()) != c::object_kind::krom)
        throw std::invalid_argument("Eigenfunctions are drawn from a K-ROM; this spectrum archive holds none");
    const auto metadata = json::parse(archive.metadataJson());
    const auto model = loadKromEigenfunctions(source, archive, metadata);
    if (model.stateDimension() != 2 || model.requiresExternalCoordinates())
        throw std::invalid_argument("Eigenfunction fields need a K-ROM of a two-state system");
    std::vector<double> box = domain;
    // The system's own box for its eigenfunctions, when its catalogue names one (the RPE: 0.5 < r < 2, |r'| < 3).
    if (box.empty() && !model.systemConfiguration().identifier.empty())
        box = c::catalogEigenfunctionDomain(model.systemConfiguration().identifier);
    if (box.empty()) {   // the training states, padded; without any, a stretch about the system's rest state
        try {
            const auto training = readKromTraining(source, archive, metadata, model);
            const auto states = training.states.doubles();
            box = {INFINITY, -INFINITY, INFINITY, -INFINITY};
            for (std::size_t k = 0; k + 1 < states.size(); k += 2) {
                box[0] = std::min(box[0], states[k]); box[1] = std::max(box[1], states[k]);
                box[2] = std::min(box[2], states[k + 1]); box[3] = std::max(box[3], states[k + 1]);
            }
            const double px = 0.06 * (box[1] - box[0]), py = 0.06 * (box[3] - box[2]);
            if (box[1] > box[0] && box[3] > box[2]) box = {box[0] - px, box[1] + px, box[2] - py, box[3] + py};
            else box.clear();
        } catch (const std::exception&) { box.clear(); }
        if (box.empty()) {
            if (model.systemConfiguration().identifier.empty()) throw std::invalid_argument("Give --domain x0:x1,y0:y1 for the eigenfunction fields");
            const double rest = c::createSystem(model.systemConfiguration())->controlledInitialState().at(0);
            const double reach = std::abs(rest) > 1e-9 ? 0.6 * std::abs(rest) : 1.0;
            box = {rest - reach, rest + reach};
        }
    }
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
    if (box.size() != 4 || !(box[1] > box[0]) || !(box[3] > box[2])) throw std::invalid_argument("domain is x0:x1 or x0:x1,y0:y1 with x0 < x1, y0 < y1");
    std::vector<std::string> axes{"x_1", "x_2"};
    try {
        const auto labels = readKromTraining(source, archive, metadata, model).coordinates.stateLabels;
        if (labels.size() == 2) axes = labels;
    } catch (const std::exception&) {
        if (!model.systemConfiguration().identifier.empty()) {
            const auto plant = c::createSystem(model.systemConfiguration());
            const auto& described = plant->descriptor();
            axes = described.stateLabels.size() == 2 ? described.stateLabels : described.stateNames;
            for (auto& axis : axes) axis = axisSymbol(axis);
        }
    }
    std::vector<double> rest;
    if (!model.systemConfiguration().identifier.empty()) {
        rest = c::createSystem(model.systemConfiguration())->controlledInitialState();
        if (rest.size() != 2 || rest[0] < box[0] || rest[0] > box[1] || rest[1] < box[2] || rest[1] > box[3]) rest.clear();
    }
    return {eigenfunctionFields(source, model, c::DomainGrid::box(c::FunctionDomain::physicalState(2), {box[0], box[2]}, {box[1], box[3]}, 101)), axes, rest};
}

// The same for the file as it is now: a change of the selection or of a setting reads and integrates nothing again.
EigenfunctionPlane keptPlane(const std::filesystem::path& source, const c::Spectrum& spectrum, const std::vector<double>& domain) {
    static std::mutex guard;
    static std::deque<std::pair<std::string, EigenfunctionPlane>> kept;
    std::error_code error;
    auto key = source.u8string() + "|" + std::to_string(std::filesystem::last_write_time(source, error).time_since_epoch().count());
    for (const double v : domain) key += "|" + std::to_string(v);
    const std::lock_guard lock(guard);
    for (const auto& [name, plane] : kept) if (name == key) return plane;
    kept.emplace_front(key, eigenfunctionPlane(source, spectrum, domain));
    if (kept.size() > 8) kept.pop_back();
    return kept.front().second;
}

}  // namespace

// Pairs (options.modes) and lattice members (options.latticeFunctions) as complex fields on a box of the state. A lattice
// member is the product of its generators' eigenfunctions, psi = prod_j psi_j^{n_j}, with eigenvalue sum_j n_j lambda_j.
void appendEigenfunctions(const std::filesystem::path& source, const c::Spectrum& spectrum, const KromWorkspaceOptions& options, Payload& payload) {
    const bool pairs = options.modes && !options.modes->empty();
    if (!pairs && !options.allModes && options.latticeFunctions.empty()) return;
    const auto [fields, axes, rest] = keptPlane(source, spectrum, options.domain);
    struct Wanted { std::string name; std::complex<double> rate; std::vector<std::pair<std::size_t, std::size_t>> factors; std::string color; };  // (position, power)
    std::vector<Wanted> wanted;
    std::vector<std::size_t> modes = options.modes.value_or(std::vector<std::size_t>{});
    if (options.allModes) { modes.clear(); for (std::size_t j = 0; j < spectrum.size(); ++j) modes.push_back(j); }
    for (const auto j : modes) {
        if (j >= spectrum.size()) throw std::out_of_range("A mode index is outside the spectrum");
        wanted.push_back({"\\psi_{" + std::to_string(spectrum.modeId(j)) + "}", spectrum.continuousRates().at(j), {{j, 1}}, pairColors[j % 6]});
    }
    if (!options.latticeFunctions.empty()) {
        if (spectrum.lattices().empty()) throw std::invalid_argument("This spectrum has no lattice");
        for (std::size_t k = 0; k < options.latticeFunctions.size(); ++k) {
            const auto& n = options.latticeFunctions[k];
            const auto& lattice = spectrum.lattices().at(k < options.latticeIndices.size() ? options.latticeIndices[k] : 0);
            if (n.size() != lattice.generators.size())
                throw std::invalid_argument("Give one exponent per lattice generator (" + std::to_string(lattice.generators.size()) + ")");
            Wanted w{"", spectrum.latticeRate(lattice, n), {}, {}};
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
    std::vector<c::EigenfunctionFactors> factors;
    for (const auto& w : wanted) factors.push_back(w.factors);
    if (payload.eigenpairView) {
        describeMeasures(*fields->measures(), options.measure, *payload.eigenpairView);
        if (payload.eigenpairView->measure != "value") {
            std::vector<EigenfunctionMember> members;
            for (const auto& w : wanted) members.push_back({w.name, w.color, w.factors});
            for (auto& f : measurePanels(*fields, payload.eigenpairView->measure, members, axes[0], axes[1])) payload.figures.push_back(std::move(f));
            return;
        }
    }
    const auto psi = fields->values(factors);
    const auto xs = fields->grid().axisValues(0), ys = fields->grid().axisValues(1);
    const auto display = options.complexDisplay.empty() ? std::string(kDefaultComplexDisplay) : options.complexDisplay;
    std::vector<bool> blank(fields->grid().size());
    for (std::size_t m = 0; m < wanted.size(); ++m) {
        const auto& w = wanted[m];
        for (std::size_t k = 0; k < psi[m].size(); ++k) if (!std::isfinite(std::abs(psi[m][k]))) blank[k] = true;
        const bool multiplier = payload.eigenpairView && payload.eigenpairView->discrete;   // the plane beside it
        const auto shown = multiplier ? std::exp(w.rate * payload.eigenpairView->deltaT) : w.rate;
        const auto rate = (multiplier ? "\\mu = " : "\\lambda = ") + shortNumber(shown.real())
                        + (std::abs(shown.imag()) < 1e-12 * std::max(1.0, std::abs(shown)) ? std::string{}
                           : (shown.imag() < 0 ? " − " : " + ") + shortNumber(std::abs(shown.imag())) + "\\,i");
        const bool single = singlePanelDisplay(display);
        for (unsigned part = 0; part < (single ? 1u : 2u); ++part) {
            Figure f{"krom_heatmap", (single ? w.name : complexComponentLabel(w.name, display, part)) + ":   " + rate, axes[0], axes[1], false};
            f.titleColor = w.color;
            f.legendPlacement = "none";
            Trace t; t.label = w.name; t.heatmap = true; t.x = xs; t.y = ys;
            t.zShape = {int(ys.size()), int(xs.size())};
            encodeEigenfunction(f, t, psi[m], display, part);
            f.traces.push_back(std::move(t));
            if (rest.size() == 2) {
                Trace at; at.color = "#000000"; at.marker = true; at.markerShape = "plus"; at.lineStyle = "none"; at.x = {rest[0]}; at.y = {rest[1]};
                f.traces.push_back(std::move(at));
            }
            payload.figures.push_back(std::move(f));
        }
    }
    if (const auto count = std::count(blank.begin(), blank.end(), true))
        payload.warnings.push_back(std::to_string(count) + " grid points could not be evaluated and are left blank.");
    if (options.eigenpairs) prepareInBackground(fields, factors);   // a look at psi is often followed by one at its gradient
}

// The eigenfunction of every selected eigenvalue, from the archive it belongs to: one panel each, so that the panels and
// the selection are always the same eigenpairs. A conjugate pair has one panel, its upper member's: the other is its complex conjugate. One that cannot be drawn keeps its panel and says why.
void appendEigenpairs(const std::vector<std::size_t>& selection, const KromWorkspaceOptions& options, Payload& payload) {
    std::vector<std::string> sources;
    for (const auto id : selection)
        if (const auto& from = payload.spectralChoices.at(id).source; std::find(sources.begin(), sources.end(), from) == sources.end()) sources.push_back(from);
    for (const auto& from : sources) {
        KromWorkspaceOptions wanted;
        wanted.domain = options.domain;
        wanted.complexDisplay = options.complexDisplay;
        wanted.measure = options.measure;
        wanted.eigenpairs = options.eigenpairs;
        wanted.modes.emplace();
        std::vector<int> pairs, members;   // selection ids, in the order the panels come: pairs, then lattice members
        for (const auto id : selection) {
            const auto& choice = payload.spectralChoices[id];
            if (choice.source != from || shownByConjugate(payload, id, selection)) continue;
            if (!choice.exponents.empty()) { wanted.latticeFunctions.push_back(choice.exponents); wanted.latticeIndices.push_back(choice.lattice); members.push_back(int(id)); }
            else if (std::find(wanted.modes->begin(), wanted.modes->end(), choice.mode) == wanted.modes->end()) { wanted.modes->push_back(choice.mode); pairs.push_back(int(id)); }
            else continue;
        }
        pairs.insert(pairs.end(), members.begin(), members.end());
        const auto path = std::filesystem::u8path(from);
        const auto before = payload.figures.size();
        try { appendEigenfunctions(path, loadSpectrum(path), wanted, payload); }
        catch (const std::exception& error) {
            payload.figures.resize(before);
            for (const auto id : pairs) {
                const auto& choice = payload.spectralChoices[std::size_t(id)];
                Figure f{"eigenfunction_missing", "Eigenfunction of " + (choice.exponents.empty() ? "eigenvalue " + std::to_string(choice.mode) : std::string("a lattice member")), "", "", false};
                f.notes.push_back(error.what());
                payload.figures.push_back(std::move(f));
            }
        }
        if (const auto added = payload.figures.size() - before; !pairs.empty() && added % pairs.size() == 0)
            for (std::size_t k = 0; k < added; ++k) payload.figures[before + k].eigenpair = pairs[k / (added / pairs.size())];
    }
}

}  // namespace dsl
