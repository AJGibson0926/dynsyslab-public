// The spectrum view (src/SpectrumView.hpp) on a spectrum archive of no particular origin: pairs, a lattice and regions, in
// continuous and discrete time.
#include "../src/SpectrumView.hpp"

#include <dynsyslab/core/SpectrumArchive.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace c = dynsyslab::core;
namespace {
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
const dsl::Trace* find(const dsl::Figure& f, const std::string& label) {
    for (const auto& t : f.traces) if (t.label.find(label) != std::string::npos) return &t;
    return nullptr;
}
}  // namespace

int main() {
    const auto path = std::filesystem::temp_directory_path() / "dynsyslab-spectrum-view.npz";
    try {
        auto spectrum = c::Spectrum::fromContinuousRates({{-0.1, 2.0}, {-0.1, -2.0}});
        c::SpectralRegion l2;
        l2.name = "l2"; l2.functionSpace = "L2 of a neighbourhood"; l2.description = "Re lambda < 0.1: every point";
        c::RegionPiece half;
        half.realLow = -INFINITY; half.realHigh = 0.1; half.imagLow = -INFINITY; half.imagHigh = INFINITY;
        l2.pieces = {half};
        spectrum.addRegion(l2);
        c::SpectralRegion edge = l2;
        edge.name = "edge"; edge.part = c::region_part::continuous; edge.description = "Re lambda = 0.1";
        edge.pieces[0].realLow = 0.1; edge.pieces[0].realLowOpen = edge.pieces[0].realHighOpen = false;
        spectrum.addRegion(edge);
        c::SpectralLattice lattice;
        lattice.name = "smooth"; lattice.functionSpace = "smooth (C^\\infty) functions"; lattice.generators = {0, 1};
        spectrum.addLattice(lattice);
        c::NpzRecord archive;
        c::writeSpectrumArrays(archive, spectrum);
        archive.arrays["metadata_json"] = c::NpyArray::fromString("{\"schema\":\"test\"}");
        c::writeNpzAtomic(path, archive);

        dsl::KromWorkspaceOptions options;
        options.latticeOrder = 3;
        options.timeDomain = "continuous";
        const auto continuous = dsl::buildSpectrumPayload(path, options);
        const auto& f = continuous.figures.at(0);
        require(f.xLabel == "\\mathrm{Re}\\,\\lambda", "the continuous plane");
        const auto* points = find(f, "lattice modes n_{0}");
        require(points && points->x.size() == 7, "lattice points to order 3: 3 + 4");
        const auto* fill = find(f, "L2 eigenvalues");
        require(fill && fill->fillArea && !fill->x.empty(), "the L2 region is a filled area");
        for (std::size_t k = 0; k < fill->x.size(); ++k) require(fill->x[k] <= 0.1 + 1e-12, "fill only inside Re lambda < 0.1");
        require(&f.traces.front() == fill, "the fill lies beneath everything");
        require(f.legendPlacement == "bottom", "the legend sits below the plane");
        // Every eigenvalue but the constant's is selectable: a generator as its pair, the others as products.
        require(points->selectionIds.size() == 7, "each lattice point is a choice");
        std::size_t products = 0;
        for (const int id : points->selectionIds) if (id >= 0) products += continuous.spectralChoices.at(std::size_t(id)).exponents.empty() ? 0 : 1;
        require(products == 7, "three products of order 2 and four of order 3: " + std::to_string(products));
        const auto* line = find(f, "L2 continuous");
        require(line && std::abs(line->x.front() - 0.1) < 1e-12 && std::abs(line->x.back() - 0.1) < 1e-12, "the continuous line");
        const auto* stars = find(f, "Exact principal pair");
        require(stars && stars->markerShape == "star" && stars->x.size() == 2 && stars->selectionIds.size() == 2, "the exact pair as stars");

        // The exact pseudospectrum of a lattice known in closed form: offered, drawn on request, the distance to the nearest
        // eigenvalue (its log10 is largest far from all of them).
        require(continuous.eigenpairView->hasPseudospectrum && !continuous.eigenpairView->pseudospectrum, "a known pseudospectrum is offered");
        auto shade = options;
        shade.pseudospectrum = true;
        const auto shaded = dsl::buildSpectrumPayload(path, shade).figures.at(0);
        require(!shaded.square && shaded.traces.front().heatmap && shaded.traces.front().colorBands > 0 && !shaded.traces.front().contourLevels.empty(), "in bands with contours, full width");

        // A split workspace keeps its selection when the lattice order changes, though every id does.
        dsl::KromWorkspaceOptions workspace;
        workspace.eigenpairs = true;
        const auto wide = dsl::buildSpectrumPayload(path, workspace);
        require(wide.eigenpairView && wide.eigenpairView->latticeOrder == 4, "the lattice is drawn to order 4 by default");
        auto changed = wide;
        std::size_t square = 0;
        while (changed.spectralChoices.at(square).exponents != std::vector<std::size_t>{2, 0}) ++square;
        changed.selectedModes = {square, wide.spectralChoices.size() - 1};
        changed.eigenpairView->latticeOrder = 7;
        const auto rebuilt = dsl::buildSpectrumPayload(path, dsl::workspaceOptions(changed));
        require(rebuilt.eigenpairView->latticeOrder == 7 && rebuilt.spectralChoices.size() > wide.spectralChoices.size(), "a higher order has more members");
        require(rebuilt.selectedModes.size() == 2 && rebuilt.spectralChoices.at(rebuilt.selectedModes[0]).exponents == std::vector<std::size_t>({2, 0})
                && rebuilt.spectralChoices.at(rebuilt.selectedModes[1]).mode == wide.spectralChoices.back().mode, "the same eigenvalues stay selected");
        workspace.latticeOrder = 1000;
        const auto capped = dsl::buildSpectrumPayload(path, workspace);
        require(capped.eigenpairView->latticeOrder < 1000 && capped.spectralChoices.size() < 20000 && !capped.warnings.empty(), "a lattice too large to draw is cut");

        options.timeDomain = "discrete";
        options.deltaT = 0.5;
        const auto discrete = dsl::buildSpectrumPayload(path, options);
        const auto& g = discrete.figures.at(0);
        require(g.xLabel == "\\mathrm{Re}\\,\\mu" && find(g, "Unit circle"), "the discrete plane");
        const auto* circle = find(g, "L2 continuous");
        const double radius = std::exp(0.1 * 0.5);
        for (std::size_t k = 0; k < circle->x.size(); ++k)
            require(std::abs(std::hypot(circle->x[k], circle->y[k]) - radius) < 1e-9, "Re lambda = 0.1 is the circle |mu| = exp(0.1 dt)");
        const auto* pair = find(g, "Exact principal pair");
        require(std::abs(std::hypot(pair->x[0], pair->y[0]) - std::exp(-0.05)) < 1e-12, "a pair at exp(lambda dt)");
        bool noFunctions = false;
        auto asked = options;
        asked.timeDomain = ""; asked.latticeFunctions = {{2, 0}};
        try { (void)dsl::buildSpectrumPayload(path, asked); } catch (const std::invalid_argument&) { noFunctions = true; }
        require(noFunctions, "lattice eigenfunctions need a K-ROM's eigenfunctions");
        // The Viewer's split workspace: one panel per selected eigenvalue (a conjugate pair: its upper member's), also when its eigenfunction cannot be drawn.
        auto split = options;
        split.eigenpairs = true; split.timeDomain = ""; split.deltaT = 0;
        for (const std::vector<std::size_t>& chosen : {std::vector<std::size_t>{}, {0}, {1}, {0, 1}, {0, 7, 8}, {8}}) {
            split.selection = chosen;
            const auto shown = dsl::buildSpectrumPayload(path, split);
            std::map<std::size_t, std::complex<double>> at;
            for (const auto& t : shown.figures[0].traces)
                for (std::size_t k = 0; k < t.selectionIds.size(); ++k) if (t.selectionIds[k] >= 0) at[std::size_t(t.selectionIds[k])] = {t.x[k], t.y[k]};
            std::vector<std::size_t> drawn;   // without the lower member of a pair selected whole
            for (const auto id : chosen)
                if (at.at(id).imag() >= 0 || std::none_of(chosen.begin(), chosen.end(), [&](std::size_t other) { return std::abs(at.at(other) - std::conj(at.at(id))) < 1e-9; }))
                    drawn.push_back(id);
            require(shown.layout == "eigenpairs" && shown.selectedModes == chosen && shown.figures.size() == 1 + drawn.size(), "selection and panels are the same eigenpairs");
            std::size_t marked = 0;
            for (const auto& t : shown.figures[0].traces) marked += t.selected + std::count(t.selectedPoints.begin(), t.selectedPoints.end(), true);
            require(marked == chosen.size(), "the selected eigenvalues are the marked ones");
            std::vector<std::size_t> named;   // pairs come before lattice members
            for (std::size_t k = 1; k < shown.figures.size(); ++k) named.push_back(std::size_t(shown.figures[k].eigenpair));
            std::sort(named.begin(), named.end());
            require(named == drawn, "each panel names its eigenvalue");
            require(shown.eigenpairView && shown.eigenpairView->discrete && shown.eigenpairView->deltaT == 0.01 && shown.eigenpairView->hasContinuous,
                    "rates without a step of their own open as multipliers over 0.01");
        }
        auto stepless = options;
        stepless.deltaT = 0;
        const auto hundredth = dsl::buildSpectrumPayload(path, stepless);
        const auto* multiplier = find(hundredth.figures.at(0), "Exact principal pair");
        require(std::abs(std::hypot(multiplier->x[0], multiplier->y[0]) - std::exp(-0.001)) < 1e-12, "a step that is not given is 0.01");

        // A region's TeX statement about lambda is restated in mu on the discrete plane.
        auto stated = l2;
        stated.label = "\\mathrm{Re}\\,\\lambda < \\nu/2";
        auto zero = l2;
        zero.name = "c0"; zero.label = "\\mathrm{Re}\\,\\lambda < 0 and \\lambda = 0";
        auto labelled = c::Spectrum::fromContinuousRates({{-0.1, 2.0}, {-0.1, -2.0}});
        labelled.addRegion(stated).addRegion(zero);
        c::NpzRecord labels;
        c::writeSpectrumArrays(labels, labelled);
        labels.arrays["metadata_json"] = c::NpyArray::fromString("{\"schema\":\"test\"}");
        c::writeNpzAtomic(path, labels);
        const auto restated = dsl::buildSpectrumPayload(path, options).figures.at(0);
        require(find(restated, "|\\mu| < e^{(\\nu/2)\\Delta t}"), "Re lambda < nu/2 is |mu| < e^{(nu/2) dt}");
        require(find(restated, "|\\mu| < 1 and \\mu = 1"), "Re lambda < 0 and lambda = 0 is |mu| < 1 and mu = 1");

        // A fit (sampled, its pseudospectrum on a lattice in lambda) over a reference spectrum, in the continuous plane: the
        // grid carried back through log(mu)/dt is rectangular, the reference's pairs are drawn and the fit's eigenvalues too.
        const double dt = 0.1;
        auto fitted = c::Spectrum::fromDiscreteMultipliers({std::exp(std::complex<double>(-0.12, 2.0) * dt)}, dt);
        c::Pseudospectrum p;
        p.definition = "test"; p.scope = "test";
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 5; ++k) {
                p.grid.push_back(std::exp(std::complex<double>(-0.4 + 0.1 * k, -3.0 + 2.0 * j) * dt));
                p.minimum.push_back(k == 0 && j == 0 ? 0.0 : 0.01 * (1 + k + j));
            }
        fitted.setPseudospectrum(p);
        const auto fitPath = std::filesystem::temp_directory_path() / "dynsyslab-spectrum-view-fit.npz";
        c::NpzRecord fit;
        c::writeSpectrumArrays(fit, fitted);
        fit.arrays["metadata_json"] = c::NpyArray::fromString("{\"schema\":\"test\"}");
        c::writeNpzAtomic(fitPath, fit);
        dsl::KromWorkspaceOptions over;
        over.timeDomain = "continuous";
        over.referenceSpectrum = path;
        const auto both = dsl::buildSpectrumPayload(fitPath, over).figures.at(0);
        const auto* map = find(both, "pseudospectrum");
        require(map && map->heatmap && map->x.size() == 5 && map->y.size() == 4, "the lambda lattice is drawn as a 5 x 4 map");
        require(std::abs(map->x.front() + 0.4) < 1e-9 && std::abs(map->y.back() - 3.0) < 1e-9, "the map lies at the lattice's rates");
        require(map->colorLimits && map->colorLimits->first > -9, "an exact zero does not set the colour scale");
        require(find(both, "Exact") && find(both, "|\\mu|") == nullptr, "the reference's pairs, in lambda");
        const auto* crosses = find(both, "Fitted eigenvalues");
        require(crosses && crosses->markerShape == "large-cross", "fitted eigenvalues are bold crosses");
        require(std::abs(crosses->x[0] + 0.12) < 1e-9 && std::abs(crosses->y[0] - 2.0) < 1e-9, "the fit's eigenvalue at its rate");
        const auto* star = find(both, "Exact");
        require(star && star->markerShape == "star", "the reference's pairs are stars");
        require(map->colorMap == "viridis-reversed" && map->colorBands > 0, "a banded viridis pseudospectrum");
        require(!both.notes.empty() && both.notes[0].find("fitted \\lambda") != std::string::npos, "the leading fitted eigenvalue is noted");
        require(find(both, "L2 eigenvalues") == nullptr || !find(both, "L2 eigenvalues")->fillArea, "no region fill under a pseudospectrum");

        // The same lambda lattice on the discrete plane: not a lattice in mu, so it is resampled onto one.
        over.timeDomain = "discrete";
        const auto inMu = dsl::buildSpectrumPayload(fitPath, over).figures.at(0);
        const auto* resampled = find(inMu, "pseudospectrum");
        require(resampled && resampled->x.size() > 100 && resampled->y.size() > 100, "the rates lattice is resampled in mu");
        std::size_t finite = 0;
        for (const double v : resampled->z) finite += std::isfinite(v);
        require(finite > resampled->z.size() / 4 && finite < resampled->z.size(), "values inside the computed region, blank outside");
        std::filesystem::remove(fitPath);
        std::filesystem::remove(path);
        std::cout << "spectrum view tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "spectrum view tests failed: " << error.what() << "\n";
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
        return 1;
    }
}
