// The spectrum view (src/SpectrumView.hpp) on a spectrum archive of no particular origin: pairs, a lattice and regions, in
// continuous and discrete time.
#include "../src/SpectrumView.hpp"

#include <dynsyslab/core/SpectrumArchive.hpp>

#include <cmath>
#include <filesystem>
#include <iostream>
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
        const auto continuous = dsl::buildSpectrumPayload(path, options);
        const auto& f = continuous.figures.at(0);
        require(f.xLabel == "\\mathrm{Re}\\,\\lambda", "the continuous plane");
        const auto* points = find(f, "lattice:  n_{0}");
        require(points && points->x.size() == 7, "lattice points to order 3: 3 + 4");
        const auto* fill = find(f, "L2 eigenvalues");
        require(fill && fill->fillArea && !fill->x.empty(), "the L2 region is a filled area");
        for (std::size_t k = 0; k < fill->x.size(); ++k) require(fill->x[k] <= 0.1 + 1e-12, "fill only inside Re lambda < 0.1");
        require(&f.traces.front() == fill, "the fill lies beneath everything");
        require(f.legendPlacement == "bottom", "the legend sits below the plane");
        const auto* line = find(f, "L2 continuous");
        require(line && std::abs(line->x.front() - 0.1) < 1e-12 && std::abs(line->x.back() - 0.1) < 1e-12, "the continuous line");
        require(find(f, "\\psi_{0}") && find(f, "\\psi_{1}"), "both pairs");

        options.timeDomain = "discrete";
        options.deltaT = 0.5;
        const auto discrete = dsl::buildSpectrumPayload(path, options);
        const auto& g = discrete.figures.at(0);
        require(g.xLabel == "\\mathrm{Re}\\,\\mu" && find(g, "unit circle"), "the discrete plane");
        const auto* circle = find(g, "L2 continuous");
        const double radius = std::exp(0.1 * 0.5);
        for (std::size_t k = 0; k < circle->x.size(); ++k)
            require(std::abs(std::hypot(circle->x[k], circle->y[k]) - radius) < 1e-9, "Re lambda = 0.1 is the circle |mu| = exp(0.1 dt)");
        const auto* pair = find(g, "\\psi_{0}");
        require(std::abs(std::hypot(pair->x[0], pair->y[0]) - std::exp(-0.05)) < 1e-12, "a pair at exp(lambda dt)");
        bool noFunctions = false;
        auto asked = options;
        asked.timeDomain = ""; asked.latticeFunctions = {{2, 0}};
        try { (void)dsl::buildSpectrumPayload(path, asked); } catch (const std::invalid_argument&) { noFunctions = true; }
        require(noFunctions, "lattice eigenfunctions need a K-ROM's eigenfunctions");
        bool refused = false;
        auto stepless = options;
        stepless.deltaT = 0;
        try { (void)dsl::buildSpectrumPayload(path, stepless); } catch (const std::invalid_argument&) { refused = true; }
        require(refused, "discrete time needs a step");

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
        require(find(both, "\\psi_{0}") && find(both, "|\\mu|") == nullptr, "the reference's pairs, in lambda");
        const auto* crosses = find(both, "fitted eigenvalues");
        require(crosses && crosses->markerShape == "large-cross", "fitted eigenvalues are bold crosses");
        require(std::abs(crosses->x[0] + 0.12) < 1e-9 && std::abs(crosses->y[0] - 2.0) < 1e-9, "the fit's eigenvalue at its rate");
        const auto* star = find(both, "exact \\psi_{0}");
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
