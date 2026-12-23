#pragma once
// The torus pane's data: the attractors and periodic orbits of one sweep point on a grid of drive phases (contract
// "dynsyslab.torus-sections/1", core/TorusSections.hpp). The torus plot and the section plot both read it, so turning the
// section plane (a drive angle) redraws both from the same numbers; nothing is integrated in the Viewer.
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Plot3D.hpp"

#include <dynsyslab/core/SectionGrid.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace dsl {

using SectionGrid = dynsyslab::core::SectionGrid;

// What the torus and the section plot draw besides the selected trajectory (TorusLegend.hpp switches it; the animation's
// encoder reads it from its own thread).
// They start as resources/settings/torus-sections.json says (torusDisplay).
struct TorusDisplay { std::atomic<bool> all{true}, unstable{false}, directions{false}, phases{false}, bifurcations{false}, basins{false}; };
[[nodiscard]] std::shared_ptr<TorusDisplay> torusDisplay();

struct TorusSectionData {
    struct Direction { double multiplier{}; SectionGrid field; };
    struct Orbit {
        std::size_t period{};
        std::string stability, critical, instability;
        bool attractor{}, selected{};        // selected: the selected attractor itself
        bool partner{};                      // met where an attractor bifurcates: its mirror image, a saddle, the orbit it came from
        std::vector<std::complex<double>> multipliers;
        SectionGrid loop;
        std::vector<Direction> directions;
        std::vector<Plot3DPoint> curve;      // the closed orbit on the torus
    };
    struct Attractor {
        SectionGrid grid;
        bool selected{};
        std::size_t period{};                // 0: chaotic or quasi-periodic
        std::vector<Plot3DPoint> curve;      // the last periods on the torus, finely sampled
    };
    // Where an attractor drawn here flips, folds or forks as the parameter changes: the orbit there and its section ordinates.
    struct Bifurcation { std::string kind; double parameter{}; std::size_t period{}; std::vector<double> ordinates; };
    std::vector<Bifurcation> bifurcations;
    // The basins on the sweep's own section: for each cell, the attractor its state settles on (-1: undecided), rate by rate upwards
    // and the angle over one turn from -wrap / 2. Empty when there are none.
    struct Basins { std::size_t columns{}, rows{}; double low{}, high{}; std::vector<int> labels; } basins;
    std::string axis;                        // name of the swept parameter
    double parameter{}, wrap{}, drivePhase{}, majorRadius{}, minorRadius{};
    std::size_t component{}, dimension{};
    std::vector<Attractor> attractors;
    std::vector<Orbit> orbits;
    bool hasAll{}, hasUnstable{}, hasBifurcations{}, hasBasins{};   // whether the solver looked for them
    std::shared_ptr<const TorusDisplay> display = std::make_shared<TorusDisplay>();
    // The bifurcation diagram's colours of the recorded periods (0xRRGGBB, one for each period of each attractor and orbit), as
    // its colour mode shows them now. The encoder reads them from its thread, so a new mode replaces the whole object.
    struct Colours { std::vector<std::vector<std::uint32_t>> attractors, orbits; };
    void setColours(std::shared_ptr<const Colours> colours) const { std::atomic_store(&colours_, std::move(colours)); }
    [[nodiscard]] std::shared_ptr<const Colours> colours() const { return std::atomic_load(&colours_); }
    // The section ordinates of a grid at the sweep's own drive phase: what the diagram plots, period by period.
    [[nodiscard]] std::vector<double> ordinates(const SectionGrid& grid) const;
    [[nodiscard]] std::size_t curveSamplesPerPeriod(const SectionGrid& grid) const { return grid.phases * 4; }

    // Which attractors belong to the components selected in the diagram, one flag for each attractor and each orbit; none: nothing is
    // selected there, and the picked attractor is shown. "All attractors" shows every one whatever the selection.
    struct Chosen { std::vector<char> attractors, orbits; };
    void setChosen(std::shared_ptr<const Chosen> chosen) const { std::atomic_store(&chosen_, std::move(chosen)); }
    [[nodiscard]] bool drawn(const Attractor& attractor) const {
        const auto chosen = std::atomic_load(&chosen_);
        return display->all || (chosen ? chosen->attractors.at(std::size_t(&attractor - attractors.data())) != 0 : attractor.selected);
    }
    // The selected orbit is drawn as the selected attractor, not a second time.
    [[nodiscard]] bool drawn(const Orbit& orbit) const {
        if (orbit.selected) return false;
        if (!orbit.attractor) return display->unstable || (orbit.partner && display->bifurcations);
        const auto chosen = std::atomic_load(&chosen_);
        return display->all || (chosen && chosen->orbits.at(std::size_t(&orbit - orbits.data())));
    }
    [[nodiscard]] bool selectedDrawn() const {
        return std::any_of(attractors.begin(), attractors.end(), [this](const auto& a) { return a.selected && drawn(a); });
    }
    // Drive angle psi = 2 pi t / T + phase of the sample (the sweep's own sections are at psi = drivePhase) <-> period fraction.
    [[nodiscard]] double fraction(double driveAngle) const;
    [[nodiscard]] double angleOf(double fraction) const;
    [[nodiscard]] Plot3DPoint onTorus(double stateValue, double driveAngle) const;
    // The section points of attractor i, as torus points, for the last `count` periods.
    [[nodiscard]] std::vector<Plot3DPoint> torusSection(std::size_t attractor, double driveAngle, std::size_t count) const;
    [[nodiscard]] std::vector<Plot3DPoint> orbitTorusPoints(const Orbit& orbit, double driveAngle) const;
    // The state range of what is drawn (for the section plot's axis).
    [[nodiscard]] std::pair<double, double> rateRange() const;
    [[nodiscard]] std::size_t rateComponent() const { return component == 0 && dimension > 1 ? 1 : 0; }
private:
    mutable std::shared_ptr<const Colours> colours_;
    mutable std::shared_ptr<const Chosen> chosen_;
};

[[nodiscard]] std::shared_ptr<TorusSectionData> parseTorusSections(const dynsyslab::core::json::Value& document);

}  // namespace dsl
