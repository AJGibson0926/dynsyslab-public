#pragma once
// One-dimensional maps of an interval or of the circle, with what is known about them exactly: the catalogue behind the
// `map` family of the system library and the ergodic-theory tools (core/IntervalErgodicTheory.hpp).
//
// Families (formulas in docs/architecture/INTERVAL_MAPS.md):
//   logistic r x (1 - x) (May 1976, Nature 261:459); tent s min(x, 1 - x); doubling / Bernoulli b x mod 1;
//   beta beta x mod 1 (Renyi 1957, Acta Math. Acad. Sci. Hungar. 8:477; Parry 1960, ibid. 11:401); Gauss 1/x mod 1;
//   sine a sin(pi x); cubic a x^3 + (1 - a) x; circle (Arnold 1961, Izv. Akad. Nauk SSSR 25:21)
//   theta + Omega - K/(2 pi) sin(2 pi theta) mod 1; Manneville-Pomeau x + x^(1 + alpha) mod 1 (Pomeau & Manneville
//   1980, Commun. Math. Phys. 74:189); Chebyshev T_n(x) = cos(n arccos x) (Adler & Rivlin 1964, Proc. AMS 15:794);
//   unimodal maps of degree z, 1 - a |x|^z (Collet & Eckmann 1980, Iterated Maps on the Interval); and the Lorenz-like map
//   sign(x) (a |x|^nu - 1) with two increasing branches (Guckenheimer & Williams 1979, Publ. Math. IHES 50:59).
//
// Floating point fails two ways on these maps, and each has its remedy here.
//  - Rounding onto a repelling fixed point at an end of the domain. A point within 1e-16 of the end rounds onto it and stays
//    (the critical value of 1 - 2|x|^z lands on the repelling fixed point -1; of the logistic map at r = 4, on 1 and then
//    on 0). MapPoint carries the distance to the end, `gap`, computed without cancellation (log1p and expm1), so orbits
//    leave the end as they should. For z >= 4 the bias would otherwise exceed ln 2, which Pesin's formula forbids.
//  - Maps that are exact bit shifts in binary arithmetic (2 x mod 1, the tent map at s = 2) send every double to 0 within
//    about 60 steps (Lanford 1998, Experiment. Math. 7:317), and a double's continued fraction ends, so the Gauss map
//    reaches 0 too. These orbits get a uniform jitter of 2^-50 per step: a
//    pseudo-orbit of a uniformly expanding map, shadowed by a true orbit (Anosov 1967, Proc. Steklov Inst. 90; Bowen
//    1975, J. Differential Equations 18:333), so its statistics are those of the map.
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// A point and its distance to the nearer end of the domain where that end is a trap (lower end when `atLower`).
struct MapPoint {
    double x{};
    double gap{};          // |x - end| carried exactly; equal to the naive value away from the ends
    bool atLower{false};   // the end measured from is the lower one
};

struct IntervalMapParameter {
    std::string name;
    double value{};
    double minimum{}, maximum{};
    std::string description;
};

struct IntervalMapFacts {
    // Exact invariant density of the absolutely continuous invariant measure, when known in closed form for these
    // parameters (normalized on the domain); its formula in LaTeX.
    std::function<double(double)> density;
    std::string densityFormula;
    std::optional<double> lyapunov;            // of that measure
    std::optional<double> topologicalEntropy;  // +infinity for countably many full branches
    std::string source;                        // citation of the facts
};

struct IntervalMapDescriptor {
    std::string identifier;   // e.g. "logistic_map"
    std::string label;
    std::string formula;      // LaTeX
    std::vector<IntervalMapParameter> parameters;
    double defaultStart{};
    std::string reference;
};

class IntervalMap {
public:
    IntervalMap(std::string identifier, std::map<std::string, double> parameters);

    [[nodiscard]] const std::string& identifier() const { return identifier_; }
    [[nodiscard]] double parameter(const std::string& name) const;
    [[nodiscard]] const std::map<std::string, double>& parameters() const { return parameters_; }
    [[nodiscard]] double lower() const { return lower_; }
    [[nodiscard]] double upper() const { return upper_; }
    [[nodiscard]] bool circle() const { return circle_; }   // values are taken mod the domain

    [[nodiscard]] double apply(double x) const;
    [[nodiscard]] double derivative(double x) const;
    [[nodiscard]] double logDerivative(const MapPoint& point) const;   // ln |f'|, from the carried gap near the ends
    [[nodiscard]] MapPoint point(double x) const;                      // a point with its gap
    // One step with the gap carried; `jitter` draws are used only by bit-shift maps (see the header comment).
    [[nodiscard]] MapPoint step(const MapPoint& point, std::uint64_t& jitter) const;
    [[nodiscard]] bool jittered() const { return jitter_; }

    // Points of (lower, upper) where f turns or jumps: the ends of its laps, in order. Empty for Gauss (infinitely many).
    [[nodiscard]] std::vector<double> cuts() const;
    [[nodiscard]] bool finitelyManyLaps() const { return identifier_ != "gauss_map"; }
    // One-sided limits of f at a cut (from below and from above).
    [[nodiscard]] double limitBelow(double cut) const;
    [[nodiscard]] double limitAbove(double cut) const;
    // f increasing on the lap containing x.
    [[nodiscard]] bool increasingAt(double x) const { return derivative(x) > 0; }
    // The single turning point of a unimodal map (one interior critical point, no jumps), if it is one.
    [[nodiscard]] std::optional<double> turningPoint() const;
    // The lift of a circle map (no reduction mod 1), for rotation numbers.
    [[nodiscard]] double lift(double x) const;

    [[nodiscard]] IntervalMapFacts facts() const;

private:
    std::string identifier_;
    std::map<std::string, double> parameters_;
    double lower_{0}, upper_{1};
    bool circle_{false}, jitter_{false};
    MapPoint reduce(double x) const;
};

// The catalogue, in display order.
const std::vector<IntervalMapDescriptor>& intervalMapCatalogue();
const IntervalMapDescriptor& intervalMapDescriptor(const std::string& identifier);
bool isIntervalMap(const std::string& identifier);

// Orbit samples x_n, n = transient .. transient + count - 1, from x0, with gaps carried and seeded jitter.
std::vector<double> intervalMapOrbit(const IntervalMap& map, double x0, std::size_t transient, std::size_t count,
                                     std::uint64_t seed = 1);
// The same, as points (with gaps), for statistics that need ln |f'| near the ends.
std::vector<MapPoint> intervalMapPoints(const IntervalMap& map, double x0, std::size_t transient, std::size_t count,
                                        std::uint64_t seed = 1);

}  // namespace dynsyslab::core
