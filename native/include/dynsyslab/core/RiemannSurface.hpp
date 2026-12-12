#pragma once
// The Riemann surface of the inverse of a holomorphic map f, and functions pulled back onto it.
//
// The surface of f^{-1} is the graph {(z, w) : w = f(z)}. The coordinate z covers it once, so on the surface the inverse
// is single valued: (z, w) -> z. The projection (z, w) -> w is a covering of the w-plane away from the critical values
// f(z), f'(z) = 0, where sheets meet (Forster, Lectures on Riemann Surfaces, Springer 1981, sections 1, 4 and 5). A
// function g of z, or h(w) pulled back as h(f(z)), is therefore sampled directly on a grid of z with no branch cuts.
//
// Paths in the w-plane are lifted by predictor-corrector continuation (Allgower and Georg, Introduction to Numerical
// Continuation Methods, SIAM 2003). Lifting a loop permutes the preimages of its base point: the monodromy. When the only
// critical values are 0 and 1 (a Belyi map; Belyi 1980, Math. USSR Izv. 14:247-256), the lifts of the segment [0, 1] are
// Grothendieck's dessin d'enfant (Esquisse d'un programme, 1984).
//
// Maps are written in the expression language (AnalyticExpression.hpp) in z and the imaginary unit i, using only the
// operations with a complex extension. log and noninteger powers take the principal branch, so f should be single valued
// (a polynomial, rational function, exp, sin, ...): log z is the surface of f = exp.
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/GridFieldArchive.hpp>

#include <array>
#include <complex>
#include <string>
#include <vector>

namespace dynsyslab::core {

// f(z) and an optional function g(z, w) on the surface.
class HolomorphicMap {
public:
    explicit HolomorphicMap(const std::string& f, const std::string& g = "z");
    [[nodiscard]] std::complex<double> operator()(std::complex<double> z) const;
    [[nodiscard]] std::complex<double> derivative(std::complex<double> z) const;
    [[nodiscard]] std::complex<double> function(std::complex<double> z) const;  // g(z, f(z))

private:
    AnalyticExpression::ComplexFunction f_, g_;
};

// A part of the z-plane: a rectangle (a = Re z, b = Im z) or a sector of an annulus (a = |z|, b = arg z).
struct ZChart {
    bool polar{};
    double aLower{-2}, aUpper{2}, bLower{-2}, bUpper{2};
    std::size_t aPoints{101}, bPoints{101};
    [[nodiscard]] std::complex<double> z(double a, double b) const;
    [[nodiscard]] bool contains(std::complex<double> z) const;
};

// Roots of f(z) = w inside the chart (Newton from a lattice of seeds), ordered by (Im z, Re z). A multiple root
// appears once. Roots of a function with infinitely many (exp) are those the chart holds.
[[nodiscard]] std::vector<std::complex<double>> preimages(const HolomorphicMap& map, std::complex<double> w,
                                                          const ZChart& chart);
// Zeros of f' inside the chart: the points where sheets meet; their images are the branch values.
[[nodiscard]] std::vector<std::complex<double>> criticalPoints(const HolomorphicMap& map, const ZChart& chart);

// The lift of the w-path starting at z0 (f(z0) = path.front()), one point per path point. Steps are halved while the
// corrector does not stay on the branch; throws where the path runs into a critical value.
[[nodiscard]] std::vector<std::complex<double>> liftPath(const HolomorphicMap& map,
                                                         const std::vector<std::complex<double>>& path,
                                                         std::complex<double> z0);

// The loop w = centre + radius e^{it}, once counterclockwise from t = 0: where each preimage of centre + radius ends.
// permutation[k] is the index of the preimage the lift from preimage k reaches, or -1 when it leaves the chart's set.
struct Monodromy {
    std::complex<double> centre;
    double radius{};
    std::vector<std::complex<double>> fibre;
    std::vector<int> permutation;
    std::vector<std::vector<std::complex<double>>> lifts;  // in z
};
[[nodiscard]] Monodromy monodromy(const HolomorphicMap& map, std::complex<double> centre, double radius,
                                  const ZChart& chart, std::size_t points = 721);

// The lifts of the open segment from w0 to w1 (ends approached to 1e-9 of its length): for a Belyi map and the segment
// [0, 1], the edges of its dessin.
[[nodiscard]] std::vector<std::vector<std::complex<double>>> liftSegment(const HolomorphicMap& map,
                                                                         std::complex<double> w0,
                                                                         std::complex<double> w1, const ZChart& chart,
                                                                         std::size_t points = 401);

// The surface sampled on the chart: a grid field with outputs "w" = f(z) and "g". Its metadata "riemann" records the
// expressions, the chart and `height`, the third coordinate of the drawn surface over the w-plane: "re_z" or "im_z".
[[nodiscard]] GridFieldSeries riemannSurface(const std::string& f, const std::string& g, const ZChart& chart,
                                             const std::string& height);

}  // namespace dynsyslab::core
