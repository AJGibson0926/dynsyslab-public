#pragma once
// Jets: truncated multivariate Taylor polynomials with interval coefficients, in up to 4 variables to degree 3.
//
// A jet sum_{|alpha| <= d} c_alpha u^alpha encloses the Taylor coefficients c_alpha = D^alpha f / alpha! of a smooth map at
// every point of a set (each c_alpha is an interval). Truncated products and the compositions below are exact on Taylor
// coefficients (automatic differentiation: Rall, Automatic Differentiation, Lecture Notes in Comput. Sci. 120, 1981; Griewank
// & Walther, Evaluating Derivatives, 2nd ed., SIAM 2008, ch. 13), so with outward-rounded arithmetic (Interval.hpp) they give
// rigorous enclosures of derivatives up to order 3. They carry the higher variational equations of the validated integrator
// (the C^r Lohner algorithm: Wilczak & Zgliczynski, "C^r-Lohner algorithm", Schedae Informaticae 20 (2011) 9).
#include <dynsyslab/numerics/Interval.hpp>

#include <array>
#include <vector>

namespace dynsyslab::numerics {

constexpr int kJetMaxVariables = 4;
constexpr int kJetMaxDegree = 3;
constexpr int kJetCapacity = 35;   // monomials of degree <= 3 in 4 variables

// The monomials u^alpha of degree <= `degree` in `variables` variables, graded by degree (the constant first, then the
// variables in order, then degree 2, ...), with the truncated multiplication table.
struct JetSpace {
    int variables{}, degree{}, size{};
    std::vector<std::array<int, kJetMaxVariables>> exponents;
    std::vector<int> degrees;
    std::vector<std::array<int, 3>> products;   // (i, j, k): u^alpha_i u^alpha_j = u^alpha_k, degree <= `degree`
    std::vector<std::array<int, 2>> parent;      // for |alpha| >= 1: alpha = alpha_parent + e_variable
    [[nodiscard]] int index(const std::array<int, kJetMaxVariables>& exponent) const;   // -1 when absent
    [[nodiscard]] int variable(int v) const { return 1 + v; }
    [[nodiscard]] static const JetSpace& get(int variables, int degree);
};

struct Jet {
    const JetSpace* space{};
    std::array<Interval, kJetCapacity> c{};
    Jet() = default;
    explicit Jet(const JetSpace& s) : space(&s) {}   // the zero jet
    [[nodiscard]] static Jet constant(const JetSpace& s, Interval value);
    [[nodiscard]] static Jet variable(const JetSpace& s, Interval value, int v);   // value + u_v
    Interval& operator[](int i) { return c[std::size_t(i)]; }
    const Interval& operator[](int i) const { return c[std::size_t(i)]; }
    [[nodiscard]] int size() const { return space->size; }
};

Jet operator+(const Jet& a, const Jet& b);
Jet operator-(const Jet& a, const Jet& b);
Jet operator-(const Jet& a);
Jet operator*(const Jet& a, const Jet& b);      // truncated product
Jet operator*(Interval s, const Jet& a);
Jet& operator+=(Jet& a, const Jet& b);
// sin and cos of a jet together: sin(c0 + w) = sin c0 cos w + cos c0 sin w, with w nilpotent (no constant term).
void sinCos(const Jet& x, Jet& sine, Jet& cosine);
// Coefficientwise hull, inflation and interior inclusion (for a priori enclosures by Picard iteration).
Jet hull(const Jet& a, const Jet& b);
Jet inflate(const Jet& a, double relative, double absolute);
bool interiorSubset(const Jet& a, const Jet& b);
// The polynomials `outer` (one jet per output) evaluated at inner_v - inner_v(0): the jet of outer o inner when `outer`
// encloses the Taylor coefficients of the outer map at every point of a set containing inner's base points. Exact truncation.
std::vector<Jet> compose(const std::vector<Jet>& outer, const std::vector<Jet>& inner);
// outer with its first two variables replaced by Q u (Q a point 2x2 matrix, row-major) and its other variables kept.
std::vector<Jet> substituteLinear(const std::vector<Jet>& outer, const Mat2& q);

}  // namespace dynsyslab::numerics
