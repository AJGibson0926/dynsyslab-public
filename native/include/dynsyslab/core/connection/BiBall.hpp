#pragma once
// Rigorous arithmetic on analytic functions of two variables: a polynomial of total degree <= n in (x - cx, y - cy) with
// double coefficients, plus a ball of radius `err` in the weighted l1 norm of the closed bidisc |x - cx| <= rx,
// |y - cy| <= ry,
//
//     ||f|| = sum_{i,j} |f_ij| rx^i ry^j .
//
// The norm is a Banach algebra norm (||fg|| <= ||f|| ||g||) and dominates the supremum on the bidisc, so sums, products,
// compositions and evaluations close on "polynomial + ball" with rigorous bounds. This is the two-variable form of the
// one-variable algebra of core/certify/BallSeries.hpp, the analytic-norm arithmetic of Lanford (1982, Bull. Amer. Math.
// Soc. 6:427), Eckmann, Koch & Wittwer (1984, Mem. Amer. Math. Soc. 47 no. 289) and Koch, Schenkel & Wittwer (1996, SIAM
// Rev. 38:565), and of the bidisc spaces A_beta(rho) of Gaidashev & Johnson (2015, arXiv:1412.5900, Definition 1.2), with
// anisotropic radii. Coefficients are plain doubles (midpoints); every floating-point rounding is swept into `err` by the
// standard a-priori bounds for sums and dot products (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed.,
// SIAM 2002, sec. 3.1), so no rounding mode is changed. Validated inversion and implicit solves use the radii-polynomial
// form of the Newton-Kantorovich theorem (van den Berg & Lessard 2015, Notices Amer. Math. Soc. 62:1057).
#include <dynsyslab/numerics/Interval.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core::connection {

using numerics::Interval;

// The closed bidisc |x - cx| <= rx, |y - cy| <= ry (complex x, y).
struct Bidisc {
    double cx{0}, cy{0}, rx{1}, ry{1};
};

class BiBall {
public:
    BiBall() = default;
    BiBall(int degree, Bidisc domain);   // the zero function

    static BiBall constant(int degree, Bidisc domain, Interval value);
    // a + b (x - cx) (which = 0) or a + b (y - cy) (which = 1).
    static BiBall affine(int degree, Bidisc domain, int which, Interval a, Interval b);

    [[nodiscard]] int degree() const { return n_; }
    [[nodiscard]] const Bidisc& domain() const { return d_; }
    [[nodiscard]] std::size_t size() const { return c_.size(); }
    [[nodiscard]] std::size_t index(int i, int j) const;   // i + j <= degree
    [[nodiscard]] double coefficient(int i, int j) const { return c_[index(i, j)]; }
    double& coefficient(int i, int j) { return c_[index(i, j)]; }
    [[nodiscard]] const std::vector<double>& coefficients() const { return c_; }
    std::vector<double>& coefficients() { return c_; }
    // Enclosure of the true Taylor coefficient: |f_ij - c_ij| <= err / (rx^i ry^j).
    [[nodiscard]] Interval enclosure(int i, int j) const;

    [[nodiscard]] double weight(int i, int j) const;   // rx^i ry^j, rounded up
    [[nodiscard]] double weightLow(int i, int j) const;   // rx^i ry^j, rounded down
    [[nodiscard]] double polyNorm() const;   // sum |c_ij| rx^i ry^j, rounded up
    [[nodiscard]] double norm() const;       // polyNorm() + err: bounds ||f|| and sup |f| on the bidisc

    double err{0};

private:
    int n_{0};
    Bidisc d_{};
    std::vector<double> c_;
};

// Unit roundoff bound used for sums of two doubles (u = 2^-53, doubled to absorb the rounding of the weights).
inline constexpr double kRound = 2.220446049250313e-16;

BiBall operator+(const BiBall& a, const BiBall& b);
BiBall operator-(const BiBall& a, const BiBall& b);
BiBall operator-(const BiBall& a);
BiBall operator*(const BiBall& a, const BiBall& b);
BiBall operator*(Interval s, const BiBall& a);
BiBall operator+(const BiBall& a, Interval s);
// The same function on a different degree (higher terms moved into err) or with extra zero terms.
BiBall withDegree(const BiBall& a, int degree);
// The same function measured on a smaller bidisc with the same centre (norms only decrease; checked).
BiBall onSmallerDomain(const BiBall& a, double rx, double ry);
// f with the error ball widened by r.
BiBall widened(BiBall a, double r);

// Values: f(x, y) for real or complex-real points |x - cx| <= rx, |y - cy| <= ry given as intervals.
Interval evaluate(const BiBall& f, Interval x, Interval y);
// d/dx f and d/dy f at a point strictly inside the bidisc (the ball through a Cauchy estimate).
Interval evaluateDx(const BiBall& f, Interval x, Interval y);
Interval evaluateDy(const BiBall& f, Interval x, Interval y);
// d^a/dx^a d^b/dy^b f at a point strictly inside (where a or b > 0): the ball part by the product Cauchy bound
// err a! b! binomialSup(a, tx) binomialSup(b, ty) / (rx^a ry^b).
Interval evaluateDerivative(const BiBall& f, Interval x, Interval y, int a, int b);

// Composition f(q1, q2) where f lives on its bidisc D and q1, q2 on a common bidisc D'. Requires
// ||q1 - cx|| <= rx and ||q2 - cy|| <= ry in D' (throws std::domain_error otherwise). The result lives on D' with the degree
// of q1. dx / dy select the partial derivative of f (0 or 1 each); a derivative needs the strict inequality and costs the
// Cauchy factor sup_k k t^(k-1) / r, t = ||q - c|| / r.
BiBall compose(const BiBall& f, const BiBall& q1, const BiBall& q2, int dx = 0, int dy = 0);
// The polynomial part only (no rigour; for Newton iterations on approximate data).
BiBall composeFloat(const BiBall& f, const BiBall& q1, const BiBall& q2, int dx = 0, int dy = 0);
// f re-expanded about the centre of a bidisc E inside f's bidisc (|E.cx - cx| + E.rx <= rx, likewise in y), at the given
// degree: the composition of f with the identity of E. Rigorous (the restriction is bounded: ||f|E||_E <= ||f||); float
// when rigorous is false.
BiBall restrictTo(const BiBall& f, const Bidisc& E, int degree, bool rigorous = true);

// 1/g, validated: from an approximate inverse p, theta = ||1 - p g|| < 1 gives ||1/g - p|| <= ||p|| theta / (1 - theta).
BiBall reciprocal(const BiBall& g);

// The branch xi on D' of f(xi, y) = u near the approximate solution xi0 (a polynomial on D'), validated by the
// Newton-Kantorovich (radii polynomial) test Y + Z r < r with Y = ||A (f(xi0, y) - u)||, Z = ||1 - A f_x(xi0 + B_r, y)||,
// A an approximate inverse of f_x(xi0, y). Throws std::domain_error if no radius passes.
struct ImplicitSolution {
    BiBall xi;          // xi0 with err = r
    double Y{}, Z{}, r{};
};
ImplicitSolution solveFirstArgument(const BiBall& f, const BiBall& u, const BiBall& y, const BiBall& xi0);
// Float Newton for the same equation from a constant starting value (no rigour).
BiBall solveFirstArgumentFloat(const BiBall& f, const BiBall& u, const BiBall& y, double start, int iterations = 40);

}  // namespace dynsyslab::core::connection
