#pragma once
// Rigorous arithmetic on analytic functions of up to four complex variables: a polynomial with double coefficients in
// (x_k - c_k), tensor degree <= cap_k in each variable, plus a ball of radius `err` in the weighted l1 norm of the closed
// polydisc |x_k - c_k| <= r_k,
//
//     ||f|| = sum_alpha |f_alpha| r^alpha .
//
// This is the n-variable form of core/connection/BiBall.hpp and of the one-variable algebra of core/certify/BallSeries.hpp:
// the analytic-norm arithmetic of Lanford (1982, Bull. Amer. Math. Soc. 6:427), Eckmann, Koch & Wittwer (1984, Mem. Amer.
// Math. Soc. 47 no. 289) and Koch, Schenkel & Wittwer (1996, SIAM Rev. 38:565). The norm is a Banach algebra norm and
// dominates the supremum on the polydisc, so sums, products and compositions close on "polynomial + ball". Coefficients are
// doubles (midpoints); every rounding is swept into `err` (compensated dot products, Ogita, Rump & Oishi 2005, SIAM J. Sci.
// Comput. 26:1955; Higham 2002, sec. 3.1), so no rounding mode is changed. The Cauchy estimates for derivatives follow
// Makino & Berz (2003, Int. J. Pure Appl. Math. 4:379). Used by core/ndim/RkStep.hpp (docs/architecture/RK_ENCLOSURE.md).
#include <dynsyslab/numerics/Interval.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace dynsyslab::core::ndim {

using numerics::Interval;
inline constexpr int kMaxVars = 4;
inline constexpr double kRound = 2.220446049250313e-16;   // 2 u, u = 2^-53

// Per-domain tables: weights r^alpha rounded up and down, exponent vectors, strides.
struct PolyTables {
    std::size_t n{0};
    std::array<std::size_t, kMaxVars> stride{};
    std::vector<double> wUp, wDown;
    std::vector<std::array<std::int16_t, kMaxVars>> exps;
};

// The polydisc |x_k - c_k| <= r_k (k < nv) with tensor degree caps and, in addition, a cap `total` on the sum of the
// exponents of variables 0 and 1 (the Taylor series of the maps decay with the total degree in (x, y), so this keeps about
// half of the coefficients of the tensor box). Unused variables have cap 0 and radius 1.
struct PolyDomain {
    int nv{3};
    int total{1 << 20};
    std::array<double, kMaxVars> c{}, r{1, 1, 1, 1};
    std::array<int, kMaxVars> cap{};
    std::shared_ptr<const PolyTables> t;
    static PolyDomain make(int nv, std::array<double, kMaxVars> c, std::array<double, kMaxVars> r, std::array<int, kMaxVars> cap, int total = 1 << 20);
    // The same centre, with radii r' and caps' (tables rebuilt).
    [[nodiscard]] PolyDomain with(std::array<double, kMaxVars> radii, std::array<int, kMaxVars> caps, int newTotal = -1) const;
    [[nodiscard]] bool allows(const std::array<std::int16_t, kMaxVars>& e) const {
        for (int k = 0; k < kMaxVars; ++k) if (e[std::size_t(k)] > cap[std::size_t(k)]) return false;
        return e[0] + e[1] <= total;
    }
    [[nodiscard]] std::size_t size() const { return t->n; }
    [[nodiscard]] bool sameAs(const PolyDomain& o) const;
};

class PolyBall {
public:
    PolyBall() = default;
    explicit PolyBall(const PolyDomain& d);   // the zero function
    static PolyBall constant(const PolyDomain& d, Interval value);
    // offset + scale * x_k, with x_k the variable itself (not x_k - c_k).
    static PolyBall variable(const PolyDomain& d, int k, Interval offset, Interval scale);

    [[nodiscard]] const PolyDomain& domain() const { return d_; }
    [[nodiscard]] std::size_t size() const { return c_.size(); }
    [[nodiscard]] const std::vector<double>& coefficients() const { return c_; }
    std::vector<double>& coefficients() { return c_; }
    [[nodiscard]] double coefficient(std::size_t i) const { return c_[i]; }
    [[nodiscard]] std::size_t index(const std::array<int, kMaxVars>& a) const;
    [[nodiscard]] double polyNorm() const;   // sum |c_alpha| r^alpha, rounded up
    [[nodiscard]] double norm() const;       // polyNorm() + err: bounds ||f|| and sup |f| on the polydisc
    // Norm of the part of the polynomial whose exponent in variable k is >= 1 (the part that vanishes at x_k = c_k).
    [[nodiscard]] double normWithFactor(int k) const;
    double err{0};

private:
    PolyDomain d_;
    std::vector<double> c_;
};

PolyBall operator+(const PolyBall& a, const PolyBall& b);
PolyBall operator-(const PolyBall& a, const PolyBall& b);
PolyBall operator-(const PolyBall& a);
PolyBall operator*(const PolyBall& a, const PolyBall& b);
PolyBall operator*(Interval s, const PolyBall& a);
PolyBall operator+(const PolyBall& a, Interval s);
inline PolyBall operator+(Interval s, const PolyBall& a) { return a + s; }
inline PolyBall operator-(const PolyBall& a, Interval s) { return a + (-s); }
inline PolyBall operator-(Interval s, const PolyBall& a) { return (-a) + s; }
// a with the error ball widened by r (r >= 0).
PolyBall widened(PolyBall a, double r);
// The same function on a polydisc with the same centre and smaller radii (checked), with new caps; terms beyond the caps move
// into err (their norm on the new polydisc).
PolyBall rebase(const PolyBall& a, const PolyDomain& dst);
// d/dx_k f on the smaller polydisc dst (r_k strictly smaller): the ball part by the Cauchy estimate err sup_m m t^(m-1)/r_k.
PolyBall derivative(const PolyBall& f, int k, const PolyDomain& dst);
// f(q_0, ..., q_{nv-1}): all q_k live on one polydisc; needs ||q_k - c_k|| <= r_k of f (throws std::domain_error otherwise).
PolyBall compose(const PolyBall& f, const std::array<PolyBall, kMaxVars>& q, bool checkDomain = true);
// Enclosure of f at a real or complex-real point (each x_k an interval with |x_k - c_k| <= r_k), the ball added.
Interval evaluate(const PolyBall& f, const std::array<Interval, kMaxVars>& x);
// Evaluation of d^a/dx_k^a f at a point strictly inside in variable k (Cauchy bound for the ball part).
Interval evaluateDerivative(const PolyBall& f, const std::array<Interval, kMaxVars>& x, int k, int order);
// 1/g validated: from an approximate inverse p (float Newton, built inside), theta = ||1 - p g|| < 1 gives
// ||1/g - p|| <= ||p|| theta / (1 - theta). Throws std::domain_error when theta >= 1.
PolyBall reciprocal(const PolyBall& g);
// A polynomial p with ||1 - p g|| small, by Newton iteration on the polynomial parts (no rigour; err = 0).
PolyBall approximateInverse(const PolyBall& g);
// The polynomial part only, as a ball with err = 0 (for approximate solutions that are validated afterwards).
PolyBall polynomialPart(PolyBall a);

}  // namespace dynsyslab::core::ndim
