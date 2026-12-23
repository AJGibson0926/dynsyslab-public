#pragma once
// Validated pieces of the forward chart of a level map, for the certificate that puts a driven oscillator's level map into the
// box of Chapter Q (docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md, Theorem Q4). The forward chart of
// F = P^N is (pi o F, pi), pi the first coordinate of an affine frame; F is then Henon-like, (X, Y) -> (phi(X, Y), X)
// (de Carvalho, Lyubich & Martens, J. Stat. Phys. 121:611, 2005, section 3). Its one-dimensional part is read on the line
// p(s) = critical + s |lambda| e (where pi is constant): X(s) = (pi(F p(s)) - piC) / lambda and
// F2(s) = (pi(F^2 p(s)) - piC) / lambda, so that f = F2 o X^{-1}.
//
// Everything is a complex Taylor model (core/ComplexTaylorModel.hpp; Makino & Berz 2003) produced by the Lohner-type
// integrator of core/ComplexPeriodMap.hpp (Lohner 1987; Wilczak & Zgliczynski 2011), composed here with the certified
// Feigenbaum fixed point g of core/CertifiedRenormalization.cpp (Lanford 1982), extended beyond its disc by the functional
// equation g(x) = alpha g(g(x / alpha)). docs/architecture/FORWARD_CHART_CERTIFICATE.md describes the argument.
#include <dynsyslab/core/ComplexPeriodMap.hpp>

#include <array>
#include <cmath>
#include <complex>
#include <string>
#include <vector>

namespace dynsyslab::core {

// state = origin + a u + b e; pi(state) = a; X = (a - piC) / lambda; the line is critical + s |lambda| e.
struct ForwardChartFrame {
    std::array<double, 2> critical{}, origin{}, u{}, e{};
    double lambda{1}, piC{0};
};

// psi(c + w) = sum q_k w^k + E(w), |E| <= err for |w| <= rho; g(x) = psi(x^2). From the certified fixed point.
struct FeigenbaumG {
    std::vector<numerics::CInterval> q;
    double c{0.7}, rho{1.5}, err{0};
    numerics::Interval alpha{};
};
[[nodiscard]] FeigenbaumG certifiedFeigenbaumG();
// psi(Z) for a model with |Z - c| < rho on the whole polydisc (re-expanded about the model's constant term).
[[nodiscard]] CTM psiOf(const FeigenbaumG& g, const CTM& Z);
// g(X) = alpha psi(psi(X^2 / alpha^2)^2), the functional equation g = alpha g o g o (1/alpha); valid where both inner
// arguments stay in the disc of psi (checked), which covers D_out of Chapter Q.
[[nodiscard]] CTM gOf(const FeigenbaumG& g, const CTM& X);

// H(x) = h((x - c) / (v - c)), h(t) = t + t (t - 1) sum_k p_k t^k: affine normalization by critical point c and critical
// value v, then a holomorphic change fixing 0 and 1 (Chapter Q, section Q.8).
// With sliceRadius >= 0 the critical point is not an interval but the slice itself, c = sliceCenter + sliceRadius p, with p
// the slice parameter of the models: on the slice Y* = c(Y*) of the 1-D part (H(Y*) = 0) this is exact, and it keeps the
// correlation between c and the slice that an interval for c would lose.
struct ChartNormalization {
    numerics::Interval c{0}, v{1};
    std::vector<double> p;
    double sliceCenter{0}, sliceRadius{-1};
};
[[nodiscard]] CTM chartCoordinate(const ChartNormalization& n, const CTM& x);
// The model with its parameter-dependent part moved into the remainder (|p| <= 1): it then holds for every slice at once,
// and frees p for another use (a slice normalization with sliceCenter = c_mid, sliceRadius = c_rad makes p the critical
// point itself, so that the defect keeps its first-order dependence on c instead of an interval's worst case).
[[nodiscard]] CTM dropParameter(const CTM& m);
// m(z1, z2, p0 + rp p): the slices of a band (|p0| + rp <= 1), exact up to rounding (which goes into the remainder).
[[nodiscard]] CTM restrictParameter(const CTM& m, double p0, double rp);
// H'(x) as a model (for distortion bounds of the chart).
[[nodiscard]] CTM chartDerivative(const ChartNormalization& n, const CTM& x);

// m(c1 + r1 w1, c2 + r2 w2): the model on a smaller polydisc (|c_i| + r_i <= 1), by composition.
[[nodiscard]] CTM restrictModel(const CTM& m, std::complex<double> c1, double r1, std::complex<double> c2, double r2);

// X and F2 on the disc |s - center| <= radius of the line through the slice Y = y0 + yRadius p (p the model's parameter
// variable; z2 = (s - center) / radius; z1 does not enter). The line is critical + y0 lambda u + s |lambda| e.
struct LinePiece {
    CTM x, f2;
    std::array<CTM, 2> state;   // F(p(s)) in state coordinates (P^N on the piece)
    bool hasF2{false};
    std::string failure;     // why F2 could not be enclosed
    double seconds{0};
};
[[nodiscard]] LinePiece encloseLinePiece(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude,
                                         const ForwardChartFrame& frame, std::complex<double> center, double radius, double y0,
                                         double yRadius, const ComplexPeriodMapOptions& options);

// Where a model's chart coordinate W = H(X) lies relative to D_out = {w : |w^2 - c| < rhoOut}.
enum class DomainPosition { Inside, Outside, Boundary };
[[nodiscard]] DomainPosition positionOf(const ChartNormalization& n, const CTM& x, double rhoOut, double* margin = nullptr);

struct DefectReport {
    double bound{0};          // sup |H(F2) - g(H(X))| over the sub-discs that meet the boundary of D_out (0 if none)
    int inside{0}, outside{0}, boundary{0};
};
// The cell |Re z2|, |Im z2| <= half (a square inside the piece, half sqrt 2 < 1) is covered by the m x m circumdiscs of its
// sub-squares. f2 may be null only when no sub-disc meets the closure of D_out (F^2 must exist on the rest: else unbounded).
[[nodiscard]] DefectReport defectOnCell(const FeigenbaumG& g, const ChartNormalization& n, const CTM& x, const CTM* f2, int m,
                                        double rhoOut, double half, double cRho = 0.7);

// The image W = H(X) of the segment z2 in [a, b] (piece coordinates), in k sub-segments (halved near the unit circle): every sub-segment's image avoids
// the closure of D_out by `outsideMargin` (> 0 required), and the continuous change of arg W along the segment equals
// `argChange` within `argError`.
struct SegmentImage {
    double outsideMargin{0};
    double argChange{0}, argError{0}, maxHalfAngle{0};
};
[[nodiscard]] SegmentImage segmentImage(const ChartNormalization& n, const CTM& x, std::complex<double> a, std::complex<double> b,
                                        int k, double rhoOut, double cRho = 0.7);

// The real critical point of F2 on the real segment |z2| <= reach of a piece centred on the real axis: s* with F2'(s*) = 0,
// enclosed with uniqueness (F2'' != 0 on the enclosing interval); c = X(s*), v = F2(s*).
struct CriticalPoint {
    numerics::Interval z, c, v;      // z: the piece coordinate of s*
    double secondDerivativeLow{0};   // inf |F2''| (in z) on the interval
};
[[nodiscard]] CriticalPoint criticalPoint(const LinePiece& piece, double reach = 0.5);

// The critical point to the accuracy the box needs (ForwardChartCritical.cpp). F2' = d/ds A(F(p(s))), A = pi o F, is
// evaluated by the chain rule: the tangent of F o p from the piece's P^N model, the gradient of A from a second P^N enclosure on
// a thin 2-D polydisc about F(p(s*)), long along the tangent of F o p (both by Cauchy's estimate), which is far sharper than differentiating the P^{2N} model.
// A sign change of F2' on [s-, s+] with F2'' != 0 there (from the P^{2N} model) isolates s*; c = X(s*), v = A(F(p(s*))).
// Valid for every real slice of the piece (p real in [-1, 1]).
struct RefinedCritical {
    numerics::Interval s, c, v;
    double gradientError{0}, tangentError{0};
};
[[nodiscard]] RefinedCritical refineCriticalPoint(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude,
                                                  const ForwardChartFrame& frame, const LinePiece& piece, double center, double radius,
                                                  double gammaRadius, double gammaPerp,
                                                  const ComplexPeriodMapOptions& gammaOptions);

// --- The transverse part (ForwardChartSlab.cpp) ---
// A curved bidisc of the slab Phi^{-1}(D x D): Y = yc + ry z1, s = S(Y, xi) with xi = xc + rx z2, and the state
// critical + lambda Y u + s |lambda| e. S(Y, xi) = sum S[i][j] Y^i xi^j approximately inverts xi -> X on each slice, so that
// the cells of one xi-polyomino serve every slice Y.
struct SlabChart {
    std::complex<double> yc, xc;
    double ry{0}, rx{0};
    std::vector<std::vector<double>> S;
};
struct SlabPiece {
    CTM x, y, s;     // X = pi(F p), Y = pi(p) (normalised) and the line coordinate s on the piece (models in z1, z2)
    CTM yq, sq;      // F(p) = critical + lambda yq u + sq |lambda| e: the image in the coordinates of a straight piece
    double seconds{0};
};
// P^N on the piece (for every amplitude of the disc when its radius is positive). S[j][i] is the coefficient of Y^i xi^j (real). With S(Y, xi) = xi (S = {{0}, {1}}) the piece is straight:
// it then serves as a piece of the image cover.
[[nodiscard]] SlabPiece encloseSlabPiece(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude, const ForwardChartFrame& frame,
                                         const SlabChart& chart, const ComplexPeriodMapOptions& options);
// The model's z2-derivative polynomial (the remainder is handled by Cauchy's estimate by the caller).
[[nodiscard]] CTM derivativeZ2(const CTM& m);
// Bounds on the cell |Re z1|, |Im z1| <= h1, |Re z2|, |Im z2| <= h2 of a piece (h sqrt 2 < 1), for the Jacobian of the
// Henon-like map in the chart (Chapter Q, section Q.8): with A(p) = dX/ds at fixed Y (= dX/dz2 / ds/dz2), the chain rule gives
//   |det| = detP |H'(X(q))| |A(q)| / (|H'(Y(p))| |A(p)|),   q = F(p),
// so a p-piece supplies the infima (hYInf, slopeInf) and a straight piece containing q the suprema (hXSup, slopeSup).
// The cell is split into m^4 sub-boxes (m x m squares in each variable); only sub-boxes where H(X) can satisfy
// |w^2 - 0.7| <= rhoX and H(Y) |w^2 - 0.7| <= rhoY count (`relevant`; rho = inf drops a test). yq, sq bound the image
// coordinates over those sub-boxes.
// A bound that cannot be established is 0 (infima) or inf (suprema).
struct SlabCellBounds {
    int relevant{0}, total{0};
    double hYInf{INFINITY}, slopeInf{INFINITY}, hXSup{0}, slopeSup{0};
    numerics::CInterval yq, sq;
};
[[nodiscard]] SlabCellBounds slabCellBounds(const SlabPiece& piece, const ChartNormalization& n, double h1, double h2, int m, double rhoX,
                                            double rhoY);

}  // namespace dynsyslab::core
