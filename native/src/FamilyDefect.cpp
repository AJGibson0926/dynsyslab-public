// The defect of the family certificate: sup over the boundary of D_out of |f_p - g - P_p| for every complex parameter p of the
// disc at once (core/FamilyCertificate.hpp; docs/architecture/FAMILY_CERTIFICATE.md). As in ForwardChart.cpp, the maximum
// principle puts the sup of the analytic function f - g - P on the boundary of D_out, and the argument principle on the
// boundary of Sigma gives univalence of X (Ahlfors 1979); the models are those of core/ComplexTaylorModel.hpp (Makino & Berz
// 2003), g is the certified fixed point of Lanford's operator (Lanford 1982) through core/ForwardChart.hpp.
#include <dynsyslab/core/FamilyCertificate.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;
constexpr double kSafe = 1 + 1e-9;

// Lower and upper bounds of |w^2 - c| over the polydisc.
std::array<double, 2> squareDistance(const CTM& w, double c) {
    const CTM z = w * w + CInterval(-c);
    const double m = std::abs(z.coefficients()[0]), rad = (z.nonConstantNorm() + z.error) * kSafe;
    return {(m * (1 - 1e-15) - rad) / kSafe, (m * (1 + 1e-15) + rad) * kSafe};
}
DomainPosition position(const CTM& w, double rhoOut) {
    const auto b = squareDistance(w, 0.7);
    if (b[1] < rhoOut) return DomainPosition::Inside;
    if (b[0] > rhoOut) return DomainPosition::Outside;
    return DomainPosition::Boundary;
}
double magLower(const CInterval& z) {
    const auto low = [](const Interval& x) { return x.lo > 0 ? x.lo : (x.hi < 0 ? -x.hi : 0.0); };
    const double a = low(z.re), b = low(z.im);
    return numerics::roundDown(std::sqrt(numerics::roundDown(numerics::roundDown(a * a) + numerics::roundDown(b * b))));
}
CTM polyOf(const std::vector<double>& p, const CTM& t) {
    CTM r = CTM::constant(t.degree(), t.paramDegree(), Complex(0));
    for (std::size_t k = p.size(); k-- > 0;) r = r * t + CInterval(p[k]);
    return r;
}
}  // namespace

namespace {
// 1 / (v - c) as a model (z-independent), by the geometric series about its constant term to order 8 and its tail.
CTM inverseSpan(const CTM& c, const CTM& v) {
    const CTM D = v - c;
    const Complex d0 = D.coefficients()[0];
    const CInterval inv0 = CInterval(1.0) / CInterval(d0);
    const CTM e = inv0 * (D + CInterval(-d0));
    const double eta = e.supBound();
    if (!(eta < 0.5)) throw std::invalid_argument("family normalization: v - c varies too much");
    CTM s = CTM::constant(D.degree(), D.paramDegree(), Complex(1)), term = s;
    constexpr int K = 8;
    for (int k = 1; k <= K; ++k) { term = term * (-e); s = s + term; }
    s.error = (s.error + std::pow(eta, K + 1) / (1 - eta)) * kSafe;
    return inv0 * s;
}
}  // namespace

CTM familyChartCoordinate(const FamilyNormalization& n, const CTM& x) {
    const CTM c = reshapeModel(n.c, x.degree(), x.paramDegree()), v = reshapeModel(n.v, x.degree(), x.paramDegree());
    const CTM t = inverseSpan(c, v) * (x - c);
    if (n.h.empty()) return t;
    return t + (t * (t + CInterval(-1.0))) * polyOf(n.h, t);
}

CTM familyChartDerivative(const FamilyNormalization& n, const CTM& x) {
    // H' = h'(t) / (v - c), h'(t) = 1 + (2t - 1) P(t) + t (t - 1) P'(t)
    const CTM c = reshapeModel(n.c, x.degree(), x.paramDegree()), v = reshapeModel(n.v, x.degree(), x.paramDegree());
    const CTM inv = inverseSpan(c, v);
    const CTM t = inv * (x - c);
    CTM h1 = CTM::constant(t.degree(), t.paramDegree(), Complex(1));
    if (!n.h.empty()) {
        std::vector<double> dp;
        for (std::size_t k = 1; k < n.h.size(); ++k) dp.push_back(double(k) * n.h[k]);
        h1 = h1 + (CInterval(2.0) * t + CInterval(-1.0)) * polyOf(n.h, t);
        if (!dp.empty()) h1 = h1 + (t * (t + CInterval(-1.0))) * polyOf(dp, t);
    }
    return inv * h1;
}

FamilyNormalization restrictNormalization(const FamilyNormalization& n, double p0, double rp) {
    return {restrictParameter(n.c, p0, rp), restrictParameter(n.v, p0, rp), n.h};
}

DefectReport familyDefectOnCell(const FeigenbaumG& g, const FamilyNormalization& n, const HeadPolynomial& P, double p0, double rp,
                                const CTM& x, const CTM* f2, int m, double rhoOut, double half) {
    if (!(half > 0 && half * std::sqrt(2.0) < 1)) throw std::invalid_argument("family defect: the cell must lie inside the piece");
    DefectReport r;
    const double rad = half * std::sqrt(2.0) / m * (1 + 1e-9);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            const Complex zc(-half + (2 * i + 1) * half / m, -half + (2 * j + 1) * half / m);
            const CTM W = familyChartCoordinate(n, restrictModel(x, 0, 0, zc, rad));
            const DomainPosition pos = position(W, rhoOut);
            if (pos == DomainPosition::Inside) {
                ++r.inside;
                if (!f2) r.bound = INFINITY;
                continue;
            }
            if (pos == DomainPosition::Outside) { ++r.outside; continue; }
            ++r.boundary;
            if (!f2) { r.bound = INFINITY; continue; }
            const CTM V = familyChartCoordinate(n, restrictModel(*f2, 0, 0, zc, rad));
            const CTM e = V - gOf(g, W) - headPolynomialOf(P, W, p0, rp);
            r.bound = std::max(r.bound, e.supBound());
        }
    return r;
}

SegmentImage familySegmentImage(const FamilyNormalization& n, const CTM& x, Complex a, Complex b, int k, double rhoOut) {
    SegmentImage s;
    s.outsideMargin = INFINITY;
    std::vector<std::pair<double, double>> parts, todo;
    for (int i = k; i-- > 0;) todo.emplace_back(double(i) / k, double(i + 1) / k);
    while (!todo.empty()) {   // sub-segments halved until their circumdiscs lie in the unit disc
        const auto [t0, t1] = todo.back();
        todo.pop_back();
        const Complex zc = a + (b - a) * (0.5 * (t0 + t1));
        const double rad = std::abs(b - a) * (t1 - t0) / 2 * (1 + 1e-9);
        if (std::abs(zc) + rad <= 1 - 1e-12) { parts.emplace_back(t0, t1); continue; }
        if (t1 - t0 < 1e-9) throw std::domain_error("family segment: a segment reaches the unit circle");
        todo.emplace_back(0.5 * (t0 + t1), t1);
        todo.emplace_back(t0, 0.5 * (t0 + t1));
    }
    std::vector<Complex> mids;
    std::vector<double> angular;
    for (std::size_t i = 0; i < parts.size(); ++i) {
        const auto [t0, t1] = parts[i];
        const Complex zc = a + (b - a) * (0.5 * (t0 + t1));
        const double rad = std::abs(b - a) * (t1 - t0) / 2 * (1 + 1e-9);
        const CTM w = familyChartCoordinate(n, restrictModel(x, 0, 0, zc, rad));
        s.outsideMargin = std::min(s.outsideMargin, squareDistance(w, 0.7)[0] - rhoOut);
        const double centre = std::abs(w.coefficients()[0]), spread = (w.nonConstantNorm() + w.error) * kSafe;
        if (!(spread < centre)) throw std::domain_error("family segment: a segment image surrounds 0");
        s.maxHalfAngle = std::max(s.maxHalfAngle, std::asin(std::min(1.0, spread / centre)));
        const Complex u = (b - a) / std::abs(b - a) / (1 + 1e-9);
        const auto addPoint = [&](const Complex& wpt) {   // the value at p = 0
            const CInterval v = w.evaluate(0, wpt, 0);
            mids.push_back(v.mid());
            angular.push_back(std::asin(std::min(1.0, numerics::radius(v) * kSafe / magLower(v))));
        };
        if (i == 0) addPoint(-u);
        addPoint(u);
    }
    for (std::size_t i = 0; i + 1 < mids.size(); ++i) {
        s.argChange += std::arg(mids[i + 1] / mids[i]);
        s.argError += angular[i] + angular[i + 1];
    }
    s.argError = (s.argError + 1e-12 * mids.size()) * kSafe;
    return s;
}

}  // namespace dynsyslab::core
