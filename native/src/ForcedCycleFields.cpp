// Basin fields of an attracting forced cycle (ForcedPeriodicOrbits.hpp): cyclic index and slow principal eigenfunction.
// The slow eigenfunction of P^p at the cycle point x0 is psi(y) = lim_j mu^{-j} l.(P^{pj}(y) - x0), with l the left eigenvector
// of D P^p(x0) for the slow multiplier mu (Kvalheim & Revzen 2021, Physica D 425:132959, for its existence and uniqueness);
// the limit is reached once the orbit is close to x0, where the error is quadratic in the distance.
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

std::vector<double> difference(const std::vector<double>& a, const std::vector<double>& b, const StroboscopicSettings& s) {
    std::vector<double> d(a.size());
    for (std::size_t j = 0; j < a.size(); ++j) {
        d[j] = a[j] - b[j];
        for (const auto k : s.angles) if (k == j) d[j] -= 2 * 3.141592653589793 * std::round(d[j] / (2 * 3.141592653589793));
    }
    return d;
}

double norm(const std::vector<double>& d) {
    double s = 0;
    for (const double x : d) s += x * x;
    return std::sqrt(s);
}

}  // namespace

CycleField forcedCycleField(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                            const ForcedOrbit& orbit, const std::vector<std::vector<double>>& starts, std::size_t maxPeriods,
                            double captureRadius) {
    if (orbit.points.empty() || orbit.monodromy.size() != 4) throw std::invalid_argument("cycle field: needs a planar cycle");
    const std::size_t p = orbit.period;
    const auto& M = orbit.monodromy;
    const double tr = M[0] + M[3], det = M[0] * M[3] - M[1] * M[2], disc = tr * tr / 4 - det;
    if (disc < 0) throw std::invalid_argument("cycle field: complex multipliers (a focus); the slow eigenfunction is complex");
    const double r1 = tr / 2 + std::sqrt(disc), r2 = tr / 2 - std::sqrt(disc);
    CycleField out;
    out.period = p;
    out.slow = std::abs(r1) >= std::abs(r2) ? r1 : r2;
    out.fast = std::abs(r1) >= std::abs(r2) ? r2 : r1;
    if (!(std::abs(out.slow) < 1)) throw std::invalid_argument("cycle field: the cycle is not attracting");
    out.left = {out.slow - M[3], M[1]};   // l^T M = mu l^T
    if (norm(out.left) == 0) out.left = {M[2], out.slow - M[0]};
    const double n = norm(out.left);
    out.left = {out.left[0] / n, out.left[1] / n};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto& x : starts) {
        std::vector<double> y = x;
        int index = -1;
        double psi = nan;
        std::size_t steps = 0;
        for (std::size_t k = 0; k <= maxPeriods; ++k) {
            const auto d = difference(y, orbit.points[0], settings);
            if (norm(d) < captureRadius) {
                index = int((p - k % p) % p);   // P^k(x) is near x0, so x lies in the domain of cycle point -k mod p
                const double j = double(k / p);
                psi = (out.left[0] * d[0] + out.left[1] * d[1]) / std::pow(out.slow, j);
                steps = k;
                break;
            }
            if (k < maxPeriods) y = stroboscopicMap(system, driver, settings, y);
        }
        out.index.push_back(index);
        out.principal.push_back(psi);
        out.steps.push_back(double(steps));
    }
    return out;
}

}  // namespace dynsyslab::core
