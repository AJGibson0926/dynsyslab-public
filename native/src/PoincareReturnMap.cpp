// Poincare return map of an autonomous flow on a hyperplane, by Henon's change of independent variable at the crossing
// (core/PoincareReturnMap.hpp; Henon 1982, Physica D 5:412; DOP853: Hairer, Norsett & Wanner 1993, sec. II.10).
#include <dynsyslab/core/PoincareReturnMap.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include "IntegratorTableaus.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace detail::tableau;

double dot(const double* a, const double* b, std::size_t n) {
    double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}
double norm(const std::vector<double>& v) { return std::sqrt(dot(v.data(), v.data(), v.size())); }

// One DOP853 step of z' = F(z) with step h; k and w are work arrays.
template <class Field>
void dop853Step(const Field& field, std::vector<double>& z, double h, std::vector<std::vector<double>>& k, std::vector<double>& w) {
    const std::size_t m = z.size();
    for (std::size_t i = 0; i < 12; ++i) {
        for (std::size_t q = 0; q < m; ++q) {
            double acc = 0;
            for (std::size_t j = 0; j < i; ++j) acc += dop853A[i][j] * k[j][q];
            w[q] = z[q] + h * acc;
        }
        field(w.data(), k[i].data());
    }
    for (std::size_t q = 0; q < m; ++q) {
        double acc = 0;
        for (std::size_t i = 0; i < 12; ++i) acc += dop853B[i] * k[i][q];
        z[q] += h * acc;
    }
}

bool crossed(double before, double after, int direction) {
    if (direction < 0) return before > 0 && after <= 0;
    if (direction > 0) return before < 0 && after >= 0;
    return (before > 0 && after <= 0) || (before < 0 && after >= 0);
}

std::vector<double> solveLinear(std::vector<double> a, std::vector<double> b, std::size_t n) {
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("Poincare orbit: singular Newton matrix (a multiplier is 1)");
        if (p != c) { for (std::size_t q = 0; q < n; ++q) std::swap(a[p * n + q], a[c * n + q]); std::swap(b[p], b[c]); }
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            for (std::size_t q = c; q < n; ++q) a[r * n + q] -= f * a[c * n + q];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) {
        for (std::size_t q = c + 1; q < n; ++q) b[c] -= a[c * n + q] * b[q];
        b[c] /= a[c * n + c];
    }
    return b;
}

std::vector<double> multiply(const std::vector<double>& a, const std::vector<double>& b, std::size_t n) {
    std::vector<double> c(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t j = 0; j < n; ++j) c[i * n + j] += a[i * n + k] * b[k * n + j];
    return c;
}

}  // namespace

PoincareReturnMap::PoincareReturnMap(std::shared_ptr<const ODESystem> system, PoincareSection section, PoincareSettings settings)
    : system_(std::move(system)), section_(std::move(section)), settings_(settings) {
    if (!system_) throw std::invalid_argument("Poincare map: no system");
    n_ = system_->descriptor().stateDimension;
    if (n_ < 2) throw std::invalid_argument("Poincare map: the flow needs at least two state components");
    if (section_.normal.size() != n_) throw std::invalid_argument("Poincare map: the section normal must have the state dimension");
    const double nn = norm(section_.normal);
    if (!(nn > 0)) throw std::invalid_argument("Poincare map: the section normal is zero");
    if (!(settings_.step > 0) || !(settings_.maxReturnTime > settings_.step))
        throw std::invalid_argument("Poincare map: step must be positive and below max_return_time");
    if (settings_.henonSubsteps < 1 || settings_.henonSubsteps > 16) throw std::invalid_argument("Poincare map: henon_substeps in 1..16");
    for (const auto& p : settings_.switchingPlanes)
        if (p.normal.size() != n_) throw std::invalid_argument("Poincare map: a switching plane's normal must have the state dimension");
    origin_.resize(n_);
    for (std::size_t i = 0; i < n_; ++i) origin_[i] = section_.offset * section_.normal[i] / (nn * nn);
    // E: the other unit axes when n is a coordinate axis; otherwise Gram-Schmidt on the axes, dropping the one most along n.
    std::size_t nonzero = 0, axis = 0;
    for (std::size_t i = 0; i < n_; ++i)
        if (section_.normal[i] != 0) { ++nonzero; if (std::abs(section_.normal[i]) > std::abs(section_.normal[axis])) axis = i; }
    if (nonzero == 0 || section_.normal[axis] == 0) axis = 0;
    basis_.assign(n_ * (n_ - 1), 0.0);
    std::vector<std::vector<double>> columns;
    std::vector<double> u(n_);
    for (std::size_t i = 0; i < n_; ++i) u[i] = section_.normal[i] / nn;
    for (std::size_t j = 0; j < n_; ++j) {
        if (j == axis) continue;
        std::vector<double> v(n_, 0.0);
        v[j] = 1;
        if (nonzero > 1) {
            const double a = dot(v.data(), u.data(), n_);
            for (std::size_t i = 0; i < n_; ++i) v[i] -= a * u[i];
            for (const auto& c : columns) { const double b = dot(v.data(), c.data(), n_); for (std::size_t i = 0; i < n_; ++i) v[i] -= b * c[i]; }
            const double l = norm(v);
            for (auto& x : v) x /= l;
        }
        columns.push_back(v);
    }
    for (std::size_t j = 0; j < n_ - 1; ++j)
        for (std::size_t i = 0; i < n_; ++i) basis_[i * (n_ - 1) + j] = columns[j][i];
}

std::vector<double> PoincareReturnMap::lift(const std::vector<double>& point) const {
    if (point.size() != n_ - 1) throw std::invalid_argument("Poincare map: a section point has n - 1 components");
    std::vector<double> x = origin_;
    for (std::size_t i = 0; i < n_; ++i)
        for (std::size_t j = 0; j < n_ - 1; ++j) x[i] += basis_[i * (n_ - 1) + j] * point[j];
    return x;
}

std::vector<double> PoincareReturnMap::project(const std::vector<double>& state) const {
    std::vector<double> y(n_ - 1, 0.0);
    for (std::size_t i = 0; i < n_; ++i)
        for (std::size_t j = 0; j < n_ - 1; ++j) y[j] += basis_[i * (n_ - 1) + j] * (state[i] - origin_[i]);
    return y;
}

PoincareReturn PoincareReturnMap::operator()(const std::vector<double>& point, bool variational) const {
    return integrate(lift(point), variational, true);
}

PoincareReturn PoincareReturnMap::firstCrossing(const std::vector<double>& state) const {
    if (state.size() != n_) throw std::invalid_argument("Poincare map: state dimension");
    return integrate(state, false, false);
}

PoincareReturn PoincareReturnMap::integrate(const std::vector<double>& x0, bool variational, bool fromSection) const {
    const std::size_t n = n_, m = variational ? n + 2 + n * n : n + 2;   // [x, t, l, Phi]
    const double* nv = section_.normal.data();
    std::vector<double> z(m, 0.0), saved, w(m), jac;
    std::copy(x0.begin(), x0.end(), z.begin());
    if (variational) for (std::size_t i = 0; i < n; ++i) z[n + 2 + i * n + i] = 1;
    std::vector<std::vector<double>> k(12, std::vector<double>(m));
    const auto& planes = settings_.switchingPlanes;
    auto planeValue = [&](std::size_t i, const double* y) { return dot(planes[i].normal.data(), y, n) - planes[i].offset; };
    // While a step ends or starts on a switching plane, Df is taken on the side the step lies on: a stage point that
    // rounds onto the other side would otherwise pick up the whole jump of Df.
    std::size_t sidePlane = planes.size();
    double side = 0;
    std::vector<double> shifted(n);
    // dz/dt; with `henon` a normal, Henon's form dz/ds = (dz/dt) / (normal.f).
    auto timeField = [&](const double* y, double* dy, const double* henon) {
        system_->rhs(0.0, y, dy);
        dy[n] = 1;
        dy[n + 1] = 0;
        if (variational) {
            const double* at = y;
            if (sidePlane < planes.size()) {
                const auto& pn = planes[sidePlane].normal;
                const double v = planeValue(sidePlane, y), nn = dot(pn.data(), pn.data(), n);
                const double want = side * 1e-9 * (1 + std::abs(planes[sidePlane].offset));
                if (v * side < std::abs(want)) {
                    for (std::size_t i = 0; i < n; ++i) shifted[i] = y[i] + (want - v) * pn[i] / nn;
                    at = shifted.data();
                }
            }
            jac = system_->jacobian(0.0, at);
            double trace = 0;
            for (std::size_t i = 0; i < n; ++i) trace += jac[i * n + i];
            dy[n + 1] = trace;
            const double* phi = y + n + 2;
            double* dphi = dy + n + 2;
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) {
                    double acc = 0;
                    for (std::size_t q = 0; q < n; ++q) acc += jac[i * n + q] * phi[q * n + j];
                    dphi[i * n + j] = acc;
                }
        }
        if (henon) {
            const double g = dot(henon, dy, n);
            for (std::size_t q = 0; q < m; ++q) dy[q] /= g;
        }
    };
    const double* henonNormal = nv;
    auto inTime = [&](const double* y, double* dy) { timeField(y, dy, nullptr); };
    auto inSection = [&](const double* y, double* dy) { timeField(y, dy, henonNormal); };
    // Henon's step from the current z to the plane normal.x = offset, whose signed value is now `value`.
    auto toPlane = [&](const std::vector<double>& normal, double value) {
        henonNormal = normal.data();
        const double ds = -value / double(settings_.henonSubsteps);
        for (std::size_t q = 0; q < settings_.henonSubsteps; ++q) dop853Step(inSection, z, ds, k, w);
    };
    std::size_t onPlane = planes.size();   // the switching plane the step starts on, if any
    double before = fromSection ? 0.0 : dot(nv, z.data(), n) - section_.offset;
    bool found = false;
    while (z[n] <= settings_.maxReturnTime) {
        saved = z;
        if (onPlane < planes.size()) {   // leaving the plane: the side the flow moves to
            std::vector<double> f(n);
            system_->rhs(0.0, z.data(), f.data());
            sidePlane = onPlane;
            side = dot(planes[onPlane].normal.data(), f.data(), n) > 0 ? 1.0 : -1.0;
        }
        dop853Step(inTime, z, settings_.step, k, w);
        sidePlane = planes.size();
        const double after = dot(nv, z.data(), n) - section_.offset;
        if (!std::isfinite(after)) throw std::runtime_error("Poincare map: the solution is not finite");
        // A switching plane crossed during the step: stop on it, unless the section comes first.
        std::size_t hit = planes.size();
        for (std::size_t i = 0; i < planes.size() && hit == planes.size(); ++i)
            if (i != onPlane && planeValue(i, saved.data()) * planeValue(i, z.data()) < 0) hit = i;
        onPlane = planes.size();
        if (hit < planes.size()) {
            z = saved;
            sidePlane = hit;
            side = planeValue(hit, z.data()) > 0 ? 1.0 : -1.0;
            toPlane(planes[hit].normal, planeValue(hit, z.data()));
            sidePlane = planes.size();
            const double atPlane = dot(nv, z.data(), n) - section_.offset;
            if (!crossed(before, atPlane, section_.direction)) {
                before = atPlane;
                onPlane = hit;
                continue;
            }
            z = saved;   // the section lies before the switching plane: no kink on the way to it
        } else if (!crossed(before, after, section_.direction)) {
            before = after;
            continue;
        } else {
            z = saved;
        }
        // Henon: redo the step in the section variable s, from s = before to s = 0.
        toPlane(section_.normal, before);
        found = true;
        break;
    }
    if (!found) throw std::runtime_error("Poincare map: no return to the section within max_return_time");
    PoincareReturn r;
    r.state.assign(z.begin(), z.begin() + std::ptrdiff_t(n));
    r.point = project(r.state);
    r.time = z[n];
    if (!variational) return r;
    r.divergence = z[n + 1];
    const std::size_t d = n - 1;
    std::vector<double> f0(n), f1(n);
    system_->rhs(0.0, x0.data(), f0.data());
    system_->rhs(0.0, r.state.data(), f1.data());
    const double g0 = dot(nv, f0.data(), n), g1 = dot(nv, f1.data(), n);
    const double* phi = z.data() + n + 2;
    // nPhi = n^T Phi; PPhi = (I - f1 n^T / g1) Phi; DP = E^T PPhi E; dT/dy = -nPhi E / g1.
    std::vector<double> nPhi(n, 0.0), pPhiE(n * d, 0.0);
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < n; ++i) nPhi[j] += nv[i] * phi[i * n + j];
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t c = 0; c < d; ++c) {
            double acc = 0, nAcc = 0;
            for (std::size_t j = 0; j < n; ++j) { acc += phi[i * n + j] * basis_[j * d + c]; nAcc += nPhi[j] * basis_[j * d + c]; }
            pPhiE[i * d + c] = acc - f1[i] * nAcc / g1;
        }
    r.jacobian.assign(d * d, 0.0);
    for (std::size_t a = 0; a < d; ++a)
        for (std::size_t c = 0; c < d; ++c)
            for (std::size_t i = 0; i < n; ++i) r.jacobian[a * d + c] += basis_[i * d + a] * pPhiE[i * d + c];
    r.timeGradient.assign(d, 0.0);
    for (std::size_t c = 0; c < d; ++c)
        for (std::size_t j = 0; j < n; ++j) r.timeGradient[c] -= nPhi[j] * basis_[j * d + c] / g1;
    r.logDet = r.divergence + std::log(std::abs(g0)) - std::log(std::abs(g1));
    return r;
}

PoincareOrbit poincareOrbitAt(const PoincareReturnMap& map, const std::vector<double>& start, std::size_t period) {
    if (period < 1) throw std::invalid_argument("Poincare orbit: period must be positive");
    const std::size_t d = map.dimension();
    PoincareOrbit o;
    o.period = period;
    o.monodromy.assign(d * d, 0.0);
    for (std::size_t i = 0; i < d; ++i) o.monodromy[i * d + i] = 1;
    std::vector<double> y = start;
    for (std::size_t i = 0; i < period; ++i) {
        o.points.push_back(y);
        const auto r = map(y, true);
        o.monodromy = multiply(r.jacobian, o.monodromy, d);
        o.returnTimes.push_back(r.time);
        o.flowPeriod += r.time;
        o.logDet += r.logDet;
        o.divergence += r.divergence;
        y = r.point;
    }
    double res = 0;
    for (std::size_t j = 0; j < d; ++j) res = std::max(res, std::abs(y[j] - start[j]));
    o.residual = res;
    o.image = y;
    o.multipliers = numerics::eigensystem(o.monodromy, d, false).eigenvalues;
    return o;
}

PoincareOrbit poincarePeriodicOrbit(const PoincareReturnMap& map, std::vector<double> y, std::size_t period, double tolerance,
                                    std::size_t maxIterations, double cap) {
    const std::size_t d = map.dimension();
    if (y.size() != d) throw std::invalid_argument("Poincare orbit: the guess has n - 1 components");
    auto scale = [&](const std::vector<double>& v) { double s = 1; for (const double x : v) s = std::max(s, std::abs(x)); return s; };
    PoincareOrbit o = poincareOrbitAt(map, y, period);
    for (std::size_t it = 0; it < maxIterations; ++it) {
        o.iterations = it;
        if (o.residual <= tolerance * scale(y)) return o;
        std::vector<double> rhs(d), a = o.monodromy;
        for (std::size_t j = 0; j < d; ++j) rhs[j] = y[j] - o.image[j];
        for (std::size_t j = 0; j < d; ++j) a[j * d + j] -= 1;
        auto step = solveLinear(a, rhs, d);
        const double length = norm(step);
        if (cap > 0 && length > cap) for (auto& s : step) s *= cap / length;
        PoincareOrbit next;
        bool accepted = false;
        for (int half = 0; half < 8; ++half) {
            std::vector<double> trial = y;
            for (std::size_t j = 0; j < d; ++j) trial[j] += step[j];
            try {
                next = poincareOrbitAt(map, trial, period);
            } catch (const std::runtime_error&) {
                for (auto& s : step) s *= 0.5;
                continue;
            }
            if (next.residual < o.residual || half == 7) { y = trial; accepted = true; break; }
            for (auto& s : step) s *= 0.5;
        }
        if (!accepted) break;
        o = next;
    }
    o.iterations = maxIterations;
    if (o.residual <= tolerance * scale(y)) return o;
    throw std::runtime_error("Poincare orbit: Newton did not converge (residual " + std::to_string(o.residual) + ")");
}

}  // namespace dynsyslab::core
