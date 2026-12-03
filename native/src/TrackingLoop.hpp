#pragma once
// The closed loop of core/TrackingPrediction.hpp, shared by its parts.
#include <dynsyslab/core/TrackingPrediction.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core::tracking_detail {
using Vec = std::vector<double>;

struct Loop {
    ODESystem& plant;
    const ControlPolicy& policy;
    std::size_t n, m;
    Vec increment;   // finite-difference step per state
    Vec input(double t, const double* x) const {
        Vec u(m);
        policy.evaluate(0, t, x, u.data());
        for (const double v : u) if (!std::isfinite(v)) throw std::runtime_error("tracking prediction: the law is undefined");
        return u;
    }
    Vec field(double t, const double* x, const Vec& u) const {
        if (plant.invalid(t, x)) throw std::runtime_error("tracking prediction: the plant is undefined");
        Vec out(n);
        if (policy.additiveMatrix.empty()) plant.rhsWithInput(t, x, u[0], out.data());
        else {
            plant.rhs(t, x, out.data());
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < m; ++j) out[i] += policy.additiveMatrix[i * m + j] * u[j];
        }
        return out;
    }
    Vec closed(double t, const double* x) const { return field(t, x, input(t, x)); }
    // Central differences of a vector function of the state: rows x n.
    template <class F> Vec derivative(const F& f, const double* x, std::size_t rows) const {
        Vec J(rows * n), y(x, x + n);
        for (std::size_t i = 0; i < n; ++i) {
            const double h = increment[i];
            y[i] = x[i] + h; const auto high = f(y.data());
            y[i] = x[i] - h; const auto low = f(y.data());
            y[i] = x[i];
            for (std::size_t r = 0; r < rows; ++r) J[r * n + i] = (high[r] - low[r]) / (2 * h);
        }
        return J;
    }
    Vec inputMap(double t, const double* x, const Vec& u) const {   // n x m
        if (!policy.additiveMatrix.empty()) return policy.additiveMatrix;
        const double h = 1e-4 * std::max(1.0, std::abs(u[0]));
        const auto high = field(t, x, {u[0] + h}), low = field(t, x, {u[0] - h});
        Vec G(n);
        for (std::size_t i = 0; i < n; ++i) G[i] = (high[i] - low[i]) / (2 * h);
        return G;
    }
};

// TrackingBound.cpp. A: K x n x n, the closed loop's derivative along the target; d: K x n; G: K x n x m.
void boundFirstOrder(const Loop& loop, const TrackingOptions& options, const Vec& A, const Vec& d, const Vec& G, TrackingPrediction& out);

}  // namespace dynsyslab::core::tracking_detail
