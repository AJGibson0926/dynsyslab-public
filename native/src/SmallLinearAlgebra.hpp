#pragma once
// Elimination for the few equations of a curve of periodic orbits: too small for a library's set-up to pay.
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace dynsyslab::core::small_algebra {

using Vector = std::vector<double>;

// Gaussian elimination with full pivoting of the n x (n + 1) matrix [F_x F_m]: its unit null vector, the curve's tangent.
inline Vector nullVector(Vector a, std::size_t n) {
    const std::size_t w = n + 1;
    std::vector<std::size_t> column(w);
    for (std::size_t i = 0; i < w; ++i) column[i] = i;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t r0 = c, c0 = c;
        for (std::size_t r = c; r < n; ++r)
            for (std::size_t k = c; k < w; ++k) if (std::abs(a[r * w + k]) > std::abs(a[r0 * w + c0])) { r0 = r; c0 = k; }
        if (a[r0 * w + c0] == 0) throw std::runtime_error("orbit branch: the tangent is not unique");
        for (std::size_t k = 0; k < w; ++k) std::swap(a[c * w + k], a[r0 * w + k]);
        for (std::size_t r = 0; r < n; ++r) std::swap(a[r * w + c], a[r * w + c0]);
        std::swap(column[c], column[c0]);
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * w + c] / a[c * w + c];
            for (std::size_t k = c; k < w; ++k) a[r * w + k] -= f * a[c * w + k];
        }
    }
    Vector y(w, 0.0), v(w);
    y[n] = 1;
    for (std::size_t r = n; r-- > 0;) {
        double sum = 0;
        for (std::size_t k = r + 1; k < w; ++k) sum += a[r * w + k] * y[k];
        y[r] = -sum / a[r * w + r];
    }
    double length = 0;
    for (const double c : y) length += c * c;
    for (std::size_t k = 0; k < w; ++k) v[column[k]] = y[k] / std::sqrt(length);
    return v;
}

// Partial pivoting; returns the determinant and solves in place when b is given.
inline double eliminate(Vector a, std::size_t n, Vector* b) {
    double det = 1;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) { if (b) throw std::runtime_error("orbit branch: singular corrector"); return 0; }
        if (p != c) {
            for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]);
            if (b) std::swap((*b)[p], (*b)[c]);
            det = -det;
        }
        det *= a[c * n + c];
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            if (b) (*b)[r] -= f * (*b)[c];
        }
    }
    if (b)
        for (std::size_t c = n; c-- > 0;) {
            for (std::size_t k = c + 1; k < n; ++k) (*b)[c] -= a[c * n + k] * (*b)[k];
            (*b)[c] /= a[c * n + c];
        }
    return det;
}

inline double dot(const Vector& a, const Vector& b) {
    double sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] * b[i];
    return sum;
}

}  // namespace dynsyslab::core::small_algebra
