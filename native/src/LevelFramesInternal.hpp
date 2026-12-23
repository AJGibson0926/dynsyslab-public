#pragma once
// Internals of core/LevelFrames.hpp: Chebyshev interpolation and estimates on the real line (Trefethen, Approximation
// Theory and Approximation Practice, 2013, ch. 3, 8 and 21), the normalization of a 1-D map as the Feigenbaum fixed point
// is normalized (Collet & Eckmann 1980) and its distance to g after the best conjugacy (Feigenbaum 1979).
#include <functional>
#include <vector>

namespace dynsyslab::core::levels {

// sum c_k T_k(s), s = 2 (x - lo) / (hi - lo) - 1 (Clenshaw).
struct Cheb {
    std::vector<double> c;
    double lo{-1}, hi{1};
    [[nodiscard]] double operator()(double x) const;
    [[nodiscard]] Cheb derivative() const;
};
// The interpolant through values at points whose affine image on [-1, 1] are the Chebyshev-Lobatto points.
[[nodiscard]] Cheb chebLobatto(const std::vector<double>& x, const std::vector<double>& f);

// f(pi) on nodes -> critical point xc (the zero of f' nearest pi = 0), Lambda = f(xc) - xc, f~(t) = (f(xc + Lambda t) - xc) / Lambda.
struct Normalized {
    Cheb f;
    double xc{0}, lambda{1}, tail{0};
    [[nodiscard]] double operator()(double t) const { return (f(xc + lambda * t) - xc) / lambda; }
};
[[nodiscard]] Normalized normalize(const std::vector<double>& pi, const std::vector<double>& values, double centre);

// min over h(t) = t + t (t - 1) p(t), deg p < K, of sup |f~ - h^{-1} g h| on [-1, 1]; a holds p's coefficients.
struct Conjugacy { double distance{0}; std::vector<double> a; };
[[nodiscard]] Conjugacy conjugacy(const std::function<double(double)>& ftil, int K);
[[nodiscard]] double conjugacyH(const std::vector<double>& a, double x);

// Estimate of sup over |t| <= r of an analytic function known on [-1, 1] (Bernstein ellipse, noise-floor cut, fitted tail).
[[nodiscard]] double discEstimate(const std::function<double(double)>& fun, double r);

// The fixed point of f~ near g's and f~' there (central differences).
[[nodiscard]] double fixedPointMultiplier(const std::function<double(double)>& ftil);

// Least-squares polynomial coefficients (ascending) and their value.
[[nodiscard]] std::vector<double> polyFit(const std::vector<double>& t, const std::vector<double>& y, int degree, double* residual);
[[nodiscard]] double polyValue(const std::vector<double>& a, double t);

}  // namespace dynsyslab::core::levels
