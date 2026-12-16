#pragma once
// Series arithmetic of the period n-tupling operator at a critical point of degree z, R f(x) = f^n(s x) / s, s = f^n(0),
// on maps f(x) = sum_i c_i |x|^(z i), f(0) = 1, in double-double arithmetic (Feigenbaum 1978, J. Stat. Phys. 19:25;
// Collet, Eckmann & Lanford 1980, Commun. Math. Phys. 76:211; Derrida, Gervois & Pomeau 1979, J. Phys. A 12:269).
// The element type T may be a number, a dual number or a jet; it needs +, * and inverse(). Shared by
// RenormalizationSpectrum.cpp and RenormalizationClasses.cpp.
#include <dynsyslab/core/RenormalizationClasses.hpp>
#include <dynsyslab/numerics/DoubleDouble.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core::renormalization_class {

using D = numerics::DoubleDouble;
struct Dual { D v, e; };
inline Dual operator+(Dual a, Dual b) { return {a.v + b.v, a.e + b.e}; }
inline Dual operator*(Dual a, Dual b) { return {a.v * b.v, a.v * b.e + a.e * b.v}; }
inline D inverse(D a) { return D(1) / a; }
inline Dual inverse(Dual a) { const D i = D(1) / a.v; return {i, -(i * i * a.e)}; }

template <class T> using Map = std::vector<T>;   // sum c_i |x|^(z i)
template <class T> T power(T a, int k) { T r = a; while (--k > 0) r = r * a; return r; }
template <class T> Map<T> product(const Map<T>& a, const Map<T>& b) {
    Map<T> r(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) for (std::size_t j = 0; i + j < a.size(); ++j) r[i + j] = r[i + j] + a[i] * b[j];
    return r;
}
template <class T> T value(const Map<T>& f, T x, int z) {
    const T t = power(x, z);
    T s = f.back();
    for (std::size_t i = f.size() - 1; i-- > 0;) s = s * t + f[i];
    return s;
}
template <class T> Map<T> compose(const Map<T>& f, const Map<T>& inner, int z) {
    Map<T> y = inner;
    for (int k = 1; k < z; ++k) y = product(y, inner);
    Map<T> r(f.size());
    r[0] = f.back();
    for (std::size_t i = f.size() - 1; i-- > 0;) { r = product(r, y); r[0] = r[0] + f[i]; }
    return r;
}
template <class T> T criticalValue(const Map<T>& f, int z, int n) {   // f^n(0)
    T s = f[0];
    for (int k = 1; k < n; ++k) s = value(f, s, z);
    return s;
}
template <class T> Map<T> renormalize(const Map<T>& f, int z, int n) {
    const T s = criticalValue(f, z, n), q = power(s, z);
    Map<T> inner(f.size());
    inner[0] = f[0];
    T p = q;
    for (std::size_t i = 1; i < f.size(); ++i) { inner[i] = f[i] * p; p = p * q; }
    for (int k = 1; k < n; ++k) inner = compose(f, inner, z);
    const T b = inverse(s);
    for (auto& c : inner) c = c * b;
    return inner;
}

// Defined in RenormalizationSpectrum.cpp: the fixed point g (coefficients 0..terms), DR(g) on coefficients 1..terms, and a
// dense linear solve.
std::vector<D> fixedPoint(int z, int n, std::size_t terms);
std::vector<std::vector<D>> linearization(const std::vector<D>& g, int z, int n);
std::vector<D> solveLinear(std::vector<std::vector<D>> a, std::vector<D> b);

// Defined in RenormalizationClasses.cpp: drop implied events, sort, and set each ratio to the reference event's position.
void finishEvents(ClassManifold& out);

}  // namespace dynsyslab::core::renormalization_class
