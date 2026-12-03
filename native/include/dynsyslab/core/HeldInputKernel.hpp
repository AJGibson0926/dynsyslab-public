#pragma once
// Weights of an input held (or ramped) over one sample inside a mode that evolves at rate a, for a term that
// evolves at rate b: int_0^h exp(a (h - s)) exp(b s) (s/h)^m ds, m = 0, 1, 2 (Van Loan, IEEE Trans. Automatic
// Control 23, 1978, 395-404).
#include <complex>
#include <cmath>

namespace dynsyslab::core {

[[nodiscard]] inline std::complex<double> heldInputKernel(std::complex<double> a, std::complex<double> b, double h,
                                                          int moment = 0) {
    using Complex = std::complex<double>;
    const Complex d = (b - a) * h;
    if (std::abs(d) < 2.0) {  // sum_n d^n / (n! (n + m + 1))
        Complex term = 1.0, sum = 0.0;
        for (int n = 0; n < 40; ++n) {
            sum += term / double(n + moment + 1);
            term *= d / double(n + 1);
        }
        return h * std::exp(a * h) * sum;
    }
    // Scaled by exp(a h): (exp(b h) - exp(a h)) / d, then I_m = (exp(b h) - m I_{m-1}) / d.
    const Complex end = std::exp(b * h);
    Complex value = (end - std::exp(a * h)) / d;
    for (int m = 1; m <= moment; ++m) value = (end - double(m) * value) / d;
    return h * value;
}

}  // namespace dynsyslab::core
