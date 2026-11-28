#pragma once
// The discrete Fourier transform by the radix-2 FFT (Cooley & Tukey, Math. Comp. 19, 1965, 297-301) and,
// for other lengths, Bluestein's chirp-z algorithm (L. I. Bluestein, IEEE Trans. Audio Electroacoust.
// 18, 1970, 451-455).
#include <complex>
#include <vector>
namespace dynsyslab::core {
// Unnormalized forward DFT; inverse includes 1/N. Arbitrary lengths, O(N log N).
[[nodiscard]] std::vector<std::complex<double>>
discreteFourierTransform(const std::vector<std::complex<double>> &input, bool inverse = false);
} // namespace dynsyslab::core
