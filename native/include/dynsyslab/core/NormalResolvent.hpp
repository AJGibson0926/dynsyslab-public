#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

namespace dynsyslab::core {

// Trefethen and Embree, Spectra and Pseudospectra (2005), §2:
// in an orthonormal eigenbasis, the 2-norm of the resolvent of a normal
// operator is the inverse distance to its spectrum. An exact pole returns
// infinity. The caller chooses the spectrum and any display clipping.
inline double normalResolventGain(
    const std::vector<std::complex<double>>& spectrum, std::complex<double> z) {
    double distance = std::numeric_limits<double>::infinity();
    for (const auto pole : spectrum) distance = std::min(distance, std::abs(z - pole));
    return 1.0 / distance;
}

}  // namespace dynsyslab::core
