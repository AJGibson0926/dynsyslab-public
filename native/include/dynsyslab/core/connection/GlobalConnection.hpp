#pragma once
// The certified pieces of conjecture C1 (the global connection between the area-preserving fixed point F_c and the
// degenerate dissipative fixed point F* of planar period-doubling renormalization), gathered for the query
// "global_connection" (workflow/native/src/GlobalConnectionQuery.cpp; docs/architecture/GLOBAL_CONNECTION.md).
//
// Certified here: F_c as the unique fixed point of R in a ball of the weighted l1 space of a bidisc (Eckmann, Koch &
// Wittwer 1984, Mem. Amer. Math. Soc. 47 no. 289, in the position form of Gaidashev & Johnson 2015, arXiv:1412.5900,
// eqs. 9-11) and hypothesis (X2) in the full Henon-like space: exactly two eigenvalues of DR outside D(0, rho), enclosed
// near delta_c and 2, for every map of that ball (core/connection/PlanarSpectrum.hpp).
#include <dynsyslab/core/connection/ConservativeCertificate.hpp>
#include <dynsyslab/core/connection/PlanarCertificate.hpp>
#include <dynsyslab/core/connection/PlanarSpectrum.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::core::connection {

struct AreaPreservingSettings {
    PlanarSettings planar{{0.25, 0.25, 0.6, 0.6}, 26, 0.49, 0.08, 30};
    double henonA{4.1361661};   // the start of Newton's method: R(1 - a x^2 - y)
    double rho{0.9};            // the stable radius of the spectral certificate
    double tau{0.2};            // basis threshold of the spectral certificate
    double rhoMinus{0.34};      // (S-): exactly delta_c and 2 outside D(0, rhoMinus); 0 skips it
    bool isolation{false};      // also try to isolate -0.1166 (threshold 0.1, rho 0.095, tau 0.1)
    bool conservative{false};   // certificate CA of the conservative branch (ConservativeCertificate.hpp)
};

struct AreaPreservingResult {
    double floatResidual{0};
    double floatSigma{0};
    std::vector<std::complex<double>> floatSpectrum;   // the 8 largest float eigenvalues of DR(F_c)
    FixedPointCertificate fixedPoint;
    SpectrumCertificate spectrum;
    SpectrumCertificate spectrumMinus;   // the same count with rho = rhoMinus (input (S-) of Proposition 3')
    SpectrumCertificate isolation;
    ConservativeCertificate conservative;
    EigenvectorClass mu3;                 // isolation and conservative: the eigenvector of -0.1166
    double rMin{0};                       // Y / (1 - Z): the smallest ball holding the fixed point, used by the counts
    BiBall phi;   // the centre of the certified ball
};

// Newton from R(1 - a x^2 - y), then the Newton-Kantorovich certificate of F_c and the spectral certificate on its ball.
AreaPreservingResult certifyAreaPreservingFixedPoint(const AreaPreservingSettings& settings);

}  // namespace dynsyslab::core::connection
