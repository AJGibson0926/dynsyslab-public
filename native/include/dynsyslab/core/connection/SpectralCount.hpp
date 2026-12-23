#pragma once
// The certified count of the eigenvalues of a compact operator L outside a disc D(0, rho), with an enclosing disc for each,
// from a column enclosure of L in a weighted l1 space: the Schur-complement count with nonlinear-Perron weights and the
// homotopy argument described in core/connection/PlanarSpectrum.hpp (Kato, Perturbation Theory for Linear Operators,
// Springer 1995, IV.3.4; Koch, Schenkel & Wittwer 1996, SIAM Rev. 38:565, sec. 4). Shared by the planar operator
// (PlanarSpectrum.hpp) and Lanford's one-dimensional operator (core/UniversalSpectrum.hpp).
#include <string>
#include <vector>

namespace dynsyslab::core::connection {

// L in the basis of unit vectors of the weighted l1 norm, truncated to n coordinates: column k of L lies within eps[k] of
// column k of `centre` (column-major n x n); every unit vector beyond n is mapped within tailErr of `tail`; `norm` bounds
// the operator norm of L.
struct OperatorEnclosure {
    int n{0};
    std::vector<double> centre, eps, tail;
    double tailErr{0}, norm{0};
};

struct SpectrumCertificate {
    bool proved{false};
    double rho{0};                       // every other eigenvalue has modulus < rho
    int power{1};
    std::vector<double> centre, radius;  // the m-th powers of the unstable eigenvalues lie in these discs (one each)
    double eta{0}, normP{0}, normQ{0}, tailNorm{0}, worstColumn{0};
    double globalRadius{0};              // R: every eigenvalue outside D(0, rho^m) is within R of a centre
    std::vector<double> stableModuli;    // the moduli of the float eigenvalues treated as stable (largest first)
    double seconds{0};
    std::string note;
};

// threshold: float eigenvalues of larger modulus are counted (one disc each); rho: every other eigenvalue is proved to lie in
// D(0, rho); tau: float eigenvalues of larger modulus get their eigenvectors in the basis; power: work with L^power.
SpectrumCertificate countSpectrum(const OperatorEnclosure& L, double threshold, double rho, double tau, int power = 1);

}  // namespace dynsyslab::core::connection
