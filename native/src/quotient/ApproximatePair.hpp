#pragma once
// An approximate eigenpair (v, kappa) of the Galerkin matrix of E with ||v_n|| = 1 and an approximate inverse A of the
// bordered Jacobian [[E_N - kappa, -v], [e_n^T, 0]], in 80-digit floating point. None of it is trusted: the certificate
// (RadiiPolynomial.cpp) bounds ||I - A DF|| and ||A F|| with enclosed arithmetic. Newton refinement and an approximate
// inverse of the Jacobian follow Yamamoto 1998 (SIAM J. Numer. Anal. 35:2004) and Day, Lessard & Mischaikow 2007
// (SIAM J. Numer. Anal. 45:1398).
#include "GalerkinMatrix.hpp"

#include <string>

namespace dynsyslab::core::quotient {

struct ApproximatePair {
    std::vector<std::vector<Fx>> A;   // (N+1) x (N+1), fixed point
    std::vector<Fx> v;                // N entries
    Fx kappa;
    double newtonStep{0};             // size of the last Newton step
};
// seedKappa: a decimal seed of kappa (any digits); empty selects the first-order guess lambda^n / 2 + P_nn.
ApproximatePair approximatePair(const GalerkinMatrix& G, int n, const std::string& seedKappa);

}  // namespace dynsyslab::core::quotient
