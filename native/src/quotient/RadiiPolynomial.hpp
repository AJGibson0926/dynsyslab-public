#pragma once
// The Newton-Kantorovich step ("radii polynomial", Yamamoto 1998; Day, Lessard & Mischaikow 2007) for
// F(v, kappa) = ((E - kappa) v, v_n - 1) on X_r x C with the norm ||v||_r + W |kappa|: Galerkin size N plus analytic tails.
#include "ApproximatePair.hpp"

namespace dynsyslab::core::quotient {

struct RadiiResult {
    bool certified{false};
    Fx kappa;               // midpoint
    double radius{0};       // |kappa* - kappa| <= radius
    double W{0}, Y{0}, Z0{0}, normA{0};
};
RadiiResult radiiPolynomial(const GalerkinMatrix& G, const ApproximatePair& pair, int n);

}  // namespace dynsyslab::core::quotient
