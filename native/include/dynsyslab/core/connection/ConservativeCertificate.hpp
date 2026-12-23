#pragma once
// Certificate CA of the conservative branch (research/theory-compendium/CLOSURE-2026-12-20.md, section 12.1) at the
// area-preserving fixed point F_c of planar renormalization (GlobalConnection.hpp):
//   CA1: exactly two eigenvalues of L = DR outside D(0, 0.34), in disjoint discs about delta_c and 2 (certifyPlanarSpectrum);
//   CA2: d s_0(F_c)[v_2] != 0, with s_0(phi) = -ln |phi_y(p_phi, p_phi)| and v_2 the eigenvector of 2,
//        l_0(v) = -(v_y + (phi_xy + phi_yy) p') / phi_y,  p' = v / (1 - phi_x - phi_y), all at the fixed point (p, p);
//   CA3: 1 - phi_x - phi_y != 0 at the fixed point (p, p) of F = (phi(x, y), x);
//   CA4: an enclosure |s_0(F_c)| <= epsilon_c (the balanced entry proposition needs epsilon_c <= A |l_0(v_2)| r / 2).
// The eigenpair (2, v_2) of L(phi*) is enclosed by the Newton-Kantorovich theorem for (mu, v) -> (L v - mu v, v_k - 1)
// with the column enclosure of L over the certified ball (radii polynomial Y + Z0 r + 2 ||A|| r^2 < r; van den Berg &
// Lessard 2015, Notices AMS 62:1057). The fixed point p of phi* is enclosed by the Krawczyk test (Krawczyk 1969, Computing
// 4:187), which proves CA3 on the way; derivatives at (p, p) use Cauchy bounds for the ball part.
#include <dynsyslab/core/connection/PlanarSpectrum.hpp>

#include <functional>
#include <string>

namespace dynsyslab::core::connection {

struct PlanarEigenpair {
    bool proved{false};
    double mu{0}, radius{0};   // |mu* - mu| <= radius and ||v* - v|| <= radius (weighted l1, v_k = 1 at the pivot k)
    BiBall v;                  // centre with err = radius
    double Y{0}, Z0{0}, normA{0};
    double imageErr{0};        // with an image: the error radius of the enclosure of L(phi*) v0 used in Y
    int pivot{-1};             // k: the scaled coordinate fixed to 1
    std::string note;
};
// An enclosure of L(phi*) v for a centre v (for every phi* of the ball), sharper than the sum of v's column errors; for
// example centredImage (RenormalizationSecond.hpp).
using VectorImage = std::function<BiBall(const BiBall&)>;
// The eigenpair of L(phi*) near (muGuess, vGuess) for every phi* in B(phi0, radius). With an image, Y uses it for L v0
// instead of the column enclosure (Z0 still uses the columns).
PlanarEigenpair certifyPlanarEigenpair(const OperatorEnclosure& L, const PlanarSettings& s, double muGuess, const BiBall& vGuess,
                                       const VectorImage& image = {});

// The left eigenvector l of a certified simple eigenpair (mu, v), normalized by l(v) = 1, evaluated on a ball g: l(g) is
// the coefficient c of the decomposition g = c v + (L - mu) w with w_k = 0 (k the pivot), that is the last component of
// the solution of the bordered system [[L - mu, v], [e_k^T, 0]] (w, c) = (g, 0) (Keller 1977, in Applications of
// Bifurcation Theory, Academic Press, 359-384). It is enclosed by the Newton-Kantorovich theorem for this linear system
// over every L of the enclosure and every (mu, v) of the eigenpair ball: Y = ||A (J x0 - (g, 0))|| with L w0 from the
// image, Z = ||I - A J|| from the columns, |c - c0| <= Y / (1 - Z). So P = v (x) l, the spectral projection of mu, is
// available on any given vector without enclosing l in the dual space.
struct ProjectionCoefficient {
    bool proved{false};
    Interval value{0};
    double Y{0}, Z{0};
    std::string note;
};
ProjectionCoefficient projectionCoefficient(const OperatorEnclosure& L, const PlanarSettings& s, const PlanarEigenpair& pair,
                                            const BiBall& g, const VectorImage& image);

// Two functionals at the fixed point (p, p) of phi along an enclosed eigenvector v (event visibility):
//   l_0(v)  = d s_0[v]  = -(v_y + (phi_xy + phi_yy) p') / phi_y          (Jacobian, s_0 = -ln |phi_y|),
//   e(v)    = d E[v]    = v_x - v_y + (phi_xx - phi_yy) p'               (flip value E = 1 + phi_x - phi_y),
// with p' = v / (1 - phi_x - phi_y). The fixed point by the Krawczyk test.
struct FixedPointFunctionals {
    bool fixedPoint{false};
    Interval p, flipDenominator, phiY, ell0, flip;
};
FixedPointFunctionals fixedPointFunctionals(const BiBall& phiBall, const BiBall& v);

// The eigenvalue near -0.1166 (Conjecture 3'): its eigenpair and the two functionals on its eigenvector.
struct EigenvectorClass {
    PlanarEigenpair pair;
    FixedPointFunctionals at;
    std::string note;
};
EigenvectorClass classifyEigenvector(const OperatorEnclosure& L, const BiBall& phiBall, const PlanarSettings& s, double mu,
                                     const BiBall& vGuess, const VectorImage& image = {});

struct ConservativeCertificate {
    SpectrumCertificate count;                 // CA1
    PlanarEigenpair eigen2;
    Interval p, flipDenominator, ell0;         // fixed point, 1 - phi_x - phi_y (CA3), l_0(v_2) (CA2)
    Interval s0;                               // CA4: s_0(F_c) = -ln |phi_y(p, p)| over the ball; epsilon_c = s0.mag()
    bool ca1{false}, ca2{false}, ca3{false};
    double seconds{0};
    std::string note;
};
// phi0, radius: the certified ball of F_c; v2Guess: the float eigenvector of 2.
ConservativeCertificate certifyConservative(const BiBall& phi0, const PlanarSettings& s, double radius, const BiBall& v2Guess);

}  // namespace dynsyslab::core::connection
