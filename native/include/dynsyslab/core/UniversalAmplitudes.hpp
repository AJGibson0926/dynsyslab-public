#pragma once
// Universal amplitude ratios of the period-doubling cascade, computed from the renormalization operator alone.
//
// R f(x) = f(f(f(1) x)) / f(1) on even analytic maps with f(0) = 1 has the fixed point g, one eigenvalue delta > 1 and
// eigenvalues lambda_j inside the unit circle (Feigenbaum 1978, J. Stat. Phys. 19:25; Lanford 1982, Bull. AMS 6:427). An event
// of the cascade (a flip, a band merge, a superstable orbit, a window) is a surface Phi = 0 in the space of maps that crosses
// the unstable manifold W^u(g) at one point. In a one-parameter family its distances from the accumulation point are
//     D_k = C delta^-k (1 + sum_j B_j lambda_j^k + ...),
// and B_j(event) / B_j(other event) depends on neither the family nor its parameter. It is computed here as follows:
//   f(u) is W^u, parametrized by R f(u) = f(delta u), as a Taylor series in u (the parametrization method of Cabre, Fontich &
//   de la Llave 2005, J. Differential Equations 218:444);
//   E_j(u) carries the eigenvector e_j along W^u: DR(f(u)) E_j(u) = lambda_j E_j(delta u);
//   B_j(event) is proportional to -DPhi(E_j) / (u DPhi(f')) at the event's position u on W^u.
// An eigenvalue that only changes coordinates (alpha^-2, alpha^-4, ...) gives B_j = 0 for every event, which identifies it.
#include <string>
#include <vector>

namespace dynsyslab::core {

struct UniversalEvent {
    std::string name;            // "flip", "superstable", "merge", "window_3", "full_chaos"
    double position{};           // u on W^u
    std::vector<double> amplitude;   // B_j up to one factor per j, common to all events
};

struct UniversalAmplitudes {
    double alpha{}, delta{};
    std::vector<double> eigenvalues;     // lambda_j, real, inside the unit circle
    std::vector<bool> nontrivial;        // false: a change of coordinates, every amplitude is 0
    std::vector<UniversalEvent> events;
    double rho{};                        // |merge - accumulation| / |next flip - accumulation| in the limit
};

inline constexpr std::size_t kDefaultUniversalAmplitudeTerms = 24;
// terms: Taylor terms in x^2 (12..40); modes: eigenvalues after delta (1..5). Double-double arithmetic; not a certificate.
[[nodiscard]] UniversalAmplitudes universalAmplitudes(std::size_t terms = kDefaultUniversalAmplitudeTerms, std::size_t modes = 4);

}  // namespace dynsyslab::core
