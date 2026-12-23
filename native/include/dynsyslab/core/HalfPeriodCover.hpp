#pragma once
// Front end of the outer cell-graph cover (core/OuterCover.hpp) for the half-period map Q = S phi_{0 -> T/2} of the driven
// pendulum x'' + beta x' + a sin x = kappa A cos(omega t + phase), S = -I (HalfPeriodMap.hpp; Swift and Wiesenfeld 1984,
// Phys. Rev. Lett. 52:705). It supplies what the generic cover leaves to the caller (docs/architecture/OUTER_COVER.md):
//  - certified image enclosures of every cell over a whole parameter box: the validated half-period flow in mean-value form in
//    the state and both parameters, the code of the Morse-Smale certificate (MorseSmaleCertificate.hpp, Lohner 1987,
//    Zgliczynski 2002, Wilczak and Zgliczynski 2011);
//  - a certified cone rate and contraction bound for each branch: a constant cone C = { |v_eta| <= k |v_xi| } (axis xi = x or x')
//    is invariant under every Jacobian in the enclosure of DQ over the cell and the parameter box, and expands |v_xi| by at least
//    mu (Newhouse 2004, Cone-fields, domination, and hyperbolicity). The inverse branch contracts the leaves by at most 1/mu
//    (Wang and Young 2001, Commun. Math. Phys. 218:1, whose conditions (W1), (W2) this feeds);
//  - the cover of Q^{-1} for the stable trace, from the time-reversed oscillator (beta -> -beta, phase -> pi - phase), for (W1);
//  - the bounds of the m-th iterate (OuterCoverIterate.cpp) and the certified Perron radii (Collatz 1942, Wielandt 1950).
// A branch whose cone test fails, or whose validated image diverges, is counted and the result is marked uncertified; the
// count of the cover itself is still an upper bound.
#include <dynsyslab/core/MorseSmaleCertificate.hpp>
#include <dynsyslab/core/OuterCover.hpp>

#include <string>
#include <vector>

namespace dynsyslab::core {

struct HalfPeriodCoverSettings {
    double a{2.25}, kappa{2.25}, omega{1}, phase{};
    numerics::Interval beta{}, amplitude{};     // the parameter box; one cover for every parameter in it
    std::size_t stepsPerPeriod{48}, order{14};  // raised by the adaptive rule of morseSmaleOscillator when the band is fast
    int nTheta{64}, nOmega{8};                  // cells on [-pi, pi) x the absorbing band
    int iterate{1};                             // m: cover Q^m (Q^-1 backward)
    bool backward{false};                       // cover Q^-1 (the stable trace) instead of Q
    double coneAspect{10.0};                    // k of the constant cone
    bool coneAxisIsOmega{false};                // the cone is about the x' axis instead of the x axis
    std::size_t maxChains{200000};
};

struct HalfPeriodCoverReport {
    int iterate{}, cells{}, alive{}, components{};
    std::size_t images{}, uncertifiedBranches{}, divergedImages{};   // validated images computed; cone failures; diverged enclosures
    double rhoIterate{}, rhoPerStep{};      // certified bound of the counting matrix of the cover of Q^m, and its m-th root
    double lambdaMin{};                     // certified per-step cone rate over the nontrivial components (0: not certified)
    double lambdaMax{};                     // per-step upper bound of the sup norm of DQ over the seeds' chains (diagnostic only; the Lambda of (W2) is a free threshold in (1, 4), see halfPeriodVerdict)
    double dimension{};                     // certified upper box dimension of the traced set; valid when `certified`
    double rho1PerStep{}, rho2PerStep{};    // (W2): the weighted radii of A_1 and A_2, m-th roots
    bool certified{};                       // no diverged image, and every component with rho_m > 1 has a certified cone rate
    double seconds{};
    double bandLow{}, bandHigh{};
    std::string note;
};

// What the front end certifies about one box of the state (a cell, or an image box in a chain): an enclosure of its image under Q
// (Q^-1 when `backward`) for every parameter in the box, the certified cone expansion of |v_xi| (0: the cone test failed or the
// enclosure diverged) and the sup-row norm of DQ. `image` is not wrapped in x.
struct HalfPeriodCellData { numerics::IVec2 image{}; double expansion{}, norm{}; bool diverged{}; };
[[nodiscard]] HalfPeriodCellData halfPeriodCellData(const HalfPeriodCoverSettings& settings, const numerics::IVec2& cell);

[[nodiscard]] HalfPeriodCoverReport halfPeriodCover(const HalfPeriodCoverSettings& settings);

// (W1) and (W2) for the pair of covers of one parameter box.
struct HalfPeriodVerdict {
    double dUnstable{}, dStable{}, sum{}, margin{};
    bool w1Certified{};                      // both covers certified and d_u + d_s < 1
    double rho1{}, lambdaSquaredRho2{};
    bool w2Certified{};                      // forward cover certified, rho_1 < 1 and Lambda^2 rho_2 < 1 for Lambda = min(2, rho_2^(-1/4))
};
[[nodiscard]] HalfPeriodVerdict halfPeriodVerdict(const HalfPeriodCoverReport& forward, const HalfPeriodCoverReport& backward);

}  // namespace dynsyslab::core
