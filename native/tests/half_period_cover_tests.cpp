// Tests of the half-period cover front end (core/HalfPeriodCover.hpp): the validated image and cone data on the pendulum at a
// parameter proved Morse-Smale (beta, A) = (2.9, 4.0), where the nonwandering set is one sink and one saddle, so the true box
// dimensions are zero; the m-th iterate must tighten the certified bound.
#include <dynsyslab/core/HalfPeriodCover.hpp>

#include <dynsyslab/core/HalfPeriodMap.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <array>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
using dynsyslab::numerics::Interval;
using dynsyslab::core::halfPeriodMap;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

double gBeta = 2.9, gAmp = 4.0;
HalfPeriodCoverSettings pendulum(double halfWidth, int m, bool backward, int nTheta, int nOmega) {
    HalfPeriodCoverSettings s;
    s.beta = Interval(gBeta - halfWidth, gBeta + halfWidth);
    s.amplitude = Interval(gAmp - halfWidth, gAmp + halfWidth);
    s.iterate = m; s.backward = backward; s.nTheta = nTheta; s.nOmega = nOmega;
    return s;
}
void print(const char* tag, const HalfPeriodCoverReport& r) {
    std::cout << tag << " m=" << r.iterate << " cells " << r.cells << " alive " << r.alive << " comps " << r.components << " rho_m " << r.rhoIterate
              << " per-step " << r.rhoPerStep << " lambda " << r.lambdaMin << " Lambda " << r.lambdaMax << " d<= " << r.dimension
              << " rho1 " << r.rho1PerStep << " rho2 " << r.rho2PerStep << " certified " << r.certified << " images " << r.images
              << " bad " << r.uncertifiedBranches << " " << r.seconds << " s\n";
}


// Soundness of the enclosures against the numerical half-period map (DOP853, core/HalfPeriodMap.hpp): the image of sampled points of a
// cell, at the corners and middle of the parameter box, lies in the validated image; and x lies in the validated image under Q^-1 of
// a small box about Q(x). The pendulum is the library's `nonlinear_pendulum` with damping beta and forcing amplitude kappa A.
bool inWrapped(double x, double y, const Interval& th, const Interval& om) {
    const double twoPi = 2 * std::acos(-1.0);
    if (y < om.lo - 1e-9 || y > om.hi + 1e-9) return false;
    for (int k = -3; k <= 3; ++k)
        if (x + k * twoPi >= th.lo - 1e-9 && x + k * twoPi <= th.hi + 1e-9) return true;
    return false;
}
void enclosuresAreSound() {
    const double beta0 = 0.75, A0 = 1.0, hw = 2e-3, kappa = 2.25;
    HalfPeriodCoverSettings fs;
    fs.beta = Interval(beta0 - hw, beta0 + hw);
    fs.amplitude = Interval(A0 - hw, A0 + hw);
    HalfPeriodCoverSettings bs = fs;
    bs.backward = true;
    const std::array<std::array<double, 2>, 3> corners{{{beta0 - hw, A0 - hw}, {beta0, A0}, {beta0 + hw, A0 + hw}}};
    const double lo[2][2] = {{0.3, 0.1}, {-2.0, 0.4}}, width = 0.05;
    int checked = 0;
    for (const auto& c : corners) {
        SystemConfiguration cfg;
        cfg.identifier = "nonlinear_pendulum";
        cfg.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", 2.25}, {"damping_n_m_s", c[0]}};
        const auto system = createSystem(cfg);
        const SinusoidalDriver drive{kappa * c[1], 1 / (2 * std::acos(-1.0)), 0};
        HalfPeriodSettings h;
        h.angles = {0};
        h.stepsPerPeriod = 256;
        for (const auto& cell : lo) {
            const dynsyslab::numerics::IVec2 box{Interval(cell[0], cell[0] + width), Interval(cell[1], cell[1] + width)};
            const auto fwd = halfPeriodCellData(fs, box);
            require(!fwd.diverged, "forward image diverged");
            for (int i = 0; i <= 4; i += 2)
                for (int j = 0; j <= 4; j += 2) {
                    const double x = cell[0] + width * i / 4, v = cell[1] + width * j / 4;
                    const auto y = halfPeriodMap(*system, drive, h, {x, v});
                    require(inWrapped(y[0], y[1], fwd.image[0], fwd.image[1]),
                            "Q(x) outside the validated image at x = " + std::to_string(x) + ", " + std::to_string(v));
                    const dynsyslab::numerics::IVec2 around{Interval(y[0] - 0.01, y[0] + 0.01), Interval(y[1] - 0.01, y[1] + 0.01)};
                    const auto bwd = halfPeriodCellData(bs, around);
                    require(!bwd.diverged && inWrapped(x, v, bwd.image[0], bwd.image[1]),
                            "x outside the validated Q^-1 image of a box about Q(x), at x = " + std::to_string(x) + ", " + std::to_string(v));
                    ++checked;
                }
        }
    }
    std::cout << "enclosure soundness: " << checked << " forward and backward point checks passed\n";
}
// Lambda of (W2) is the free threshold 1 < Lambda < 4 (Lemma C4-Bd of the Palis programme), not a bound on DQ: with rho_2 < 1 and
// rho_1 < 1 the condition holds however large the derivative of Q is (lambdaMax = 230 here), and it fails with rho_2 >= 1.
void verdictUsesFreeLambda() {
    HalfPeriodCoverReport f, b;
    f.certified = b.certified = true;
    f.dimension = 0.3; b.dimension = 0.4;
    f.rho1PerStep = 0.5; f.rho2PerStep = 0.5; f.lambdaMax = 230.0;
    auto v = halfPeriodVerdict(f, b);
    require(v.w1Certified && v.w2Certified && v.lambdaSquaredRho2 < 1.0, "(W2) holds with rho_1, rho_2 < 1 whatever the sup norm of DQ");
    f.rho2PerStep = 1.01;
    v = halfPeriodVerdict(f, b);
    require(!v.w2Certified, "(W2) fails with rho_2 >= 1");
    f.rho2PerStep = 0.5; f.rho1PerStep = 1.0;
    require(!halfPeriodVerdict(f, b).w2Certified, "(W2) fails with rho_1 >= 1");
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 1) { verdictUsesFreeLambda(); enclosuresAreSound(); std::cout << "half period cover tests passed\n"; return 0; }
        const int nTheta = argc > 1 ? std::atoi(argv[1]) : 48, nOmega = argc > 2 ? std::atoi(argv[2]) : 6;
        const double hw = argc > 3 ? std::atof(argv[3]) : 1e-4;
        const int mMax = argc > 4 ? std::atoi(argv[4]) : 3;
        if (argc > 5) gBeta = std::atof(argv[5]);
        if (argc > 6) gAmp = std::atof(argv[6]);
        double previous = 1e9;
        for (int m = 1; m <= mMax; ++m) {
            const auto f = halfPeriodCover(pendulum(hw, m, false, nTheta, nOmega));
            print("forward ", f);
            require(f.alive > 0 && f.rhoIterate >= 1.0 - 1e-12, "the cover contains the fixed points: radius at least 1");
            require(f.rhoPerStep <= previous + 1e-9, "the per-step radius does not grow with m");
            previous = f.rhoPerStep;
        }
        std::cout << "half period cover tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
