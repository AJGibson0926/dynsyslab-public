// Tests of the time-sliced cover (core/SlicedCover.hpp) on the pendulum a = kappa = 2.25, omega = 1. With no arguments: the weak
// forcing check (beta, A) = (2.9, 0.1) on a thin box, forward and backward, where the nonwandering set is one sink and one hilltop
// saddle, so the true box dimensions are 0; the cover must contain the saddle, drop the sink, and certify (W1) and (W2).
// With arguments: beta A halfWidth slices coarseTheta coarseOmega depth [stepsPerPeriod] [mode 0 forward, 1 backward, 2 both,
// 3 forward then backward masked by the forward cover's alive cells (environment SC_LAYERS_F, SC_ITERATE_F, SC_LAYERS_B for the two covers)].
#include <dynsyslab/core/SlicedCover.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
using dynsyslab::numerics::Interval;
void require(bool ok, const std::string& m) { if (!ok) throw std::runtime_error(m); }

SlicedCoverSettings settings(double beta, double amp, double hw, int K, int cT, int cW, int depth, bool backward, std::size_t steps) {
    SlicedCoverSettings s;
    s.beta = Interval(beta - hw, beta + hw);
    s.amplitude = Interval(amp - hw, amp + hw);
    s.slices = K; s.coarseTheta = cT; s.coarseOmega = cW; s.maxDepth = depth; s.backward = backward;
    s.stepsPerPeriod = steps;
    if (const char* t = std::getenv("SC_TARGET")) s.targetDimension = std::atof(t);
    if (const char* t = std::getenv("SC_LAYERS")) s.layers = std::atoi(t);
    if (const char* t = std::getenv("SC_ITERATE")) s.iterate = std::atoi(t);
    return s;
}
void print(const char* tag, const SlicedCoverReport& r) {
    for (const auto& l : r.log) std::cout << tag << " " << l << "\n";
    std::cout << tag << " depth " << r.depth << " sinks " << r.sinkBlocks << " certified " << r.certified << " d<= " << r.dimension << " rho1 " << r.rho1
              << " rho2 " << r.rho2 << " images " << r.images << " jacobians " << r.jacobians << " " << r.seconds << " s";
    if (!r.note.empty()) std::cout << " | " << r.note;
    std::cout << "\n";
    for (const auto& c : r.components)
        std::cout << tag << "   component: " << c.nodes << " nodes (" << c.cellsLayer0 << " in layer 0) rho_0 " << c.rhoCount << " rho_1 " << c.rho1 << " rho_2 "
                  << c.rho2 << " lambda " << c.lambda << " d<= " << c.dimension << " cone " << c.coneAspect << " certified " << c.certified << " at theta [" << c.thetaLo << ", " << c.thetaHi << "] omega [" << c.omegaLo << ", " << c.omegaHi << "]\n";
}
void verdict(const SlicedCoverReport& f, const SlicedCoverReport& b) {
    const auto v = slicedVerdict(f, b);
    std::cout << "verdict: d_u " << v.dUnstable << " d_s " << v.dStable << " sum " << v.sum << " W1 " << v.w1Certified << " | rho_1 " << v.rho1 << " rho_2 "
              << v.rho2 << " Lambda " << v.Lambda << " Lambda^2 rho_2 " << v.lambdaSquaredRho2 << " W2 " << v.w2Certified << "\n";
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 1) {
            // Forward: one layer (cells snapped once per half period). Backward: Q^-1 expands by e^11 per half period, so its cell
            // enclosures diverge unless the cells are snapped at every slice (4 layers); its bound is looser.
            auto fs = settings(2.9, 0.1, 1e-4, 4, 32, 4, 3, false, 48);
            auto bs = settings(2.9, 0.1, 1e-4, 4, 32, 4, 4, true, 48);
            fs.layers = 1; bs.layers = 4; bs.targetDimension = 0.6;
            const auto f = slicedCover(fs);
            const auto b = slicedCover(bs);
            print("fwd", f); print("bwd", b); verdict(f, b);
            require(f.sinkBlocks == 1 && b.sinkBlocks == 1, "the sink block is proved and used in both covers");
            require(!f.components.empty() && !b.components.empty(), "the saddle's cells survive pruning (the cover contains the fixed point)");
            for (const auto& c : f.components) require(c.rhoCount >= 1.0 - 1e-12, "a component containing a fixed point has radius at least 1");
            // Cross-mask: the backward cover restricted to the forward cover's alive cells is a sound sub-cover that still contains the
            // saddle (the mirrored fixed point of Q), keeps only cells that meet the mask, and is no looser than the unmasked one.
            auto ms = bs;
            ms.keep = f.aliveBoxes; ms.keepMirrored = true;
            const auto bm = slicedCover(ms);
            print("bwd-masked", bm);
            require(!bm.aliveBoxes.empty() && bm.aliveBoxes.size() <= b.aliveBoxes.size(), "the mask removes cells and keeps the saddle's");
            for (const auto& c : bm.aliveBoxes) {
                bool in = false;
                for (const auto& k : f.aliveBoxes) in = in || (std::abs(std::remainder(0.5 * (c[0] + c[1]) + 0.5 * (k[0] + k[1]), 2 * 3.141592653589793)) <= 0.5 * (c[1] - c[0]) + 0.5 * (k[1] - k[0]) + 1e-9
                                                              && std::abs(0.5 * (c[2] + c[3]) - 0.5 * (k[2] + k[3])) <= 0.5 * (c[3] - c[2]) + 0.5 * (k[3] - k[2]) + 1e-9);
                require(in, "every masked alive cell meets a mirrored forward cell");
            }
            require(bm.dimension <= b.dimension + 1e-12 && bm.certified, "masking never loosens the certified dimension");
            const auto v = slicedVerdict(f, b);
            require(f.dimension < 0.3 && b.dimension < 0.7, "box dimension bounds of the saddle");
            require(v.w1Certified && v.w2Certified, "(W1) and (W2) certified at the weak-forcing check");
            std::cout << "sliced cover tests passed\n";
            return 0;
        }
        const double beta = std::atof(argv[1]), amp = argc > 2 ? std::atof(argv[2]) : 0.1, hw = argc > 3 ? std::atof(argv[3]) : 1e-4;
        const int K = argc > 4 ? std::atoi(argv[4]) : 4, cT = argc > 5 ? std::atoi(argv[5]) : 32, cW = argc > 6 ? std::atoi(argv[6]) : 4,
                  depth = argc > 7 ? std::atoi(argv[7]) : 3;
        const std::size_t steps = argc > 8 ? std::size_t(std::atoi(argv[8])) : 48;
        const int mode = argc > 9 ? std::atoi(argv[9]) : 2;
        SlicedCoverReport f, b;
        if (mode == 3) {
            auto fs = settings(beta, amp, hw, K, cT, cW, depth, false, steps), bs = settings(beta, amp, hw, K, cT, cW, depth, true, steps);
            fs.layers = std::getenv("SC_LAYERS_F") ? std::atoi(std::getenv("SC_LAYERS_F")) : 1;
            fs.iterate = std::getenv("SC_ITERATE_F") ? std::atoi(std::getenv("SC_ITERATE_F")) : 1;
            bs.layers = std::getenv("SC_LAYERS_B") ? std::atoi(std::getenv("SC_LAYERS_B")) : K;
            bs.iterate = 1;
            bs.targetDimension = 0;   // refine through every depth; the report keeps the best certified one
            f = slicedCover(fs); print("fwd", f);
            bs.keep = f.aliveBoxes; bs.keepMirrored = true;
            b = slicedCover(bs); print("bwd-masked", b);
            verdict(f, b);
            return 0;
        }
        if (mode != 1) { f = slicedCover(settings(beta, amp, hw, K, cT, cW, depth, false, steps)); print("fwd", f); }
        if (mode != 0) { b = slicedCover(settings(beta, amp, hw, K, cT, cW, depth, true, steps)); print("bwd", b); }
        if (mode == 2) verdict(f, b);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
