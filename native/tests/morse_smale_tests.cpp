// Tests of the Morse-Smale box certificate (core/MorseSmaleCertificate.hpp) on the driven pendulum
// theta'' + beta theta' + 2.25 sin theta = 2.25 gamma cos t: the census (including the first Bessel band), the absorbing
// band, the sink and saddle block proofs over a parameter box, and the cell-in-block test (MORSE_SMALE_CERTIFICATE.md).
// With arguments (half-width beta gamma [max_depth [slices [half]]]) it runs the whole-box proof and prints it; "half" certifies the
// half-period map G = S o flow(T/2) (MORSE_SMALE_CERTIFICATE.md, "Half-period map").
#include <dynsyslab/core/MorseSmaleCertificate.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
double wrapAngle(double x) { return x - 6.283185307179586 * std::floor((x + 3.141592653589793) / 6.283185307179586); }
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main(int argc, char** argv) {
    try {
        using namespace dynsyslab::core;
        using dynsyslab::numerics::Interval;
        MorseSmaleSettings s;
        // Census: one sink and one saddle at (2.5, 1.5); two mirror sinks and two saddles at (2.0, 2.5).
        const auto c1 = periodOneCensus(s, 2.5, 1.5);
        require(c1.size() == 2, "census (2.5, 1.5): two fixed points, found " + std::to_string(c1.size()));
        const auto c2 = periodOneCensus(s, 2.0, 2.5);
        require(c2.size() == 4, "census (2.0, 2.5): four fixed points, found " + std::to_string(c2.size()));
        // The absorbing band is centred on kappa gamma beta / (1 + beta^2) with half-height a / beta (plus 2%).
        const auto band = detail::absorbingBand(s, Interval(2.0), Interval(8.0));
        require(std::abs(0.5 * (band[0] + band[1]) - 7.2) < 1e-12 && std::abs(band[1] - band[0] - 2 * 1.02 * 1.125) < 1e-9, "band");

        if (argc > 4 && std::string(argv[1]) == "sink") {   // probe: tests.exe sink half-width beta gamma [radius]
            const double bw = std::stod(argv[2]), b0 = std::stod(argv[3]), g0 = std::stod(argv[4]);
            const double r = argc > 5 ? std::stod(argv[5]) : s.sinkRadius;
            const auto t0 = std::chrono::steady_clock::now();
            const auto osc = detail::morseSmaleOscillator(s, Interval(b0 - bw, b0 + bw), Interval(g0 - bw, g0 + bw));
            for (const auto& g : periodOneCensus(s, b0, g0)) {
                if (!(std::abs(g.mu1) < 1 && std::abs(g.mu2) < 1)) continue;
                const auto b = detail::proveSinkMoving(osc, g, r, s.slices);
                std::cout << "moving sink (" << b0 << ", " << g0 << ") +- " << bw << ": proved " << b.proved << " radius " << b.radius[0]
                          << " q " << b.contraction << " " << b.note << " seconds "
                          << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "\n";
            }
            return 0;
        }
        if (argc > 3) {   // probe: tests.exe half-width beta gamma [max_depth [slices]]
            const double bw = std::stod(argv[1]);   // probe: tests.exe half-width beta gamma [maxDepth]
            const double b0 = std::stod(argv[2]), g0 = std::stod(argv[3]);
            if (argc > 4) s.maxDepth = std::stoi(argv[4]);
            if (argc > 5) s.slices = std::stoi(argv[5]);
            if (argc > 6) s.halfPeriod = std::string(argv[6]) == "half";   // certify G = S o flow(T/2) instead of P
            const auto p = certifyMorseSmaleBox(s, Interval(b0 - bw, b0 + bw), Interval(g0 - bw, g0 + bw));
            std::cout << "box (" << b0 << ", " << g0 << ") +- " << bw << ": proved " << p.proved << " fold " << p.foldProved << " sinks "
                      << p.sinks << " saddles " << p.saddles << " depth " << p.depth << " cells " << p.cells << " images " << p.images
                      << " seconds " << p.seconds << " " << p.failure << "\n";
            for (const auto& b : p.blocks)
                std::cout << "  " << b.kind << " proved " << b.proved << " radius " << b.radius[0] << "," << b.radius[1] << " q "
                          << b.contraction << " " << b.note << "\n";
            return 0;
        }
        // Blocks at (2.9, 4) +- 1e-4: the sink (multiplier 0.38) and the saddle (2.70) of the census, proved over the box.
        // The whole-box proof (graph included; 815 s at max_depth 4) runs with: tests.exe 0.0001 2.9 4.0 4.
        const auto t0 = std::chrono::steady_clock::now();
        const Interval beta(2.9 - 1e-4, 2.9 + 1e-4), gamma(4.0 - 1e-4, 4.0 + 1e-4);
        const auto osc = detail::morseSmaleOscillator(s, beta, gamma);
        const auto c3 = periodOneCensus(s, 2.9, 4.0);
        require(c3.size() == 2, "census (2.9, 4): two fixed points, found " + std::to_string(c3.size()));
        int sinks = 0, saddles = 0;
        for (const auto& g : c3) {
            const bool sink = std::abs(g.mu1) < 1 && std::abs(g.mu2) < 1;
            const auto blk = sink ? detail::proveSink(osc, g, 0.05) : detail::proveSaddleSliced(osc, g, 0.1, s.slices);
            std::cout << blk.kind << " block proved " << blk.proved << " radius " << blk.radius[0] << " q " << blk.contraction << "\n";
            require(blk.proved, blk.kind + " block at (2.9, 4)");
            (sink ? sinks : saddles) += 1;
        }
        require(sinks == 1 && saddles == 1, "one sink and one saddle at (2.9, 4)");
        // The moving sink block over the same box (fixed-point curve by parametric Krawczyk, contraction in the sink's frame).
        for (const auto& g : c3)
            if (std::abs(g.mu1) < 1 && std::abs(g.mu2) < 1) {
                const auto mv = detail::proveSinkMoving(osc, g, 0.05, s.slices);
                std::cout << "moving sink proved " << mv.proved << " radius " << mv.radius[0] << " q " << mv.contraction << "\n";
                require(mv.proved, "moving sink block at (2.9, 4)");
            }
        // The half-period map G = S o flow(T/2): G o G = P, so the multipliers of the G-fixed points are square roots of P's
        // (here both P-fixed points are symmetric, G-fixed); the validated G(G(x)) and P(x) enclosures of the saddle agree; the
        // blocks of G are proved over the same box, with winding -1 for the hilltop point (S(pi) = -pi).
        {
            MorseSmaleSettings sg = s;
            sg.halfPeriod = true;
            const auto cg = periodOneCensus(sg, 2.9, 4.0);
            require(cg.size() == 2, "G census (2.9, 4): two fixed points, found " + std::to_string(cg.size()));
            for (const auto& p : c3) {   // the multiplier of P is the square of one of G
                bool found = false;
                for (const auto& q : cg)
                    found = found || (std::hypot(wrapAngle(p.x[0] - q.x[0]), p.x[1] - q.x[1]) < 1e-6 && !q.complex && !p.complex &&
                                      std::abs(q.mu1 * q.mu1 - p.mu1) < 1e-6 * (1 + std::abs(p.mu1)) &&
                                      std::abs(q.mu2 * q.mu2 - p.mu2) < 1e-6 * (1 + std::abs(p.mu2)));
                require(found, "G census: mu_G^2 = mu_P at a fixed point");
            }
            const auto oscG = detail::morseSmaleOscillator(sg, beta, gamma);
            require(oscG.stepsPerPeriod % 16 == 0 && oscG.halfPeriod, "G oscillator: whole steps in half a period");
            // G(G(x)) against P(x) at the saddle centre, parameters thin.
            const auto thin = detail::morseSmaleOscillator(sg, Interval(2.9), Interval(4.0));
            const auto thinP = detail::morseSmaleOscillator(s, Interval(2.9), Interval(4.0));
            for (const auto& g : cg) {
                const auto x = LohnerSet::box({Interval(g.x[0] + 0.01), Interval(g.x[1] - 0.02)});
                const auto gg = detail::periodImage(thin, detail::periodImage(thin, x)).hull();
                const auto pp = detail::periodImage(thinP, x).hull();
                for (int i = 0; i < 2; ++i) {
                    const double lo = std::max(gg[std::size_t(i)].lo, pp[std::size_t(i)].lo), hi = std::min(gg[std::size_t(i)].hi, pp[std::size_t(i)].hi);
                    require(lo <= hi, "G(G(x)) and P(x) enclosures overlap");
                }
            }
            int gs = 0, gz = 0;
            for (const auto& g : cg) {
                const bool sink = std::abs(g.mu1) < 1 && std::abs(g.mu2) < 1;
                const auto blk = sink ? detail::proveSink(oscG, g, 0.05) : detail::proveSaddleSliced(oscG, g, 0.1, sg.slices);
                std::cout << "G " << blk.kind << " block proved " << blk.proved << " radius " << blk.radius[0] << " winding " << blk.winding << " q " << blk.contraction << "\n";
                require(blk.proved, "G " + blk.kind + " block at (2.9, 4)");
                (sink ? gs : gz) += 1;
            }
            require(gs == 1 && gz == 1, "G: one sink and one saddle at (2.9, 4)");
        }
        // Cells strictly inside a block are recognised, with the 2 pi lift.
        MorseSmaleBlock box;
        box.center = {0.0, 0.0};
        box.radius = {0.1, 0.1};
        require(detail::cellInBlock(box, {Interval(-0.05, 0.05), Interval(-0.05, 0.05)}, true), "cell in block");
        require(detail::cellInBlock(box, {Interval(6.25, 6.3), Interval(0, 0.05)}, true), "cell in block, lifted");
        require(!detail::cellInBlock(box, {Interval(0.05, 0.15), Interval(0, 0.05)}, true), "cell across the block edge");
        std::cout << "total " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s\n";
        std::cout << "morse smale tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "morse smale tests FAILED: " << e.what() << "\n";
        return 1;
    }
}
