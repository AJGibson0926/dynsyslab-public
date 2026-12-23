// Gate for the universal certificates UC1-UC3 (core/UniversalSpectrum.hpp; docs/architecture/UNIVERSAL_SPECTRUM.md).
// Usage: dynsyslab_universal_spectrum_tests [terms rhoCount threshold tau productOrder rhoOuter]
#include <dynsyslab/core/UniversalSpectrum.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    using namespace dynsyslab::core;
    const int terms = argc > 1 ? std::stoi(argv[1]) : 30;
    const double rhoCount = argc > 2 ? std::stod(argv[2]) : 0.0150, threshold = argc > 3 ? std::stod(argv[3]) : 0.0152;
    const double tau = argc > 4 ? std::stod(argv[4]) : 0.005, rhoOuter = argc > 6 ? std::stod(argv[6]) : 1.6;
    const int order = argc > 5 ? std::stoi(argv[5]) : 4;
    try {
        const auto r = certifyUniversalSpectrum(terms, rhoCount, threshold, tau, order, rhoOuter);
        std::cout.precision(12);
        std::cout << "UC1 count outside " << r.rhoCount << ": " << (r.countProved ? "PROVED" : "not proved") << " (fixed point radius "
                  << r.fixedPointRadius << ") " << r.countNote << "\n";
        for (std::size_t i = 0; i < r.centre.size(); ++i) std::cout << "  disc " << r.centre[i] << " +- " << r.radius[i] << "\n";
        std::cout << "  float moduli below the threshold:";
        for (double x : r.floatSpectrum) std::cout << " " << x;
        std::cout << "\nUC2 lambda_2^2 = " << r.lambda2Squared << ": " << (r.nonresonanceProved ? "PROVED" : "not proved") << ", "
                  << r.ratesChecked << " rates, nearest " << r.nearestRate << " gap " << r.nearestRateGap << "\n";
        std::cout << "UC3 at g: min |G'| on the disc >= " << r.derivativeMin << ": " << (r.derivativeNonzero ? "PROVED" : "not proved") << "\n";
        std::cout << "(" << r.seconds << " s)\n";
        const bool ok = r.countProved && r.nonresonanceProved && (rhoOuter <= 1.5 || r.derivativeNonzero);
        std::cout << (ok ? "universal spectrum tests passed\n" : "universal spectrum tests FAILED\n");
        return ok ? 0 : 1;
    } catch (const std::exception& e) {
        std::cout << "universal spectrum test failed: " << e.what() << "\n";
        return 1;
    }
}
