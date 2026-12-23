// Tests of the covering-relation checker and the horseshoe search (CoveringRelations.hpp, HorseshoeSearch.hpp) on the Henon
// map, whose horseshoes at the classical parameters a = 1.4, b = 0.3 are known (Zgliczynski 1997, Nonlinearity 10:243;
// Galias & Zgliczynski 2001, Nonlinearity 14:909).
#include <dynsyslab/core/CrossedForm.hpp>
#include <dynsyslab/core/HorseshoeSearch.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}  // namespace

int main(int argc, char** argv) {
    try {
        using namespace dynsyslab;
        using numerics::Interval;
        using numerics::IVec2;
        const bool verbose = argc > 1;
        // Spectral radius bounds: the golden-mean shift and the full 2-shift.
        const auto golden = core::spectralRadiusBounds({1, 1, 1, 0}, 2);
        const double phi = (1 + std::sqrt(5.0)) / 2;
        require(golden.lower <= phi && phi <= golden.upper && golden.upper - golden.lower < 1e-12, "golden mean bounds");
        const auto full = core::spectralRadiusBounds({1, 1, 1, 1}, 2);
        require(full.lower <= 2 && 2 <= full.upper && full.lower > 2 - 1e-12, "full shift bounds");
        const auto reducible = core::spectralRadiusBounds({1, 1, 0, 0, 3, 0, 0, 0, 0}, 3);
        require(reducible.lower <= 3 && 3 <= reducible.upper && reducible.lower > 2.999, "reducible matrix: largest component");

        // Disjointness, with and without an angle.
        const core::HSet a{{0, 0}, {1, 0, 0, 1}}, b{{3, 0}, {1, 0, 0, 1}}, c{{1.5, 0}, {1, 0, 0, 1}};
        require(core::hsetsDisjoint({a, b}, 0), "separated squares");
        require(!core::hsetsDisjoint({a, c}, 0), "overlapping squares");
        const core::HSet d{{3 + 6.283185307179586 - 3, 0}, {1, 0, 0, 1}};
        require(!core::hsetsDisjoint({a, d}, 6.283185307179586), "overlap after a 2 pi translation");

        // A linear saddle: (x, y) -> (3x, y/3) covers the unit square onto itself with degree +1, and not a far square.
        core::ValidatedSetMap linear = [](const core::LohnerSet& s) {
            const numerics::IVec2 fc{Interval(3) * Interval(s.center[0]), Interval(s.center[1]) / Interval(3)};
            return core::lohnerImage(s, fc, {Interval(3), Interval(0), Interval(0), Interval(1) / Interval(3)});
        };
        const core::HSet unit{{0, 0}, {1, 0, 0, 1}}, far{{0, 5}, {1, 0, 0, 1}};
        const auto lin = core::checkCoverings(linear, unit, {unit, far});
        require(lin.outcomes[0].proved && lin.outcomes[0].degree == 1, "linear saddle covers the square");
        require(!lin.outcomes[1].proved, "no covering of a square it misses");

        // The Henon map at the classical parameters: search, then prove.
        const double A = 1.4, B = 0.3;
        core::PlanarPointMap henon = [A, B](const core::PlanarPoint& x) { return core::PlanarPoint{1 + x[1] - A * x[0] * x[0], B * x[0]}; };
        core::HorseshoeSearchOptions options;
        options.maxIterate = 8;
        options.samples = 2000;
        options.margin = 0.14;
        options.widthFactor = 1.2;
        const auto found = core::searchHorseshoe(henon, {0.1, 0.1}, false, 0, options);
        if (verbose) {
            std::printf("saddle (%.6f, %.6f) multipliers %.4f %.4f, spine %zu points, length %.4f\n", found.saddle[0], found.saddle[1],
                        found.unstableMultiplier, found.stableMultiplier, found.spine.size(), found.spineArc.empty() ? 0.0 : found.spineArc.back());
            std::printf("search: %s; k = %zu, %zu sets, estimate %.4f, precheck %d\n", found.note.c_str(), found.iterate, found.sets.size(),
                        found.entropyEstimate, int(found.precheck));
            for (const auto& h : found.sets)
                std::printf("  c (%.6f, %.6f) u (%.6f, %.6f) s (%.6f, %.6f)\n", h.center[0], h.center[1], h.frame[0], h.frame[2], h.frame[1], h.frame[3]);
        }
        require(found.found && found.sets.size() >= 2, "horseshoe candidate for Henon");
        core::HorseshoeRequest request;
        request.sets = found.sets;
        request.mapIterate = double(found.iterate);
        const auto cert = core::certifyHorseshoe(core::henonSetMap(Interval(A), Interval(B), found.iterate), request);
        if (verbose) {
            std::printf("certified: disjoint %d, %zu edges, rho in [%.6f, %.6f], h >= %.6f, %zu enclosures\n", int(cert.disjoint),
                        cert.edges.size(), cert.spectral.lower, cert.spectral.upper, cert.entropyLowerBound, cert.enclosures);
            for (const auto& f : cert.failures) std::printf("  %s\n", f.c_str());
        }
        require(cert.disjoint && cert.entropyLowerBound > 0, "Henon horseshoe proved: positive entropy");
        // Open condition: the same h-sets work for a whole parameter box.
        const auto box = core::certifyHorseshoe(core::henonSetMap(Interval(A - 1e-4, A + 1e-4), Interval(B - 1e-4, B + 1e-4), found.iterate), request);
        if (verbose) std::printf("box: %zu edges, h >= %.6f\n", box.edges.size(), box.entropyLowerBound);
        require(box.entropyLowerBound > 0, "Henon horseshoe proved on a parameter box");
        {   // Crossed form of a linear saddle (u, s) -> (3u, s/3) on the unit square: P = u'/3, Q = s/3, lambda = 1/3.
            const core::HSet unit{{0, 0}, {1, 0, 0, 1}};
            core::ValidatedJacobianMap lin = [](const core::LohnerSet& x) {
                const numerics::IMat2 J{Interval(3), Interval(0), Interval(0), Interval(1) / Interval(3)};
                return core::JacobianEnclosure{core::lohnerImage(x, numerics::multiply(J, IVec2{Interval(x.center[0]), Interval(x.center[1])}), J), J};
            };
            const auto x = core::certifyCrossedForm(lin, {unit}, {{0, 0, 0, 1}}, 0);
            require(x.edges[0].proved && x.fullShift.size() == 1 && std::abs(x.lambda - 1.0 / 3) < 1e-12 && x.edges[0].signA == 1, "crossed form of a linear saddle");
        }
        {   // Crossed form of the proved Henon horseshoe: the hypotheses of DynLib.CrossedForm.full_shift.
            const auto x = core::certifyCrossedForm(core::henonJacobianMap(Interval(A), Interval(B), found.iterate), found.sets, cert.edges, 0);
            if (verbose) {
                std::printf("crossed form: proved %d (all edges %d), full shift on %zu symbols, lambda %.6f, %zu enclosures\n", int(x.proved), int(x.allEdges), x.fullShift.size(), x.lambda, x.enclosures);
                for (const auto& e : x.edges) std::printf("  %zu -> %zu: lip_P %.4f lip_Q %.4f sign %d |A| >= %.4f %s\n", e.from, e.to, e.lipP, e.lipQ, e.signA, e.minAbsA, e.failure.c_str());
            }
            require(x.proved && x.lambda < 1 && x.fullShift.size() >= 2, "crossed form of the Henon horseshoe: a full shift");
            // Differential: without fail-fast and ordering the verdicts and every number are the same (fewer enclosures: pieces of a dropped relation are skipped).
            core::CrossedFormOptions plain;
            plain.failFast = false; plain.worstFirst = false;
            const auto y = core::certifyCrossedForm(core::henonJacobianMap(Interval(A), Interval(B), found.iterate), found.sets, cert.edges, 0, plain);
            bool same = x.proved == y.proved && x.lambda == y.lambda && x.enclosures <= y.enclosures && x.fullShift == y.fullShift && x.edges.size() == y.edges.size();
            for (std::size_t i = 0; same && i < x.edges.size(); ++i)
                same = x.edges[i].lipP == y.edges[i].lipP && x.edges[i].lipQ == y.edges[i].lipQ && x.edges[i].minAbsA == y.edges[i].minAbsA &&
                       x.edges[i].pieces == y.edges[i].pieces && x.edges[i].proved == y.edges[i].proved;
            if (verbose) std::printf("plain: proved %d lambda %.9g enc %zu vs %.9g %zu\n", int(y.proved), y.lambda, y.enclosures, x.lambda, x.enclosures);
            require(same, "crossed form of the Henon horseshoe: identical with and without fail-fast");
        }
        std::cout << "covering relations tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
