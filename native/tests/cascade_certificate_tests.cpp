// Tests of the cascade certificate (core/CascadeCertificate.hpp) on small grids, and of the universal amplitudes.
#include <dynsyslab/core/CascadeCertificate.hpp>
#include <dynsyslab/core/UniversalAmplitudes.hpp>
#include <dynsyslab/core/UniversalJets.hpp>

#include <dynsyslab/core/RenormalizationClasses.hpp>
#include <dynsyslab/core/RenormalizationSpectrum.hpp>

#include "../src/CascadeTurns.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
template <class F> bool refused(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
}

int main() {
    try {
        using namespace dynsyslab::core;
        using dynsyslab::numerics::Interval;
        DrivenSineOscillator osc;
        osc.beta = Interval(0.75); osc.a = osc.kappa = 2.25; osc.stepsPerPeriod = 64; osc.order = 10;
        const dynsyslab::numerics::IVec2 domain{Interval(-1.05, -0.03), Interval(2.60, 3.12)};
        {   // At gamma = 1.03 the only periodic orbit of this twin is the attracting one; nothing reaches the edge nearby.
            osc.amplitude = Interval(1.03);
            InvariantGraphOptions options; options.initialGrid = 64; options.refinements = 8; options.threads = 4;
            const auto r = classifyInvariantSet(osc, domain, options);
            require(r.components.size() == 1 && r.components[0].kind == "attracting_orbit", "one sink at the start");
            require(r.components[0].cyclicPeriod == 1 && r.components[0].expansion < 1, "it is a fixed point of the map");
            // Comparing x modulo 2 pi keeps the sink: its image misses the hull moved by any nonzero number of turns.
            auto angular = options; angular.angular = true;
            const auto ra = classifyInvariantSet(osc, domain, angular);
            require(ra.components.size() == 1 && ra.components[0].kind == "attracting_orbit", "one sink at the start, angular");
            options.refinements = 2;
            for (const auto& t : certifyIsolation(osc, domain, 1.03, 1.0302, options, 2)) require(t.proved && t.margin >= 1, "isolated");
            // A rectangle whose edge cuts through the attractor must not be accepted.
            const dynsyslab::numerics::IVec2 bad{Interval(-0.43, -0.03), Interval(2.60, 3.12)};
            for (const auto& t : certifyIsolation(osc, bad, 1.03, 1.0301, options, 0)) require(!t.proved, "an orbit on the edge is refused");
        }
        {   // Past the first flip a coarse grid sees the sink of period 2 and the saddle, and must not call the whole a sink.
            osc.amplitude = Interval(1.075);
            InvariantGraphOptions options; options.initialGrid = 64; options.refinements = 3; options.threads = 4;
            for (const auto& c : classifyInvariantSet(osc, domain, options).components)
                require(c.kind == "saddles" || !c.excludesPowerOfTwoSinks() , "a sink of period 2 is not excluded");
            InvariantComponent three; three.cyclicPeriod = 3; require(three.excludesPowerOfTwoSinks(), "period 3");
            three.cyclicPeriod = 4; require(!three.excludesPowerOfTwoSinks(), "period 4");
        }
        {   // The angular mode needs P(x + 2 pi, v) = P(x, v) + (2 pi, 0): a linear or cubic term must be refused, not certified.
            DrivenSineOscillator duffing = osc;
            duffing.amplitude = Interval(1.03);
            InvariantGraphOptions options; options.initialGrid = 64; options.refinements = 0; options.angular = true; options.threads = 4;
            for (const auto term : {&DrivenSineOscillator::linear, &DrivenSineOscillator::cubic}) {
                auto o = duffing; o.*term = 0.5;
                require(refused([&] { (void)classifyInvariantSet(o, domain, options); }), "angular with a polynomial force refused");
                require(refused([&] { (void)certifyIsolation(o, domain, 1.03, 1.0301, options, 0); }), "angular isolation refused");
                require(refused([&] { (void)certifyRegularSaddle(o, domain, options, 1); }), "angular saddle refused");
            }
            auto sine = duffing; sine.bias = 0.2;   // the bias keeps the force 2 pi-periodic
            require(!refused([&] { (void)classifyInvariantSet(sine, domain, options); }), "angular with sine and bias accepted");
        }
        {   // Turn numbers (CascadeTurns.hpp): a box whose image meets the box moved by m != 0 turns may hold a rotating orbit.
            using dynsyslab::numerics::IVec2;
            const double turn = 6.283185307179586;
            const IVec2 hull{Interval(-1, 1), Interval(0, 1)};
            require(cascade::returnsWithoutTurning(hull, IVec2{Interval(-0.5, 0.5), Interval(0.2, 0.3)}), "no turn");
            require(!cascade::returnsWithoutTurning(hull, IVec2{Interval(turn - 0.5, turn + 0.5), Interval(0.2, 0.3)}), "one turn forward");
            require(!cascade::returnsWithoutTurning(hull, IVec2{Interval(-3 * turn + 0.9, -3 * turn + 1.5), Interval(0.2, 0.3)}), "three back");
            require(cascade::returnsWithoutTurning(hull, IVec2{Interval(turn - 0.5, turn + 0.5), Interval(1.5, 2)}), "velocities apart");
            require(cascade::returnsWithoutTurning(hull, IVec2{Interval(1 + turn + 1e-9, 2 + turn), Interval(0.2, 0.3)}), "just past the edge");
            require(!cascade::returnsWithoutTurning(hull, IVec2{Interval(1 + turn - 1e-9, 2 + turn), Interval(0.2, 0.3)}), "touching the edge");
            // In a hull wider than a turn, an image near one end meets the hull again one turn back.
            require(!cascade::returnsWithoutTurning(IVec2{Interval(-4, 4), Interval(0, 1)}, IVec2{Interval(3.5, 3.6), Interval(0.5, 0.6)}), "wide hull");
        }
        {   // The ratio measured on the logistic, quadratic and pendulum cascades is 2.951007.
            const auto u = universalAmplitudes(20, 2);
            require(std::abs(u.delta - 4.669201609102991) < 1e-11 && std::abs(u.alpha + 2.502907875095893) < 1e-11, "delta and alpha");
            require(std::abs(u.rho - 0.8769427859) < 1e-9, "gap ratio");
            require(!u.nontrivial.at(0) && u.nontrivial.at(1), "alpha^-2 only changes coordinates");
            require(std::abs(u.eigenvalues[1] + 0.12365271255) < 1e-9, "second eigenvalue");
            require(std::abs(u.events[2].amplitude[1] / u.events[0].amplitude[1] - 2.9510072) < 1e-6, "merge to flip amplitude ratio");
            // The merge surface one level up is the end of the family: its amplitude differs by one factor lambda.
            require(std::abs(u.events[4].amplitude[1] * u.eigenvalues[1] / u.events[2].amplitude[1] - 1) < 1e-6, "levels agree");
        }
        {   // Event jets in Koopman coordinates reproduce the first- and second-order constants and the level relation
            // H_merge(v) = H_full(lambda v) / delta at second order (UniversalJets.hpp).
            const auto j = universalJets(24, 2, 2);
            const auto at = [&](std::vector<int> n) { return std::size_t(std::find(j.indices.begin(), j.indices.end(), n) - j.indices.begin()); };
            const auto& flip = j.events.at(0); const auto& merge = j.events.at(2); const auto& full = j.events.at(4);
            require(std::abs(merge.invariant[at({0, 0})] + 0.18781429017586) < 1e-10, "merge position");
            require(std::abs(merge.invariant[at({1, 0})] - 2.95100721202) < 1e-8, "merge amplitude along lambda_2");
            require(std::abs(flip.selfSecond[0] + 3.122721795) < 1e-7 && std::abs(merge.selfSecond[0] - 1.669829505) < 1e-7, "second order");
            for (const auto& n : j.indices) {
                double l = 1; for (std::size_t q = 0; q < n.size(); ++q) for (int p = 0; p < n[q]; ++p) l *= j.eigenvalues[q];
                const double r = merge.coefficient[at(n)] * j.delta / (l * full.coefficient[at(n)]);
                require(std::abs(r - 1) < (n[1] > 0 ? 1e-4 : 1e-6), "merge one level below full chaos");
            }
            require(j.resonanceMargin > 1e-4, "nonresonant");
        }
        {   // Other cascades: published constants of the quartic family and of period tripling, and the known quadratic spectrum.
            const auto two = renormalizationSpectrum(2, 2);
            require(std::abs(two.delta - 4.669201609102991) < 1e-12 && two.values.at(1).coordinateOrder == 2, "quadratic doubling");
            require(std::abs(two.values.at(2).value + 0.123652712552687) < 1e-12 && std::abs(two.values.at(3).value + 0.0573070210667) < 1e-12, "scaling fields");
            const auto four = renormalizationSpectrum(4, 2, 44);
            require(std::abs(four.delta - 7.28468621707) < 1e-9 && std::abs(four.alpha + 1.69030297140) < 1e-9, "quartic doubling");
            const auto three = renormalizationSpectrum(2, 3, 30);
            require(std::abs(three.delta - 55.247026588) < 1e-7 && std::abs(three.alpha + 9.27734111557) < 1e-9, "period tripling");
        }
        {   // The other terms of the force: a Duffing step agrees with its derivative by differences.
            DrivenSineOscillator duffing;
            duffing.beta = Interval(0.3); duffing.linear = -1; duffing.cubic = 1; duffing.bias = 0.1; duffing.omega = 1.2;
            duffing.amplitude = Interval(0.28); duffing.stepsPerPeriod = 96; duffing.order = 12;
            const auto at = [&](double x, double v) { return enclosePeriod(duffing, dynsyslab::numerics::IVec2{Interval(x), Interval(v)}); };
            const double h = 1e-5;
            const auto d = at(-0.7, 0.58).derivative;
            const auto p = at(-0.7 + h, 0.58).image.center, m = at(-0.7 - h, 0.58).image.center;
            require(std::abs((p[0] - m[0]) / (2 * h) - d[0].mid()) < 1e-6 && std::abs((p[1] - m[1]) / (2 * h) - d[2].mid()) < 1e-6, "Duffing derivative");
            // Liouville: det DP = exp(-beta T).
            const auto det = d[0] * d[3] - d[1] * d[2];
            const double exact = std::exp(-0.3 * 2 * 3.14159265358979323846 / 1.2);
            require(det.lo <= exact && exact <= det.hi, "area contraction");
        }
        std::cout << "cascade certificate tests passed\n";
        {   // W^u of the quadratic doubling class reproduces the positions of UniversalJets (u_superstable / u_flip, u_merge / u_flip).
            const auto w = classManifold(2, 2, 30, 12, 1.2);
            bool superstable = false, merge = false;
            for (const auto& e : w.events) {
                if (e.name == "superstable_2" && std::abs(e.ratio - 0.59189418791) < 1e-9) superstable = true;
                if (e.name == "merge" && std::abs(e.ratio + 0.18781429018) < 1e-9) merge = true;
            }
            require(superstable && merge, "class manifold positions");
            const auto t = classManifold(2, 3, 30, 12, 1.2);   // tripling: delta = 55.247 (Derrida, Gervois & Pomeau 1979)
            require(std::abs(t.delta - 55.247026588672) < 1e-6, "tripling delta");
            // Collocation: at degree 2 it agrees with the series; at degree 6 (van der Weele, Capel & Kluiving 1987: delta 9.2962).
            const auto c2 = classManifoldCollocation(2, 2, 40, 1.2);
            bool ss = false;
            for (const auto& e : c2.events) if (e.name == "superstable_2" && std::abs(e.ratio - 0.59189418791) < 1e-7) ss = true;
            require(std::abs(c2.delta - 4.669201609102) < 1e-8 && ss, "collocation reproduces degree 2");
            const auto c6 = classManifold(6, 2, 40, 12, 1.2);
            bool s3 = false;
            for (const auto& e : c6.events) if (e.name == "superstable_3" && std::abs(e.ratio + 0.3038422184) < 1e-6) s3 = true;
            require(c6.basis == "chebyshev_y" && std::abs(c6.delta - 9.2962468328) < 1e-7 && s3, "degree 6 doubling");
            // Tripling by collocation: quadratic agrees with the series; quartic, which the series seed loses, converges.
            require(std::abs(classManifoldCollocation(2, 3, 40, 1.2).delta - 55.247026588672) < 1e-5, "collocation tripling");
            require(std::abs(classManifold(4, 3, 40, 12, 1.2).delta - 85.791629085) < 1e-6, "quartic tripling");
        }
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
