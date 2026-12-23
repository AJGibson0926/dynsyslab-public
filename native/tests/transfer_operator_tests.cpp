// Tests of the transfer-operator module (core/TransferOperator.hpp) against exact spectra: the doubling map on analytic
// functions of [0,1] (2^-k) and on the circle ({1}), its essential radii on C^k and H^s, the Blaschke circle map and the
// analytic Anosov torus map of Slipantschuk, Bandtlow & Just with their closed-form resonances, the cycle expansion
// against both, Ulam's method for the logistic map (eigenvalue -1 of two bands) and the Henon map in 2-D.
#include <dynsyslab/core/TransferOperator.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
using cplx = std::complex<double>;

void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
double nearestTo(cplx z, const std::vector<cplx>& set) {
    double best = 1e300;
    for (const auto w : set) best = std::min(best, std::abs(z - w));
    return best;
}
std::vector<cplx> values(const TransferSpectrum& s) {
    std::vector<cplx> v;
    for (const auto& p : s.eigenpairs) v.push_back(p.value);
    return v;
}

void doublingInterval() {
    const auto map = transferMap("doubling_map", {{"b", 2}});
    TransferOptions o; o.size = 24; o.count = 12;
    const auto s = transferSpectrum(map, {"analytic", 0, 0, "interval"}, o);
    double worst = 0;
    for (int k = 0; k < 12; ++k) {   // the error follows the eigenvalue condition number (Bernoulli duals are derivatives)
        const double error = std::abs(s.eigenpairs[k].value - std::pow(2.0, -k));
        std::printf("  k = %2d: |lambda - 2^-k| %.2e, condition %.1e\n", k, error, s.eigenpairs[k].condition);
        require(error < 1e-12 * std::max(1.0, s.eigenpairs[k].condition), "doubling map: error beyond the conditioning");
        if (k < 9) worst = std::max(worst, error * std::pow(2.0, k));
    }
    std::printf("doubling on analytic functions of [0,1]: max relative error k < 9: %.2e; essential radius %g (%s)\n",
                worst, s.essential.radius, s.essential.status.c_str());
    require(worst < 1e-4, "doubling map: Chebyshev eigenvalues 2^-k");
    require(s.essential.radius == 0 && s.essential.status == "exact", "doubling map: analytic essential radius 0");
    require(s.eigenpairs[5].stable, "doubling map: 2^-5 stable under refinement");

    const auto ck = essentialRadius(map, {"ck", 3, 0, "interval"});
    const auto bv = essentialRadius(map, {"bv", 0, 0, "interval"});
    std::printf("doubling: essential radius on C^3 %.6f (exact 1/8), on BV %.6f (exact 1/2)\n", ck.radius, bv.radius);
    require(std::abs(ck.radius - 0.125) < 1e-9 && std::abs(bv.radius - 0.5) < 1e-9, "doubling: C^3 and BV essential radii");
    // On C^3 the eigenvalues 1, 1/2, 1/4 are outside the essential radius, 1/8 and below are not spectral data.
    const auto c3 = transferSpectrum(map, {"ck", 3, 0, "interval"}, o);
    require(!c3.eigenpairs[2].insideEssential && c3.eigenpairs[3].insideEssential, "doubling on C^3: 1/8 flagged");

    const auto cycles = cycleExpansion(map, 10, "interval");
    double cw = 0;
    for (int k = 0; k < 5; ++k) cw = std::max(cw, nearestTo(std::pow(2.0, -k), cycles.resonances));
    std::printf("doubling, cycle expansion to period 10: leading five resonances within %.2e of 2^-k\n", cw);
    require(cw < 1e-6, "doubling: cycle expansion resonances");
}

void doublingCircle() {
    const auto map = transferMap("doubling_map", {{"b", 2}});
    TransferOptions o; o.size = 32; o.count = 4;
    o.grid = {cplx(0.5, 0), cplx(0, 0.3), cplx(1.5, 0)};
    const auto l2 = transferSpectrum(map, {"l2", 0, 0, "circle"}, o);
    const auto h2 = transferSpectrum(map, {"sobolev", 2, 0, "circle"}, o);
    std::printf("doubling on the circle: |lambda_2| = %.1e; essential radius L2 %.4f, H^2 %.4f (exact 1, 1/4)\n",
                std::abs(l2.eigenpairs[1].value), l2.essential.radius, h2.essential.radius);
    // The rest is a nilpotent matrix (L e_n = e_{n/2}): Jordan blocks of length log2 K turn rounding into |lambda| ~ 1e-3.
    require(std::abs(l2.eigenpairs[0].value - 1.0) < 1e-12 && std::abs(l2.eigenpairs[1].value) < 1e-2, "doubling circle: {1, 0}");
    require(std::abs(l2.essential.radius - 1) < 1e-9 && std::abs(h2.essential.radius - 0.25) < 1e-9, "doubling circle: L2 and H^2 radii");
    const auto& p2 = l2.pseudospectrum->minimum;
    const auto& q2 = h2.pseudospectrum->minimum;
    std::printf("pseudospectrum at z = 0.5, 0.3i, 1.5: L2 %.2e %.2e %.2e; H^2 %.2e %.2e %.2e\n", p2[0], p2[1], p2[2], q2[0], q2[1], q2[2]);
    require(p2[0] < 0.02 && p2[1] < 0.02 && p2[2] > 0.4, "doubling circle: the L2 spectrum fills the unit disc");
    require(q2[0] > 10 * p2[0], "doubling circle: 0.5 is outside the H^2 essential spectrum");
    const auto cycles = cycleExpansion(map, 8);
    std::printf("doubling on the circle, cycle expansion: traces all 1 (%.12f), d(z) = 1 - z\n", cycles.traces.back());
    require(std::abs(cycles.traces.back() - 1) < 1e-10 && std::abs(cycles.coefficients[2]) < 1e-10, "doubling circle: d(z) = 1 - z");
}

void blaschke() {
    const auto map = transferMap("blaschke_circle", {{"r", 0.5}, {"alpha", 0.7}});
    TransferOptions o; o.size = 24; o.count = 9;
    const auto s = transferSpectrum(map, {"analytic", 0, 0.05}, o);
    std::printf("Blaschke r = 0.5: Fourier K = 24, max distance of the leading resonances to (-mu)^n: %.2e; residual of pair 2 %.1e\n",
                s.exactError, s.eigenpairs[1].residual);
    require(s.exactError < 1e-8, "Blaschke: Fourier resonances");
    require(s.eigenpairs[1].stable, "Blaschke: -mu stable");
    double cw = 0;
    for (const std::size_t period : {8, 12}) {
        const auto cycles = cycleExpansion(map, period);
        cw = 0;
        for (int k = 0; k < 5; ++k) cw = std::max(cw, nearestTo(map.exactResonances[k], cycles.resonances));
        std::printf("Blaschke, cycle expansion to period %zu: leading five resonances within %.2e\n", period, cw);
    }
    require(cw < 1e-6, "Blaschke: cycle expansion at period 12");
}

void anosovTorus() {
    const auto map = transferMap("anosov_torus", {{"r", 0.4}, {"alpha", 0.3}});
    TransferOptions o; o.size = 8; o.count = 9; o.refine = 1.25;
    const auto s = transferSpectrum(map, {"anisotropic", 0, 0.05}, o);
    const auto l2 = transferSpectrum(map, {"l2", 0, 0}, o);
    std::printf("Anosov torus r = 0.4: K = 8 (289 modes), leading resonances within %.2e of (-lambda)^n; residual of pair 2: "
                "anisotropic %.1e, L2 %.1e\n", s.exactError, s.eigenpairs[1].residual, l2.eigenpairs[1].residual);
    require(s.exactError < 1e-4, "Anosov torus: Fourier resonances");
    require(s.essential.radius == 0 && l2.essential.radius == 1, "Anosov torus: essential radii");
    require(!s.eigenpairs[1].insideEssential && l2.eigenpairs[1].insideEssential, "Anosov torus: L2 flags every resonance");
    const auto cycles = cycleExpansion(map, 7);
    double cw = 0;
    for (int k = 0; k < 3; ++k) cw = std::max(cw, nearestTo(map.exactResonances[k], cycles.resonances));
    std::printf("Anosov torus, cycle expansion to period 7 (%g fixed points of T^7): leading three resonances within %.2e%s\n",
                cycles.orbitCounts.back(), cw, cycles.note.c_str());
    require(cycles.orbitCounts[5] == 320 && cycles.orbitCounts.back() == 841, "Anosov torus: |det(A^n - I)| fixed points");
    require(cw < 1e-3, "Anosov torus: cycle expansion");
}

void ulam() {
    TransferOptions o; o.size = 400; o.count = 6; o.refine = 1.5; o.noise = 0; o.vectors = 1;
    const auto two = transferSpectrum(transferMap("logistic_map", {{"r", 3.6}}), {"bv"}, o);
    const auto one = transferSpectrum(transferMap("logistic_map", {{"r", 3.7}}), {"bv"}, o);
    std::printf("logistic Ulam, 400 bins: r = 3.6 nearest to -1: %.4f; r = 3.7 |lambda_2| = %.4f; BV essential radius %s\n",
                nearestTo(-1.0, values(two)), std::abs(one.eigenpairs[1].value), two.essential.status.c_str());
    require(nearestTo(-1.0, values(two)) < 0.02, "logistic 3.6: two bands give -1");
    require(std::abs(one.eigenpairs[1].value) < 0.97, "logistic 3.7: mixing gap");
    require(two.essential.status == "none", "logistic: not expanding, no BV bound");

    TransferOptions h; h.size = 80; h.samples = 16; h.count = 6; h.refine = 1.25; h.noise = 0; h.vectors = 1;
    const auto henon = transferSpectrum(transferMap("henon_map", {{"a", 1.4}, {"b", 0.3}}), {"bv"}, h);
    std::printf("Henon 1.4, 0.3, Ulam 80 x 80: %zu boxes in %zu closed classes, lambda_1 = %.12f, |lambda_2| = %.4f\n",
                henon.activeBoxes, henon.closedClasses, henon.eigenpairs[0].value.real(), std::abs(henon.eigenpairs[1].value));
    require(std::abs(henon.eigenpairs[0].value - 1.0) < 1e-9, "Henon: eigenvalue 1 on the closed classes");
    require(std::abs(henon.eigenpairs[1].value) < 0.99, "Henon: mixing gap");
}
}  // namespace

int main() {
    try {
        doublingInterval();
        doublingCircle();
        blaschke();
        anosovTorus();
        ulam();
    } catch (const std::exception& error) {
        std::cerr << "transfer operator tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "transfer operator tests passed\n";
    return 0;
}
