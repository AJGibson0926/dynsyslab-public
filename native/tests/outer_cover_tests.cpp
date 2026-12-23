// Tests of the certified outer cell-graph cover (core/OuterCover.hpp, docs/architecture/OUTER_COVER.md): the Perron bound of
// the golden-mean shift, pruning, periodic grids, and a two-branch affine horseshoe whose box dimension, counts and (W1)/(W2)
// quantities are known exactly.
#include <dynsyslab/core/OuterCover.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
using dynsyslab::numerics::Interval;
using dynsyslab::numerics::IVec2;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

// The golden-mean shift: node 0 -> {0, 1}, node 1 -> {0}. rho = (1 + sqrt 5) / 2.
void goldenMean() {
    OuterCover c;
    c.out = {{{0, 1.0}, {1, 1.0}}, {{0, 1.0}}};
    const auto b = weightedSpectralBound(c, 0.0);
    const double phi = 0.5 * (1 + std::sqrt(5.0));
    require(b.components.size() == 1 && b.rho >= phi - 1e-15, "golden mean: certified bound below the true radius");
    require(b.rho - phi < 1e-12, "golden mean: bound within 1e-12, got excess " + std::to_string(b.rho - phi));
    require(b.components[0].sumOverMin >= 1.0 && b.components[0].v[0] > 0 && b.components[0].v[1] > 0, "positive vector");
    // Weighted by contraction 1/2 to the power 1: rho = phi / 2.
    OuterCover h = c;
    for (auto& row : h.out) for (auto& e : row) e.contraction = 0.5;
    const auto w = weightedSpectralBound(h, 1.0);
    require(w.rho >= phi / 2 - 1e-15 && w.rho - phi / 2 < 1e-12, "weighted golden mean");
}

// Transient cells and a dead end are pruned; two separate cycles give two components and the larger radius.
void pruningAndComponents() {
    OuterCover c;
    // 0 -> 1 -> 0 (radius 1), 2 -> 3 -> 2 and 3 -> 3 (radius phi), 4 -> 0 (no predecessor), 1 -> 5 (5 dead end), 3 -> 0.
    c.out = {{{1, 1.0}}, {{0, 1.0}, {5, 1.0}}, {{3, 1.0}}, {{2, 1.0}, {3, 1.0}, {0, 1.0}}, {{0, 1.0}}, {}};
    std::vector<char> alive;
    const int kept = pruneCover(c, alive);
    require(kept == 4 && !alive[4] && !alive[5], "pruning removes the source 4 and the dead end 5");
    const auto b = weightedSpectralBound(c, 0.0);
    require(b.components.size() == 2, "two nontrivial components");
    require(b.rho >= 0.5 * (1 + std::sqrt(5.0)) - 1e-15 && b.rho < 1.6181 + 1e-3, "the larger radius wins");
}

// A periodic angle grid: an image straddling the seam meets cells on both sides.
void periodicGrid() {
    CellGrid g{Interval(-3.141592653589793, 3.141592653589793), Interval(0.0, 1.0), 8, 1, true};
    std::vector<int> hit;
    g.cellsMeeting({Interval(3.0, 3.4), Interval(0.2, 0.3)}, hit);
    require(hit.size() == 2 && hit.front() == 0 && hit.back() == 7, "seam wraps to cells 0 and 7");
    g.cellsMeeting({Interval(-100.0, 100.0), Interval(0.2, 0.3)}, hit);
    require(hit.size() == 8, "a full turn meets every cell");
    g.nx = 8; g.periodicX = false;
    g.cellsMeeting({Interval(4.0, 5.0), Interval(0.2, 0.3)}, hit);
    require(hit.empty(), "outside a non-periodic grid: no cells");
}

// Two-branch affine horseshoe on the unit square. Strip A: x in [0, 0.2] -> (5 x, 0.2 y); strip B: x in [0.8, 1] ->
// (5 (x - 0.8), 0.8 + 0.2 y). The unstable factor is 5, so d_u = log 2 / log 5, and the stable dimension is the same.
std::vector<CoverBranch> horseshoe(const IVec2& cell) {
    std::vector<CoverBranch> out;
    for (const double lo : {0.0, 0.8}) {
        if (cell[0].hi < lo || cell[0].lo > lo + 0.2) continue;
        const Interval x(std::max(cell[0].lo, lo), std::min(cell[0].hi, lo + 0.2));
        out.push_back({{(x - Interval(lo)) * Interval(5.0), Interval(lo) + cell[1] * Interval(0.2)}, 0.2});
    }
    return out;
}

void horseshoeCover() {
    const double trueD = std::log(2.0) / std::log(5.0);
    // Grid sizes coprime to 5: on an aligned grid every window touches a neighbour through the outward rounding.
    CellGrid g{Interval(0.0, 1.0), Interval(0.0, 1.0), 127, 29, false};
    auto cover = buildOuterCover(g, horseshoe);
    std::vector<char> alive;
    const int kept = pruneCover(cover, alive);
    require(kept > 0 && kept < g.cells() / 2, "pruning leaves a thin set of cells, kept " + std::to_string(kept));
    const auto counting = weightedSpectralBound(cover, 0.0);
    require(counting.rho >= 2.0 - 1e-12, "soundness: the outer cover cannot have radius below the true 2, got " + std::to_string(counting.rho));
    require(counting.rho < 4.5, "outer cover radius is not wild: " + std::to_string(counting.rho));
    const double lambda = std::log(5.0) * (1 - 1e-12);
    const double d = boxDimensionBound(counting.rho, lambda);
    require(d >= trueD - 1e-12 && d < 0.8, "box dimension bound encloses the exact value " + std::to_string(trueD) + ", got " + std::to_string(d));
    // Cylinder counts: at r = 5^-n the exact count is 2^n; the bound must be above it.
    for (int n = 1; n <= 4; ++n) {
        const double r = std::pow(5.0, -n) * 1.0, bound = boxCountBound(counting, lambda, 1.0, r);
        require(bound >= std::pow(2.0, n), "count bound below the exact 2^n at n = " + std::to_string(n));
    }
    // (W1): the exact d_u + d_s = 2 log 2 / log 5 = 0.861 < 1, but this one-step cover overestimates (the window of a cell
    // meets about 3.4 alive cells, not 2), so its own sum may exceed 1; the arithmetic is checked, not the exact value.
    const auto w1 = dimensionSumCondition(d, d);
    require(w1.holds == (2 * d < 1.0) && std::abs(w1.sum - 2 * d) < 1e-12, "(W1) arithmetic");
    require(!dimensionSumCondition(0.6, 0.5).holds && dimensionSumCondition(0.4, 0.5).holds, "(W1) both outcomes");
    // (W2): rho_1 ~ 2 * 0.2 = 0.4 (about), rho_2 ~ 2 * 0.04. With Lambda = 1.2 both pass; with Lambda = 5 the second fails.
    const auto pass = momentConditions(cover, 1.2), fail = momentConditions(cover, 5.0);
    require(pass.rho1 >= 0.4 - 1e-12 && pass.rho1 < 1.0 && pass.rho2 >= 0.08 - 1e-12 && pass.holds, "(W2) passes at Lambda = 1.2");
    require(!fail.holds && fail.lambdaSquaredRho2 > 1.0, "(W2) fails at Lambda = 5");
    std::cout << "horseshoe: cells " << kept << ", rho_0 " << counting.rho << ", d <= " << d << " (exact " << trueD << "), rho_1 " << pass.rho1
              << ", rho_2 " << pass.rho2 << "\n";
}

// Under refinement the cover stays sound: the radius never drops below the true value 2 and the dimension bound keeps
// enclosing log 2 / log 5.
void refinementStaysSound() {
    for (const int n : {27, 127, 627}) {
        CellGrid g{Interval(0.0, 1.0), Interval(0.0, 1.0), n, 7, false};
        auto cover = buildOuterCover(g, horseshoe);
        std::vector<char> alive;
        pruneCover(cover, alive);
        const double rho = weightedSpectralBound(cover, 0.0).rho;
        require(rho >= 2.0 - 1e-12 && boxDimensionBound(rho, std::log(5.0) * (1 - 1e-12)) >= std::log(2.0) / std::log(5.0) - 1e-12,
                "soundness under refinement, n = " + std::to_string(n) + ", rho " + std::to_string(rho));
    }
}

// The cover of the m-th iterate: the certified bound stays sound (rho_m >= 2^m, d >= exact) and the per-step bound tightens as
// m grows, from the one-step overshoot toward the exact d = log 2 / log 5 = 0.4307 (the m-th root of the overcount factor -> 1).
void iterateTightens() {
    const double trueD = std::log(2.0) / std::log(5.0), lambda = std::log(5.0) * (1 - 1e-12);
    CellGrid g{Interval(0.0, 1.0), Interval(0.0, 1.0), 1003, 7, false};
    double previous = 10.0, first = 0.0, last = 0.0;
    for (int m = 1; m <= 4; ++m) {
        auto cover = buildIteratedCover(g, horseshoe, m);
        std::vector<char> alive;
        pruneCover(cover, alive);
        const double rho = weightedSpectralBound(cover, 0.0).rho;
        const double d = boxDimensionBoundIterate(rho, lambda, m);
        require(rho >= std::pow(2.0, m) - 1e-9, "iterate " + std::to_string(m) + ": soundness, rho_m >= 2^m, got " + std::to_string(rho));
        require(d >= trueD - 1e-12, "iterate " + std::to_string(m) + ": the dimension bound encloses the exact value");
        require(d <= previous + 1e-12, "iterate " + std::to_string(m) + ": the bound does not loosen, " + std::to_string(d) + " vs " + std::to_string(previous));
        const auto w = momentConditionsIterate(cover, 1.2, m);
        require(w.rho1 >= 0.4 - 1e-12 && w.rho2 >= 0.08 - 1e-12, "iterate moments are above the exact 0.4 and 0.08");
        std::cout << "iterate m = " << m << ": rho_m " << rho << ", per-step " << iterateRootBound(rho, m) << ", d_u <= " << d << ", d_u + d_s <= " << 2 * d << "\n";
        if (m == 1) first = d;
        last = d;
        previous = d;
    }
    require(last < first - 0.05, "the m = 4 bound is clearly below the one-step bound");
    require(2 * last < 1.0, "(W1) holds from the m = 4 cover although the one-step cover fails it: " + std::to_string(2 * last));
    require(buildIteratedCover(g, horseshoe, 1).out.size() == buildOuterCover(g, horseshoe).out.size(), "m = 1 is the plain cover");
}
}  // namespace

int main() {
    try {
        goldenMean();
        pruningAndComponents();
        periodicGrid();
        horseshoeCover();
        refinementStaysSound();
        iterateTightens();
        std::cout << "outer cover tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
