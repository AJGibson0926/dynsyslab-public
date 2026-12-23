// Front end of the outer cover for the half-period map of the driven pendulum; see core/HalfPeriodCover.hpp. Cell images and
// Jacobians come from the Morse-Smale certificate's validated slices (slice 0 of 2 is the half period): Lohner 1987, Zgliczynski
// 2002 (Found. Comput. Math. 2:429), Wilczak and Zgliczynski 2011. Cones: Newhouse 2004. Weighted covers: Wang and Young 2001
// (Commun. Math. Phys. 218:1). Perron bounds: Collatz 1942, Wielandt 1950 (OuterCoverBounds.cpp).
#include <dynsyslab/core/HalfPeriodCover.hpp>

#include "MorseSmaleInternal.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace detail::ms;
constexpr double kInf = std::numeric_limits<double>::infinity();

struct Eval {
    IVec2 image{};
    double mu{0.0};          // certified expansion of |v_xi| in the cone (0: cone test failed or the image diverged)
    double norm{kInf};       // sup-row norm of DQ
    bool diverged{false};
};

class Front {
public:
    explicit Front(const HalfPeriodCoverSettings& s) : s_(s) {
        MorseSmaleSettings ms;
        ms.a = s.a; ms.kappa = s.kappa; ms.omega = s.omega; ms.phase = s.phase;
        ms.stepsPerPeriod = s.stepsPerPeriod; ms.order = s.order;
        const auto band = detail::absorbingBand(ms, s.beta, s.amplitude);
        low_ = band[0]; high_ = band[1];
        DrivenSineOscillator osc = detail::morseSmaleOscillator(ms, s.beta, s.amplitude);
        if (s.backward) {   // time reversal tau = T/2 - t: beta -> -beta, phase -> pi - phase
            osc.beta = Interval(0.0) - s.beta;
            osc.phase = kPi - s.phase;
        }
        if (osc.stepsPerPeriod % 2) throw std::invalid_argument("half-period cover: an even number of steps per period is needed");
        box_ = detail::ms::sliceBox(osc, 0, 2);
        grid_ = CellGrid{Interval(-kPi, kPi), Interval(low_, high_), s.nTheta, s.nOmega, true};
    }
    const CellGrid& grid() const { return grid_; }
    double low() const { return low_; }
    double high() const { return high_; }

    // The flow part over the box: forward Q(x) = -phi(x); backward Q^-1(x) = R phi_rev(-theta, omega), R = diag(1, -1).
    const Eval& eval(const IVec2& cell) {
        const std::array<double, 4> key{cell[0].lo, cell[0].hi, cell[1].lo, cell[1].hi};
        auto it = cache_.find(key);
        if (it != cache_.end()) return it->second;
        Eval e;
        IVec2 in = cell;
        if (s_.backward) in[0] = Interval(0.0) - cell[0];   // phi_rev starts from (-theta, omega); theta -> -theta is a symmetry of the cell grid
        try {
            const LohnerSet set = LohnerSet::box(in);
            const LohnerSet img = detail::ms::sliceImage(box_, set);
            const IVec2 h = img.hull();
            e.image = s_.backward ? IVec2{h[0], Interval(0.0) - h[1]} : IVec2{Interval(0.0) - h[0], Interval(0.0) - h[1]};
            IMat2 D = detail::ms::sliceJacobian(box_, set, Mat2{1.0, 0.0, 0.0, 1.0}, point(Mat2{1.0, 0.0, 0.0, 1.0}));
            if (s_.coneAxisIsOmega) { std::swap(D[0], D[3]); std::swap(D[1], D[2]); }
            const auto cn = cones(D, s_.coneAspect);
            e.mu = cn.unstableInvariant ? cn.expansion : 0.0;
            e.norm = std::max(D[0].mag() + D[1].mag(), D[2].mag() + D[3].mag());
            if (!std::isfinite(e.norm) || !std::isfinite(h[0].lo) || !std::isfinite(h[0].hi)) throw std::runtime_error("nonfinite");
        } catch (const std::exception&) {
            e.diverged = true;
            e.image = {Interval(-1e3, 1e3), Interval(-1e3, 1e3)};   // the whole circle: an over-count, never an under-count
            e.mu = 0.0;
            e.norm = kInf;
        }
        ++images_;
        return cache_.emplace(key, e).first->second;
    }

    CellBranches branches() {
        return [this](const IVec2& cell) {
            const Eval& e = eval(cell);
            if (recording_ && seed_ >= 0) {
                auto& st = seeds_[std::size_t(seed_)];
                st.minMu = std::min(st.minMu, e.mu);
                st.maxNorm = std::max(st.maxNorm, e.norm);
                st.diverged = st.diverged || e.diverged;
                if (e.mu <= 0.0) ++st.failures;
            }
            // contraction of the inverse branch along the leaves, rounded up; 1 where uncertified (flagged through the seed)
            const double c = e.mu > 0.0 ? (Interval(1.0) / Interval(e.mu)).hi : 1.0;
            return std::vector<CoverBranch>{{e.image, c}};
        };
    }
    void startRecording(int cells) { seeds_.assign(std::size_t(cells), SeedStat{}); recording_ = true; }
    void setSeed(int id) { seed_ = id; }
    struct SeedStat { double minMu{kInf}; double maxNorm{0.0}; bool diverged{false}; std::size_t failures{0}; };
    const std::vector<SeedStat>& seedStats() const { return seeds_; }
    std::size_t images() const { return images_; }

private:
    HalfPeriodCoverSettings s_;
    OscillatorBox box_;
    CellGrid grid_;
    double low_{}, high_{};
    std::map<std::array<double, 4>, Eval> cache_;
    std::vector<SeedStat> seeds_;
    bool recording_{false};
    int seed_{-1};
    std::size_t images_{0};
};
}  // namespace

HalfPeriodCellData halfPeriodCellData(const HalfPeriodCoverSettings& s, const numerics::IVec2& cell) {
    Front front(s);
    const Eval& e = front.eval(cell);
    return {e.image, e.mu, e.norm, e.diverged};
}

HalfPeriodCoverReport halfPeriodCover(const HalfPeriodCoverSettings& s) {
    if (s.iterate < 1) throw std::invalid_argument("half-period cover: iterate must be at least 1");
    const auto t0 = std::chrono::steady_clock::now();
    Front front(s);
    HalfPeriodCoverReport r;
    r.iterate = s.iterate;
    r.bandLow = front.low();
    r.bandHigh = front.high();
    const CellGrid& g = front.grid();
    r.cells = g.cells();
    const CellBranches cb = front.branches();
    // One-step cover over all cells (not recorded), pruned: the invariant set lies in the surviving cells.
    OuterCover first = buildOuterCover(g, cb);
    std::vector<char> alive;
    r.alive = pruneCover(first, alive);
    front.startRecording(g.cells());
    IterateOptions opt;
    opt.maxChains = s.maxChains;
    opt.seeds = &alive;
    opt.onSeed = [&front](int id) { front.setSeed(id); };
    OuterCover cover = buildIteratedCover(g, cb, s.iterate, opt);
    std::vector<char> alive2;
    pruneCover(cover, alive2);
    const auto counting = weightedSpectralBound(cover, 0.0);
    r.components = int(counting.components.size());
    r.rhoIterate = counting.rho;
    r.rhoPerStep = iterateRootBound(counting.rho, s.iterate);
    // Per component: a certified rate where it matters (rho_m > 1); the box dimension is the largest over the components.
    r.certified = true;
    r.lambdaMin = kInf;
    double dim = 0.0;
    for (const auto& comp : counting.components) {
        double mu = kInf, norm = 0.0;
        bool bad = false;
        for (const int node : comp.nodes) {
            const auto& st = front.seedStats()[std::size_t(node)];
            mu = std::min(mu, st.minMu);
            norm = std::max(norm, st.maxNorm);
            bad = bad || st.diverged;
            r.uncertifiedBranches += st.failures;
        }
        r.lambdaMax = std::max(r.lambdaMax, norm);
        if (bad) { r.certified = false; ++r.divergedImages; continue; }
        if (comp.rho <= 1.0) continue;   // counts bounded: dimension 0, no rate needed
        if (!(mu > 1.0)) { r.certified = false; r.lambdaMin = std::min(r.lambdaMin, 0.0); continue; }
        const double lambda = numerics::log(Interval(mu)).lo;
        r.lambdaMin = std::min(r.lambdaMin, lambda);
        dim = std::max(dim, boxDimensionBoundIterate(comp.rho, lambda, s.iterate));
    }
    if (r.lambdaMin == kInf) r.lambdaMin = 0.0;
    r.dimension = dim;
    r.images = front.images();
    // (W2) moments of the whole cover, per step.
    r.rho1PerStep = iterateRootBound(weightedSpectralBound(cover, 1.0).rho, s.iterate);
    r.rho2PerStep = iterateRootBound(weightedSpectralBound(cover, 2.0).rho, s.iterate);
    if (r.uncertifiedBranches > 0) r.note = "cone test failed on some branches of the surviving cells";
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return r;
}

HalfPeriodVerdict halfPeriodVerdict(const HalfPeriodCoverReport& f, const HalfPeriodCoverReport& b) {
    HalfPeriodVerdict v;
    v.dUnstable = f.dimension;
    v.dStable = b.dimension;
    const auto sum = dimensionSumCondition(f.dimension, b.dimension);
    v.sum = sum.sum;
    v.margin = sum.margin;
    v.w1Certified = f.certified && b.certified && sum.holds;
    v.rho1 = f.rho1PerStep;
    // Lambda of (W2) is the free threshold 1 < Lambda < 4 of Lemma C4-Bd (research/palis/PALIS-PROGRAMME.md), not a bound on DQ:
    // Lambda^2 rho_2 < 1 for some Lambda > 1 holds exactly when rho_2 < 1. The first version of this verdict used the sup norm of DQ
    // (f.lambdaMax), which is 7 to 230 here and made the test fail for a reason that is not in the programme.
    const double Lambda = f.rho2PerStep > 0 ? std::min(2.0, std::pow(f.rho2PerStep, -0.25)) : 2.0;
    v.lambdaSquaredRho2 = (Interval(Lambda) * Interval(Lambda) * Interval(f.rho2PerStep)).hi;
    v.w2Certified = f.certified && v.rho1 < 1.0 && v.lambdaSquaredRho2 < 1.0 && Lambda > 1.0;
    return v;
}

}  // namespace dynsyslab::core
