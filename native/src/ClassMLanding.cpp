// Landing constant a_1 of an even unimodal map by a Lyapunov weight on a partition (statement: core/ClassMLanding.hpp).
//
// Method. Let V(x) = |(f^n)'(x)| e^(-lambda n) for a landing orbit (x, ..., f^(n-1)(x) outside C, f^n(x) in C). If W > 0 is a function with
// W = 1 on C and |f'(x)| e^(-lambda) W(f(x)) >= W(x) for x outside C, then V(x) = prod_j |f'(x_j)| e^(-lambda) >= prod_j W(x_j) / W(x_(j+1))
// = W(x) / W(x_n) = W(x). Such a W is built on a finite partition of [0, d] into cells Q (f is even, so |x| suffices): the greatest solution of
// W(Q) <= e^(-lambda) inf_Q |f'| min{W(Q') : Q' meets |f(Q)|} is the limit of the monotone iteration started from a cap (a Gauss-Seidel
// sweep never increases a value), and the first sweep that changes nothing proves the inequality for the rounded numbers. This is the
// adapted-metric form of the Lyapunov-function argument for expanding maps off a neighbourhood of the critical point (Misiurewicz 1981,
// Publ. Math. IHES 53, Theorem 1.3 gives the existence; the weights are its constructive form). The cells are refined geometrically toward 0
// and toward the critical orbit, where f' vanishes or the orbit passes through a repelling fixed point and W varies like a power of the distance.
#include "certify/ClassM.hpp"

#include <dynsyslab/core/Progress.hpp>

#include <algorithm>
#include <cmath>

namespace dynsyslab::core::certify {
namespace {

std::vector<double> buildEdges(const MapEval& f, const ClassMOptions& o) {
    std::vector<double> special;   // magnitudes of the critical orbit f(0), f^2(0), ...
    double c = f.phi(Interval(0)).mid();
    special.push_back(std::abs(c));
    for (int j = 1; j < o.landingSteps; ++j) { c = f.jets(Interval(c)).value.mid(); special.push_back(std::abs(c)); }
    std::vector<double> e{0.0, o.delta1, o.domain};
    for (double x = o.delta1; x < 0.3; x *= o.ratio) e.push_back(x);
    for (double x = o.gridStep; x < o.domain; x += o.gridStep) if (x > o.delta1) e.push_back(x);
    for (const double p : special) {
        e.push_back(p);
        for (double s = o.minScale; s < 0.3; s *= o.ratio) { e.push_back(p - s); e.push_back(p + s); }
    }
    std::sort(e.begin(), e.end());
    std::vector<double> out;
    const auto forced = [&](double x) { return x == 0.0 || x == o.delta1 || x == o.domain; };
    for (const double x : e) {
        if (x < 0 || x > o.domain || (x != 0 && x < o.delta1)) continue;
        if (!out.empty() && x - out.back() < 1e-12) {
            if (forced(x) && !forced(out.back())) out.back() = x;
            continue;
        }
        out.push_back(x);
    }
    return out;
}

struct CellData { double dLow{}; std::size_t i0{}, i1{}; bool isC{}; };

}  // namespace

void classMLandingConstant(const MapEval& f, const ClassMOptions& o, ClassMResult& r) {
    const std::vector<double> edges = buildEdges(f, o);
    const std::size_t N = edges.size() - 1;
    r.cells = N;
    std::vector<CellData> data(N);
    r.imageInDomain = true;
    for (std::size_t i = 0; i < N; ++i) {
        data[i].isC = edges[i + 1] <= o.delta1;
        if (data[i].isC) continue;
        if (i % 512 == 0 && !ProgressSink::get().poll("class_m_cells", i, N - i)) { r.budgetExhausted = true; return; }
        const MapJets j = f.jets(Interval(edges[i], edges[i + 1]));
        data[i].dLow = lowerAbs(j.d1);
        double lo = j.value.lower(), hi = j.value.upper();
        // |f(Q)| as an interval of magnitudes
        double mlo = lo > 0 ? lo : hi < 0 ? -hi : 0, mhi = std::max(std::abs(lo), std::abs(hi));
        if (mhi > o.domain) {
            if (!o.assumeInvariant) r.imageInDomain = false;
            mhi = o.domain; mlo = std::min(mlo, mhi);
        }
        const auto j0 = std::lower_bound(edges.begin(), edges.end(), mlo) - edges.begin();
        const auto j2 = std::upper_bound(edges.begin(), edges.end(), mhi) - edges.begin();
        data[i].i0 = std::size_t(std::max<std::ptrdiff_t>(0, j0 - 1));
        data[i].i1 = std::size_t(std::min<std::ptrdiff_t>(std::ptrdiff_t(N) - 1, j2 - 1));
    }
    if (!r.imageInDomain) return;   // f(I) in I is not shown: no statement
    const double ef = numerics::roundDown(std::exp(-o.lambdaStar) * (1 - 1e-14));   // e^(-lambda), rounded down
    const double cap = 1e18;
    std::vector<double> W(N, cap);
    for (std::size_t i = 0; i < N; ++i) if (data[i].isC) W[i] = 1;
    std::size_t sweep = 0;
    bool changed = true;
    while (changed && sweep < o.maxSweeps) {
        if (!ProgressSink::get().poll("class_m_weights", sweep, o.maxSweeps - sweep)) { r.budgetExhausted = true; r.sweeps = sweep; return; }
        changed = false;
        ++sweep;
        for (std::size_t i = N; i-- > 0;) {
            if (data[i].isC) continue;
            double m = cap;
            for (std::size_t k = data[i].i0; k <= data[i].i1; ++k) m = std::min(m, W[k]);
            const double t = numerics::roundDown(numerics::roundDown(ef * data[i].dLow) * m);
            if (t < W[i]) { W[i] = t; changed = true; }
        }
        double mn = cap;
        for (std::size_t i = 0; i < N; ++i) if (!data[i].isC) mn = std::min(mn, W[i]);
        if (mn < 1e-12) break;   // the weights are collapsing: no useful bound at this resolution
    }
    r.sweeps = sweep;
    r.weightsConverged = !changed;
    double mn = 1;
    std::size_t at = 0;
    for (std::size_t i = 0; i < N; ++i) if (!data[i].isC && W[i] < mn) { mn = W[i]; at = i; }
    r.a1 = r.weightsConverged ? mn : 0;
    r.a1At = 0.5 * (edges[at] + edges[at + 1]);
}

}  // namespace dynsyslab::core::certify
