// The transfer operator on a chosen space: dispatch to the discretization the space calls for, the essential spectral
// radius of that space, and the flags that separate spectral data from discretization artefacts
// (core/TransferOperator.hpp; docs/architecture/TRANSFER_OPERATORS.md).
//
// Essential radii, sampled on a grid (a numerical bound, not an enclosure), each the best of the n-step bounds n <= steps:
//  - BV: lim (sup 1/|(T^n)'|)^(1/n) (Hofbauer & Keller 1982, Math. Z. 180:119; Keller 1984, Monatsh. Math. 94:313).
//  - C^k: exp P(-(k+1) ln|T'|) = lim (sup_x sum_{T^n y = x} |(T^n)'(y)|^-(k+1))^(1/n) (Ruelle 1989, Commun. Math. Phys.
//    125:239; Collet & Isola 1991, Commun. Math. Phys. 139:551).
//  - H^s on the circle: exp(P(-(1 + 2s) ln|T'|)/2) (Baladi 2018, Dynamical Zeta Functions and Dynamical Determinants for
//    Hyperbolic Maps, ch. 2, with p = 2); s = 0 is L^2.
//  - analytic, for analytic expanding maps with full branches: 0, the operator is nuclear (Ruelle 1976, Invent. Math.
//    34:231; Bandtlow & Jenkinson 2008, Adv. Math. 218:902); anisotropic analytic for the SBJ torus maps: 0 (compact,
//    Slipantschuk, Bandtlow & Just 2017, Theorem 1.1).
//  - anisotropic order t on a hyperbolic torus map: max(Lambda_u^-t, Lambda_s^t) (Baladi & Tsujii 2007, Ann. Inst. Fourier
//    57:127; Gouezel & Liverani 2006, Ergod. Th. Dynam. Sys. 26:189), with the expansion Lambda_u sampled, an estimate.
#include <dynsyslab/core/TransferOperator.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using cplx = std::complex<double>;

std::string resolvedGeometry(const TransferMap& map, const FunctionSpace& space) {
    if (map.kind == "torus" || map.kind == "plane") return map.kind;
    if (!space.geometry.empty()) {
        if (space.geometry != "interval" && space.geometry != "circle") throw std::invalid_argument("geometry must be interval or circle");
        if (space.geometry == "circle" && !map.lift) throw std::invalid_argument(map.name + " is not a circle map");
        return space.geometry;
    }
    return map.kind;
}

bool fullBranches(const TransferMap& map) {
    const double span = map.upper - map.lower;
    for (std::size_t k = 0; k + 1 < map.laps.size(); ++k) {
        const double a = map.laps[k], b = map.laps[k + 1], eps = 1e-12 * (b - a);
        const double fa = map.f(a + eps), fb = map.f(b - eps);
        if (std::min(fa, fb) > map.lower + 1e-8 * span || std::max(fa, fb) < map.upper - 1e-8 * span) return false;
    }
    return true;
}

// min over n <= steps of (sup_x sum_{T^n y = x} |(T^n)'(y)|^-exponent)^(1/n), sampled at 97 points; recursion through the
// preimage tree (at most 4096 leaves a point).
double pressureBound(const TransferMap& map, double exponent, std::size_t steps) {
    double best = std::numeric_limits<double>::infinity();
    std::vector<double> sums;
    for (std::size_t n = 1; n <= steps; ++n) {
        double sup = 0;
        bool truncated = false;
        for (int i = 0; i < 97; ++i) {
            const double x = map.lower + (i + 0.5) / 97 * (map.upper - map.lower);
            std::vector<std::pair<double, double>> level{{x, 1.0}};   // points and their weights 1/|(T^j)'|
            for (std::size_t j = 0; j < n && !truncated; ++j) {
                std::vector<std::pair<double, double>> next;
                for (const auto& [y, w] : level)
                    for (const auto& [z, v] : transfer_detail::preimages(map, y)) next.emplace_back(z, w * v);
                level.swap(next);
                truncated = level.size() > 4096;
            }
            if (truncated) break;
            double sum = 0;
            for (const auto& [y, w] : level) sum += std::pow(w, exponent);
            sup = std::max(sup, sum);
        }
        if (truncated) break;
        best = std::min(best, std::pow(sup, 1.0 / double(n)));
    }
    return best;
}

// (sup_x 1/|(T^n)'(x)|)^(1/n), best over n, sampled along forward orbits of 2001 points.
double contractionBound(const TransferMap& map, std::size_t steps) {
    double best = std::numeric_limits<double>::infinity();
    std::vector<double> x(2001), w(2001, 1.0);
    for (std::size_t i = 0; i < x.size(); ++i) x[i] = map.lower + (i + 0.5) / double(x.size()) * (map.upper - map.lower);
    for (std::size_t n = 1; n <= steps; ++n) {
        double sup = 0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            w[i] /= std::abs(map.df(x[i]));
            x[i] = map.f(x[i]);
            sup = std::max(sup, w[i]);
        }
        best = std::min(best, std::pow(sup, 1.0 / double(n)));
    }
    return best;
}

// The smallest expansion rate of a hyperbolic torus map: min over a 48 x 48 grid of the largest singular value of DT^n,
// to the power 1/n.
double torusExpansion(const TransferMap& map, std::size_t steps) {
    double least = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 48; ++i)
        for (int j = 0; j < 48; ++j) {
            Point2 x{(i + 0.5) / 48, (j + 0.5) / 48};
            Eigen::Matrix2d m = Eigen::Matrix2d::Identity();
            for (std::size_t n = 0; n < steps; ++n) {
                const auto J = map.jacobian(x, 1.0);
                Eigen::Matrix2d d;
                d << J[0], J[1], J[2], J[3];
                m = d * m;
                x = map.image(x);
            }
            least = std::min(least, Eigen::JacobiSVD<Eigen::Matrix2d>(m).singularValues()(0));
        }
    return std::pow(least, 1.0 / double(steps));
}
}  // namespace

EssentialRadius essentialRadius(const TransferMap& map, const FunctionSpace& space, std::size_t steps) {
    const auto geometry = resolvedGeometry(map, space);
    (void)functionSpaceLabel(space);   // validates the kind
    EssentialRadius e;
    if (geometry == "plane" || (geometry == "torus" && space.kind == "bv")) {
        e.radius = 1; e.status = "none";
        e.formula = "Ulam's method for a planar map";
        e.note = "No essential-radius bound applies to Ulam's method for a hyperbolic or dissipative planar map: only the "
                 "eigenvalue 1, its density (the physical measure) and the peripheral spectrum are reliable; the rest is "
                 "the spectrum of a stochastic perturbation of the map.";
        e.reference = "Dellnitz & Junge 1999, SIAM J. Numer. Anal. 36:491; Froyland 2007, Discrete Contin. Dyn. Syst. 17:671";
        return e;
    }
    if (geometry == "torus") {
        if (space.kind == "anisotropic" && space.radius > 0) {
            e = {0, "exact", "0 (compact operator)", "Slipantschuk, Bandtlow & Just 2017, Nonlinearity 30:2667, Theorem 1.1", ""};
            if (map.name != "anosov_torus" && map.name != "cat_map")
                e.status = "estimate", e.note = "compactness is proved for the SBJ family; assumed for other analytic Anosov maps";
            return e;
        }
        if (space.kind == "anisotropic") {
            const double expansion = torusExpansion(map, steps);
            e.radius = std::max(std::pow(expansion, -space.order), std::pow(1 / expansion, space.order));
            e.status = "estimate";
            e.formula = "max(Lambda_u^-t, Lambda_s^t), Lambda_u = min |DT^n|^(1/n) sampled, Lambda_s = 1/Lambda_u";
            e.reference = "Baladi & Tsujii 2007, Ann. Inst. Fourier 57:127; Gouezel & Liverani 2006, ETDS 26:189";
            return e;
        }
        e.radius = 1; e.status = space.kind == "l2" ? "exact" : "none";
        e.formula = space.kind == "l2" ? "1: L is unitary on L^2 for an area-preserving map" : "1";
        e.note = "Isotropic spaces are not adapted to a hyperbolic map: L is not quasi-compact there. Use anisotropic.";
        e.reference = "Baladi 2018, Dynamical Zeta Functions and Dynamical Determinants for Hyperbolic Maps, ch. 1";
        return e;
    }
    // One-dimensional maps.
    const double theta = contractionBound(map, steps);
    const bool expanding = theta < 1;
    const bool full = geometry == "circle" || fullBranches(map);
    if (space.kind == "bv") {
        e.radius = expanding ? theta : 1; e.status = expanding ? "bound" : "none";
        e.formula = "lim (sup 1/|(T^n)'|)^(1/n), sampled, n <= " + std::to_string(steps);
        e.reference = "Hofbauer & Keller 1982, Math. Z. 180:119; Keller 1984, Monatsh. Math. 94:313";
        if (!expanding) e.note = "not uniformly expanding: no spectral gap is guaranteed on BV; the Ulam density stays valid (Li 1976)";
        return e;
    }
    if (space.kind == "analytic") {
        e.radius = 0; e.status = expanding && full ? "exact" : "none";
        e.formula = "0 (nuclear operator)";
        e.reference = "Ruelle 1976, Invent. Math. 34:231; Bandtlow & Jenkinson 2008, Adv. Math. 218:902";
        if (!expanding) e.note = "not uniformly expanding: the analytic-space theory does not apply", e.radius = 1;
        else if (!full) e.note = "branches are not full: L f is discontinuous, the analytic-space theory does not apply", e.radius = 1;
        return e;
    }
    if (!expanding) {
        e.radius = 1; e.status = "none"; e.note = "not uniformly expanding: no Lasota-Yorke inequality";
        e.reference = "Baladi 2000, Positive Transfer Operators and Decay of Correlations, ch. 2";
        return e;
    }
    if (space.kind == "ck") {
        e.radius = std::min(1.0, pressureBound(map, space.order + 1, steps)); e.status = "bound";
        e.formula = "lim (sup_x sum_{T^n y = x} |(T^n)'(y)|^-(k+1))^(1/n), sampled";
        e.reference = "Ruelle 1989, Commun. Math. Phys. 125:239; Collet & Isola 1991, Commun. Math. Phys. 139:551";
        if (!full) e.note = "branches are not full: C^k is not invariant", e.radius = 1, e.status = "none";
        return e;
    }
    const double s = space.kind == "l2" ? 0 : space.order;   // l2, sobolev
    e.radius = std::min(1.0, std::sqrt(pressureBound(map, 1 + 2 * s, steps))); e.status = "bound";
    e.formula = "lim (sup_x sum_{T^n y = x} |(T^n)'(y)|^-(1+2s))^(1/(2n)), sampled";
    e.reference = "Baladi 2018, Dynamical Zeta Functions and Dynamical Determinants for Hyperbolic Maps, ch. 2";
    return e;
}

namespace transfer_detail {
DenseEigen denseEigen(const std::vector<cplx>& matrix, std::size_t n, std::size_t vectors) {
    Eigen::MatrixXcd a{Eigen::Index(n), Eigen::Index(n)};
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) a(Eigen::Index(i), Eigen::Index(j)) = matrix[i * n + j];
    // Balancing D^-1 A D with powers of two (Parlett & Reinsch 1969, Numer. Math. 13:293): Chebyshev and Ulam matrices
    // are far from normal, and without it the small eigenvalues lose most of their digits.
    Eigen::VectorXd scale = Eigen::VectorXd::Ones(Eigen::Index(n));
    for (bool changed = true; changed;) {
        changed = false;
        for (Eigen::Index i = 0; i < Eigen::Index(n); ++i) {
            const double column = a.col(i).cwiseAbs().sum() - std::abs(a(i, i)), row = a.row(i).cwiseAbs().sum() - std::abs(a(i, i));
            if (column == 0 || row == 0) continue;
            double f = 1;
            while (column * f < row / (2 * f) && f < 1e150) f *= 2;
            while (column * f > 2 * row / f && f > 1e-150) f /= 2;
            if ((column * f + row / f) < 0.95 * (column + row)) {
                changed = true; scale(i) *= f;
                a.col(i) *= f; a.row(i) /= f;
            }
        }
    }
    DenseEigen out;
    const bool withVectors = vectors > 0;
    Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(a, withVectors);
    if (solver.info() != Eigen::Success) throw std::runtime_error("transfer operator: eigenvalue computation failed");
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t p, std::size_t q) {
        return std::abs(solver.eigenvalues()(Eigen::Index(p))) > std::abs(solver.eigenvalues()(Eigen::Index(q)));
    });
    for (const auto i : order) out.values.push_back(solver.eigenvalues()(Eigen::Index(i)));
    if (!withVectors) return out;
    const Eigen::MatrixXcd inverse = solver.eigenvectors().partialPivLu().inverse();   // rows: left eigenvectors
    for (std::size_t k = 0; k < std::min(vectors, n); ++k) {
        const auto i = Eigen::Index(order[k]);
        std::vector<cplx> r(n), l(n);
        for (std::size_t j = 0; j < n; ++j) {
            r[j] = solver.eigenvectors()(Eigen::Index(j), i) * scale(Eigen::Index(j));          // undo the balancing
            l[j] = std::conj(inverse(i, Eigen::Index(j))) / scale(Eigen::Index(j));   // w with w^H L = lambda w^H
        }
        double nr = 0, nl = 0;
        cplx dot = 0;
        for (std::size_t j = 0; j < n; ++j) { nr += std::norm(r[j]); nl += std::norm(l[j]); dot += std::conj(l[j]) * r[j]; }
        out.conditions.push_back(std::sqrt(nr * nl) / std::abs(dot));
        out.right.push_back(std::move(r));
        out.left.push_back(std::move(l));
    }
    return out;
}

double nearest(cplx z, const std::vector<cplx>& set) {
    double best = std::numeric_limits<double>::infinity();
    for (const auto w : set) best = std::min(best, std::abs(z - w));
    return best;
}

void finishEigenpairs(TransferSpectrum& out, const DenseEigen& eig, std::size_t count) {
    for (std::size_t k = 0; k < std::min(count, eig.values.size()); ++k) {
        TransferEigenpair p;
        p.value = eig.values[k];
        if (!out.refinedValues.empty()) p.drift = nearest(p.value, out.refinedValues);
        if (!out.noisyValues.empty()) p.noiseShift = nearest(p.value, out.noisyValues);
        if (k < eig.conditions.size()) p.condition = eig.conditions[k];
        out.eigenpairs.push_back(p);
    }
}
}  // namespace transfer_detail

TransferSpectrum transferSpectrum(const TransferMap& map, const FunctionSpace& space, const TransferOptions& options) {
    using namespace transfer_detail;
    const auto geometry = resolvedGeometry(map, space);
    const auto label = functionSpaceLabel(space);
    if (options.size < 2) throw std::invalid_argument("transfer operator: size must be at least 2");
    TransferSpectrum out;
    if (space.kind == "bv") out = geometry == "interval" || geometry == "circle" ? ulamSpectrum1d(map, space, options) : ulamSpectrum2d(map, space, options);
    else if (geometry == "interval" && (space.kind == "analytic" || space.kind == "ck")) out = chebyshevSpectrum(map, space, options);
    else if ((geometry == "circle" || geometry == "torus") && space.kind != "ck") out = fourierSpectrum(map, space, options);
    else throw std::invalid_argument("transfer operator: no discretization of " + label + " on the " + geometry
                                     + " (interval: bv, analytic, ck; circle: bv, analytic, l2, sobolev; torus: bv, l2, sobolev, "
                                       "analytic, anisotropic; plane: bv)");
    out.map = map.name;
    out.space = space;
    if (out.space.geometry.empty()) out.space.geometry = geometry;
    out.essential = essentialRadius(map, out.space);
    for (auto& p : out.eigenpairs) {
        p.insideEssential = out.essential.status != "none" && std::abs(p.value) <= out.essential.radius * (1 + 1e-9);
        const bool drifted = p.drift > options.tolerance || p.noiseShift > options.tolerance;
        p.stable = !p.insideEssential && !drifted && (p.drift >= 0 || p.noiseShift >= 0);
    }
    if (!map.exactResonances.empty() && !out.eigenpairs.empty() && (map.exactGeometry.empty() || map.exactGeometry == geometry)
        && geometry != "plane" && space.kind != "bv" && space.kind != "l2" && space.kind != "sobolev") {
        // The leading exact resonances that the discretization resolves: above max(essential radius, 1e-3) and strictly
        // above the smallest reported modulus (a conjugate partner of the last one may be cut off).
        std::vector<cplx> computed;
        for (const auto& p : out.eigenpairs) computed.push_back(p.value);
        double worst = 0;
        for (const auto z : map.exactResonances)
            if (std::abs(z) > std::max(out.essential.radius, 1e-3) && std::abs(z) > std::abs(computed.back()) * (1 + 1e-6)) worst = std::max(worst, nearest(z, computed));
        out.exactError = worst;
    }
    if (out.essential.note.size()) out.notes.push_back(out.essential.note);
    return out;
}

}  // namespace dynsyslab::core
