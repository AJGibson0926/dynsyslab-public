// Band merges and crises of planar diffeomorphisms as homoclinic tangencies (core/HomoclinicTangency.hpp).
#include <dynsyslab/core/HomoclinicTangency.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace dynsyslab::core {
namespace {

constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr double kDelta = 4.669201609102990672;      // Briggs 1991, Math. Comp. 57:435
constexpr double kLambda = -0.12365271255;           // second eigenvalue of DR off the coordinate changes
constexpr double kRho = 0.8769427859017;             // band-merge ratio of unimodal maps with a quadratic maximum
constexpr double kIrrelevantRatio = 2.951007;        // B' / B

struct Saddle {
    std::array<double, 2> x{}, right{}, left{};      // Q and the eigenvectors of the unstable multiplier, left . right = 1
    double unstable{}, stable{};
};

class Tangency {
public:
    Tangency(const PlanarFamily& family, const HomoclinicTangencyOptions& options) : family_(family), o_(options) {}

    // Newton's method for F_a^q(x) = x from `guess`, then the eigenvectors of DF_a^q.
    [[nodiscard]] std::array<double, 2> orbit(double a, std::array<double, 2> x, std::array<double, 4>* monodromy,
                                              double* determinant = nullptr) const {
        for (int it = 0; it < 40; ++it) {
            std::array<double, 2> y = x;
            std::array<double, 4> m{1, 0, 0, 1};
            double product = 1;              // det DF^q step by step: m[0] m[3] - m[1] m[2] loses it to cancellation
            for (std::size_t k = 0; k < o_.period; ++k) {
                std::array<double, 4> d{};
                family_(a, y.data(), d.data());
                product *= d[0] * d[3] - d[1] * d[2];
                m = {d[0] * m[0] + d[1] * m[2], d[0] * m[1] + d[1] * m[3], d[2] * m[0] + d[3] * m[2], d[2] * m[1] + d[3] * m[3]};
            }
            const auto r = offset(y, x);
            const double p = m[0] - 1, s = m[3] - 1, scale = p * s - m[1] * m[2];
            const double dx = (r[0] * s - m[1] * r[1]) / scale, dy = (p * r[1] - m[2] * r[0]) / scale;
            if (!std::isfinite(dx) || !std::isfinite(dy)) break;
            if (monodromy) *monodromy = m;
            if (determinant) *determinant = product;
            x[0] -= dx; x[1] -= dy;
            if (std::abs(dx) + std::abs(dy) < 1e-12 * (1 + std::abs(x[0]) + std::abs(x[1]))) return x;
        }
        throw std::runtime_error("homoclinic tangency: Newton's method lost the periodic orbit at parameter " + std::to_string(a));
    }

    [[nodiscard]] Saddle saddle(double a, const std::array<double, 2>& guess) const {
        std::array<double, 4> m{};
        double det = 0;
        Saddle q;
        q.x = orbit(a, guess, &m, &det);
        const double half = (m[0] + m[3]) / 2, disc = half * half - det;
        if (!(disc > 0)) throw std::runtime_error("homoclinic tangency: the orbit has complex multipliers");
        q.unstable = half + (half > 0 ? 1 : -1) * std::sqrt(disc);
        q.stable = det / q.unstable;
        if (!(std::abs(q.unstable) > 1 && std::abs(q.stable) < 1))
            throw std::runtime_error("homoclinic tangency: the orbit is not a saddle (multipliers " + std::to_string(q.unstable) +
                                     ", " + std::to_string(q.stable) + ")");
        const double u = q.unstable;       // the larger of the two proportional forms of each eigenvector
        q.right = std::abs(m[1]) + std::abs(u - m[0]) > std::abs(m[2]) + std::abs(u - m[3]) ? std::array{m[1], u - m[0]}
                                                                                            : std::array{u - m[3], m[2]};
        q.left = std::abs(m[2]) + std::abs(u - m[0]) > std::abs(m[1]) + std::abs(u - m[3]) ? std::array{m[2], u - m[0]}
                                                                                           : std::array{u - m[3], m[1]};
        const double norm = std::hypot(q.right[0], q.right[1]);
        for (auto& v : q.right) v /= norm;
        if (q.right[std::abs(q.right[1]) > std::abs(q.right[0]) ? 1 : 0] < 0) for (auto& v : q.right) v = -v;
        const double scale = q.left[0] * q.right[0] + q.left[1] * q.right[1];
        for (auto& v : q.left) v /= scale;
        return q;
    }

    struct Point { double s{}; std::array<double, 2> x{}, t{}; double u{}, du{}; };

    [[nodiscard]] Point seed(const Saddle& q, double s) const {
        return {s, {q.x[0] + s * q.right[0], q.x[1] + s * q.right[1]}, q.right, s, 1};
    }
    void advance(double a, const Saddle& q, Point& p, std::size_t images) const {
        for (std::size_t i = 0; i < images * o_.period; ++i) {
            std::array<double, 4> d{};
            family_(a, p.x.data(), d.data());
            p.t = {d[0] * p.t[0] + d[1] * p.t[1], d[2] * p.t[0] + d[3] * p.t[1]};
        }
        const auto r = offset(p.x, q.x);
        p.u = q.left[0] * r[0] + q.left[1] * r[1];
        p.du = q.left[0] * p.t[0] + q.left[1] * p.t[1];
    }
    [[nodiscard]] Point at(double a, const Saddle& q, double s, std::size_t n) const {
        Point p = seed(q, s);
        advance(a, q, p, n);
        return p;
    }

    struct Fold { double low{}, high{}; std::size_t images{}; };

    // The first image in which some fold lands within 3% (of the largest fold height) of W^s(Q).
    [[nodiscard]] Fold firstFold(double a, const Saddle& q) const {
        std::vector<Point> points;
        for (std::size_t i = 0; i <= o_.samples; ++i)
            points.push_back(seed(q, o_.segment * std::pow(q.unstable * q.unstable, double(i) / double(o_.samples))));
        for (std::size_t n = 1; n <= o_.maxImages; ++n) {
            double largest = 0, nearest = 1e300;
            Fold fold;
            for (auto& p : points) advance(a, q, p, 1);
            for (std::size_t i = 1; i < points.size(); ++i) {
                const auto &l = points[i - 1], &r = points[i];
                if (!std::isfinite(r.u)) throw std::runtime_error("homoclinic tangency: the unstable manifold escapes");
                if (!(l.du * r.du < 0)) continue;
                const double u = std::abs(std::abs(l.du) < std::abs(r.du) ? l.u : r.u);
                largest = std::max(largest, u);
                if (u < nearest) { nearest = u; fold = {l.s, r.s, n}; }
            }
            if (n > 1 && largest > 0 && nearest < 0.03 * largest) return fold;
        }
        throw std::runtime_error("homoclinic tangency: no fold of the unstable manifold comes near the stable manifold");
    }

    // The fold of image n near `fold`; the bracket is updated. Empty when there is none.
    [[nodiscard]] std::optional<Point> refine(double a, const Saddle& q, Fold& fold, std::size_t n) const {
        Point l = at(a, q, fold.low, n), r = at(a, q, fold.high, n);
        if (!(l.du * r.du < 0)) {          // the fold moves slightly with n and a: rescan around the old bracket
            const double centre = (fold.low + fold.high) / 2;
            double best = 1e300;
            Point previous = at(a, q, centre * 0.7, n);
            for (int i = 1; i <= 300; ++i) {
                const Point next = at(a, q, centre * (0.7 + 0.002 * i), n);
                const double away = std::abs((previous.s + next.s) / 2 - centre);
                if (previous.du * next.du < 0 && away < best) { best = away; l = previous; r = next; }
                previous = next;
            }
            if (best > 1e299) return std::nullopt;
        }
        fold.low = l.s; fold.high = r.s;
        Point m = l;
        double dl = l.du, dr = r.du;
        for (int it = 0, side = 0; it < 100; ++it) {   // Illinois method on du/ds
            m = at(a, q, (l.s * dr - r.s * dl) / (dr - dl), n);
            if (m.du == 0 || std::abs(r.s - l.s) < 1e-15 * r.s || std::abs(m.du) < 1e-12 * (std::abs(l.du) + std::abs(r.du))) break;
            if (m.du * r.du > 0) { r = m; dr = m.du; if (side == 1) dl /= 2; side = 1; }
            else { l = m; dl = m.du; if (side == -1) dr /= 2; side = -1; }
        }
        return m;
    }

private:
    [[nodiscard]] std::array<double, 2> offset(const std::array<double, 2>& y, const std::array<double, 2>& x) const {
        std::array<double, 2> d{y[0] - x[0], y[1] - x[1]};
        for (const auto i : o_.angles) d[i] = std::remainder(d[i], kTwoPi);
        return d;
    }
    const PlanarFamily& family_;
    const HomoclinicTangencyOptions& o_;
};

void validate(const HomoclinicTangencyOptions& o) {
    if (o.period == 0 || o.period > 4096) throw std::invalid_argument("homoclinic tangency: period must be in 1..4096");
    if (o.saddleGuess.size() != 2) throw std::invalid_argument("homoclinic tangency: the saddle guess needs two components");
    if (!std::isfinite(o.start) || !std::isfinite(o.second) || o.start == o.second)
        throw std::invalid_argument("homoclinic tangency: two distinct starting parameters are needed");
    if (!(o.segment > 0) || o.samples < 20 || o.samples > 100000 || o.maxImages < 2 || o.maxImages > 200)
        throw std::invalid_argument("homoclinic tangency: segment > 0, 20..100000 samples and 2..200 images are needed");
    if (o.continuationSteps == 0 || o.continuationSteps > 100000)
        throw std::invalid_argument("homoclinic tangency: continuation steps must be in 1..100000");
    for (const auto i : o.angles) if (i > 1) throw std::invalid_argument("homoclinic tangency: angle components are 0 or 1");
}

}  // namespace

HomoclinicTangency homoclinicTangency(const PlanarFamily& family, const HomoclinicTangencyOptions& options) {
    validate(options);
    const Tangency t(family, options);
    std::array<double, 2> x{options.saddleGuess[0], options.saddleGuess[1]}, before = x;
    for (std::size_t i = 0; i <= options.continuationSteps; ++i) {   // linear extrapolation in the parameter
        const double a = options.saddleParameter + (options.start - options.saddleParameter) * double(i) / double(options.continuationSteps);
        const std::array<double, 2> guess = i < 2 ? x : std::array{2 * x[0] - before[0], 2 * x[1] - before[1]};
        before = std::exchange(x, t.orbit(a, guess, nullptr));
    }
    auto fold = t.firstFold(options.start, t.saddle(options.start, x));
    const std::size_t first = fold.images;

    HomoclinicTangency out;
    double a0 = options.start, a1 = options.second;
    for (std::size_t extra = 1; extra <= 3; ++extra) {
        const std::size_t n = first + extra;
        Saddle q;
        double s = 0;
        auto height = [&](double a) {
            q = t.saddle(a, x);
            const auto point = t.refine(a, q, fold, n);
            if (!point) throw std::runtime_error("homoclinic tangency: the fold was lost at parameter " + std::to_string(a));
            s = point->s;
            return point->u / std::pow(q.unstable, double(extra));
        };
        double h0 = height(a0), h1 = height(a1);
        for (int it = 0; it < 20 && h1 != h0 && h1 != 0; ++it) {
            const double a2 = a1 - h1 * (a1 - a0) / (h1 - h0);
            if (!std::isfinite(a2)) break;
            a0 = a1; h0 = h1; a1 = a2; h1 = height(a1);
            if (std::abs(a1 - a0) <= options.tolerance * std::abs(a1)) break;
        }
        if (!(std::abs(a1 - a0) <= 1e3 * options.tolerance * std::abs(a1)) && h1 != 0)
            throw std::runtime_error("homoclinic tangency: the secant method did not converge");
        out.refinement = extra == 1 ? 0 : a1 - out.parameter;
        out.parameter = a1;
        out.saddle = {q.x[0], q.x[1]};
        out.unstable = q.unstable; out.stable = q.stable;
        out.fold = s; out.images = n; out.residual = std::abs(h1);
        x = q.x;
        a0 = a1 + (options.second - options.start) * 1e-3;
    }
    const double ratio = std::log(std::abs(out.unstable)) / -std::log(std::abs(out.stable));
    out.homoclinicExponent = 1 / (2 * (1 - ratio));
    out.heteroclinicExponent = 0.5 + ratio;
    return out;
}

MergePrediction predictMerges(const std::vector<double>& flips, std::size_t count) {
    const std::size_t n = flips.size();
    if (n < 4) throw std::invalid_argument("merge prediction needs at least four flips");
    if (count > 64) throw std::invalid_argument("merge prediction: at most 64 merges");
    // a_k = a_inf - C d^-k - (C A) d^-2k - (C B) (lambda / d)^k, scaled so that the last flip has unit terms.
    std::array<std::array<double, 5>, 4> m{};
    const double e1 = 1 / kDelta, e2 = e1 * e1, e3 = kLambda / kDelta;
    for (std::size_t r = 0; r < 4; ++r) {
        const double k = -double(3 - r);
        m[r] = {1, -std::pow(e1, k), -std::pow(e2, k), -std::pow(e3, int(k)), flips[n - 4 + r] - flips[n - 1]};
    }
    for (std::size_t c = 0; c < 4; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < 4; ++r) if (std::abs(m[r][c]) > std::abs(m[p][c])) p = r;
        std::swap(m[p], m[c]);
        for (std::size_t r = 0; r < 4; ++r) {
            if (r == c) continue;
            const double f = m[r][c] / m[c][c];
            for (std::size_t j = c; j < 5; ++j) m[r][j] -= f * m[c][j];
        }
    }
    std::array<double, 4> z{};
    for (std::size_t i = 0; i < 4; ++i) z[i] = m[i][4] / m[i][i];
    MergePrediction out;
    out.accumulation = flips[n - 1] + z[0];
    const double last = double(n);
    out.scale = z[1] * std::pow(kDelta, last);
    if (!(std::isfinite(out.scale) && out.scale != 0)) throw std::invalid_argument("merge prediction: the flips do not converge");
    out.curvature = z[2] / z[1] * std::pow(kDelta, last);
    out.irrelevant = z[3] / z[1] / std::pow(kLambda, int(n));
    const double r = -kRho / kDelta;
    for (std::size_t k = 1; k <= count; ++k) {
        const double d = std::pow(kDelta, -double(k));
        out.merges.push_back(out.accumulation -
            r * out.scale * d * (1 + r * out.curvature * d + kIrrelevantRatio * out.irrelevant * std::pow(kLambda, int(k))));
    }
    return out;
}

}  // namespace dynsyslab::core
