#include <dynsyslab/core/OrbitBranches.hpp>
#include <dynsyslab/core/TaylorPeriodMap.hpp>
#include <dynsyslab/core/TorusSections.hpp>

#include "SmallLinearAlgebra.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using namespace small_algebra;

struct Node {                 // a point of the curve
    Vector z, tangent;        // (x, s) with the parameter m = m0 + window s
    double flip{}, fork{};    // det(DP^p + I), det(DP^p - I)
    double largest{};         // spectral radius of DP^p
    std::optional<double> rate;   // of `fork` along the curve, over the step that led here
};

struct Exhausted {};          // the budget of period maps is spent

class Follower {
public:
    Follower(const DrivenFamily& family, const StroboscopicSettings& settings, double parameter, const OrbitBranchOptions& options)
        : family_(family), settings_(settings), quick_(settings), m0_(parameter), o_(options) {
        quick_.integrator = "taylor";
        quick_.stepsPerPeriod = 48;
        const auto [system, driver] = family_(m0_);
        const auto [other, moved] = family_(m0_ + 0.5 * o_.window);
        // The Taylor map is built once for a system and frequency: worth it only when the amplitude alone changes.
        bool amplitude = moved.frequencyHz == driver.frequencyHz && moved.phaseRadians == driver.phaseRadians
            && other->configuration().parameters == system->configuration().parameters;
        if (amplitude) try { (void)stroboscopicMap(*system, driver, quick_, system->initialState()); } catch (const std::exception&) { amplitude = false; }
        amplitude_ = amplitude;
        if (!amplitude) { quick_ = settings_; quick_.stepsPerPeriod = std::min<std::size_t>(settings_.stepsPerPeriod, 128); }
    }

    OrbitBranches run(const ForcedOrbit& orbit) {
        try {
            for (const double direction : {-1.0, 1.0}) follow(start(orbit.points.front(), 0, orbit.period), orbit.period, direction, true);
        } catch (const Exhausted&) {}
        std::sort(result_.bifurcations.begin(), result_.bifurcations.end(), [](const auto& a, const auto& b) { return a.parameter < b.parameter; });
        auto& partners = result_.partners;   // the start itself is no partner
        partners.erase(std::remove_if(partners.begin(), partners.end(), [&](const auto& p) {
            return sameForcedOrbit(p, orbit, settings_, o_.wrap, o_.tolerance); }), partners.end());
        return std::move(result_);
    }

    std::vector<OrbitCurvePoint> curve(const Vector& x, double at, std::size_t p) {
        const auto from = atParameter(x, (at - m0_) / o_.window, p);
        if (!from) return {};
        auto points = trace(*from, p, -1);
        std::reverse(points.begin(), points.end());
        const auto rest = trace(*from, p, 1);
        points.insert(points.end(), rest.begin() + (rest.empty() ? 0 : 1), rest.end());
        return points;
    }
    std::vector<Vector> near(const Vector& x, double to, std::size_t p) {
        const auto node = atParameter(x, (to - m0_) / o_.window, p);
        return node ? orbitAt(node->z, p).points : std::vector<Vector>{};
    }

private:
    double parameter(double s) const { return m0_ + o_.window * s; }

    // P^p(x) - x at s, angles modulo a turn; DP^p when asked.
    Vector residual(const Vector& x, double s, std::size_t p, Vector* monodromy) {
        if ((spent_ += p) > o_.maxPeriods) throw Exhausted{};
        const auto [system, driver] = family_(parameter(s));
        const std::size_t n = x.size();
        Vector y = x, product;
        for (std::size_t k = 0; k < p; ++k) {
            Vector block;
            y = stroboscopicMap(*system, driver, quick_, y, monodromy ? &block : nullptr);
            if (!monodromy) continue;
            if (product.empty()) { product = std::move(block); continue; }
            Vector next(n * n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    for (std::size_t l = 0; l < n; ++l) next[i * n + j] += block[i * n + l] * product[l * n + j];
            product = std::move(next);
        }
        for (std::size_t i = 0; i < n; ++i) y[i] -= x[i];
        for (const auto i : settings_.angles) if (i < n) y[i] -= o_.wrap * std::round(y[i] / o_.wrap);
        if (monodromy) *monodromy = std::move(product);
        return y;
    }

    // F at z, and with `jacobian` the n x (n + 1) matrix [DP^p - I, dF/ds] and the node's test values.
    Vector evaluate(const Vector& z, std::size_t p, Vector& jacobian, Node* node) {
        const std::size_t n = z.size() - 1;
        const Vector x(z.begin(), z.end() - 1);
        Vector d, f, slope(n);
        constexpr double h = 1e-5;
        if (amplitude_) {   // the amplitude's column comes from the same integration
            if ((spent_ += p) > o_.maxPeriods) throw Exhausted{};
            const auto [system, driver] = family_(parameter(z[n]));
            const auto& map = cachedTaylorPeriodMap(*system, driver, {quick_.taylorOrder, quick_.stepsPerPeriod, {}});
            f = map.flowInAmplitude(x, p, d, slope);
            const double rate = (family_(parameter(z[n] + 1e-3)).second.amplitude - family_(parameter(z[n] - 1e-3)).second.amplitude) / 2e-3;
            for (std::size_t i = 0; i < n; ++i) { f[i] -= x[i]; slope[i] *= rate; }
            for (const auto i : settings_.angles) if (i < n) f[i] -= o_.wrap * std::round(f[i] / o_.wrap);
        } else {
            f = residual(x, z[n], p, &d);
            const auto up = residual(x, z[n] + h, p, nullptr), down = residual(x, z[n] - h, p, nullptr);
            for (std::size_t i = 0; i < n; ++i) slope[i] = (up[i] - down[i]) / (2 * h);
        }
        jacobian.assign(n * (n + 1), 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) jacobian[i * (n + 1) + j] = d[i * n + j] - (i == j);
            jacobian[i * (n + 1) + n] = slope[i];
        }
        if (node) {
            auto plus = d, minus = d;
            for (std::size_t i = 0; i < n; ++i) { plus[i * n + i] += 1; minus[i * n + i] -= 1; }
            node->flip = eliminate(std::move(plus), n, nullptr);
            node->fork = eliminate(std::move(minus), n, nullptr);
            node->largest = 0;
            for (const auto& m : productMultipliers({d}, n)) node->largest = std::max(node->largest, std::abs(m));
        }
        return f;
    }

    // Newton's method from z on the curve cut by the plane normal . (z - z0) = 0; nothing when it does not settle.
    std::optional<Node> correct(const Vector& z0, const Vector& normal, std::size_t p) {
        const std::size_t n = z0.size() - 1, w = n + 1;
        Node node;
        node.z = z0;
        double before = std::numeric_limits<double>::infinity();
        for (int iteration = 0; iteration < 12; ++iteration) {
            Vector jacobian;
            const auto f = evaluate(node.z, p, jacobian, &node);
            const double size = std::sqrt(dot(f, f));
            if (!std::isfinite(size) || size > 4 * before + 1e-3) return {};
            if (size <= o_.tolerance) {
                node.tangent = nullVector(std::move(jacobian), n);
                return node;
            }
            before = size;
            Vector rhs(w);
            for (std::size_t i = 0; i < n; ++i) rhs[i] = -f[i];
            for (std::size_t i = 0; i < w; ++i) rhs[n] -= normal[i] * (node.z[i] - z0[i]);
            jacobian.insert(jacobian.end(), normal.begin(), normal.end());
            try { eliminate(std::move(jacobian), w, &rhs); } catch (const std::runtime_error&) { return {}; }
            for (std::size_t i = 0; i < w; ++i) node.z[i] += rhs[i];
        }
        return {};
    }
    std::optional<Node> atParameter(Vector x, double s, std::size_t p) {
        Vector normal(x.size() + 1, 0.0);
        normal.back() = 1;
        x.push_back(s);
        return correct(x, normal, p);
    }

    Node start(const Vector& x, double s, std::size_t p) {   // at a bifurcation the parameter is no coordinate: keep the point
        if (auto node = atParameter(x, s, p)) return *node;
        Node node;
        node.z = x;
        node.z.push_back(s);
        Vector jacobian;
        (void)evaluate(node.z, p, jacobian, &node);
        node.tangent = nullVector(std::move(jacobian), x.size());
        return node;
    }

    ForcedOrbit orbitAt(const Vector& z, std::size_t p) {
        const auto [system, driver] = family_(parameter(z.back()));
        ForcedOrbit orbit;
        orbit.period = p;
        std::vector<Vector> blocks;
        Vector x(z.begin(), z.end() - 1);
        for (std::size_t k = 0; k < p; ++k) {
            for (const auto i : settings_.angles) if (i < x.size()) x[i] -= o_.wrap * std::round(x[i] / o_.wrap);
            orbit.points.push_back(x);
            blocks.emplace_back();
            x = stroboscopicMap(*system, driver, quick_, x, &blocks.back());
        }
        const std::size_t n = x.size();
        orbit.monodromy = blocks.front();
        for (std::size_t k = 1; k < p; ++k) {
            Vector next(n * n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    for (std::size_t l = 0; l < n; ++l) next[i * n + j] += blocks[k][i * n + l] * orbit.monodromy[l * n + j];
            orbit.monodromy = std::move(next);
        }
        orbit.multipliers = productMultipliers(blocks, n);
        return orbit;
    }

    bool record(const char* kind, const Vector& z, std::size_t p) {   // false when it is known already
        const double m = parameter(z.back());
        auto orbit = orbitAt(z, p);
        for (const auto& known : result_.bifurcations)
            if (known.kind == kind && known.orbit.period == p && std::abs(known.parameter - m) < 1e-5 * o_.window
                && sameForcedOrbit(known.orbit, orbit, settings_, o_.wrap, 1e-7)) return false;
        result_.bifurcations.push_back({kind, m, std::move(orbit)});
        return true;
    }
    void partner(const Vector& z, std::size_t p) {
        auto orbit = orbitAt(z, p);
        for (const auto& known : result_.partners) if (sameForcedOrbit(known, orbit, settings_, o_.wrap, o_.tolerance)) return;
        result_.partners.push_back(std::move(orbit));
    }

    // The zero of `test` between two nodes of the curve, by the Illinois rule on the distance along a's tangent.
    std::optional<Node> locate(const Node& a, const Node& b, std::size_t p, const std::function<double(const Node&)>& test) {
        Vector chord(a.z.size());
        for (std::size_t i = 0; i < chord.size(); ++i) chord[i] = b.z[i] - a.z[i];
        const double length = std::sqrt(dot(chord, chord));
        for (auto& c : chord) c /= length;
        double low = 0, high = length, fl = test(a), fh = test(b), last = 1;
        const double scale = std::max(std::abs(fl), std::abs(fh));
        std::optional<Node> best;
        for (int k = 0; k < 40 && high - low > 1e-11; ++k) {
            double at = (low * fh - high * fl) / (fh - fl);
            if (!(at > low && at < high)) at = (low + high) / 2;
            auto z = a.z;
            for (std::size_t i = 0; i < z.size(); ++i) z[i] += at * chord[i];
            auto node = correct(z, chord, p);
            if (!node) return beside(a, b, p, test);
            if (dot(node->tangent, a.tangent) < 0) for (auto& c : node->tangent) c = -c;
            const double f = test(*node);
            last = std::abs(f);
            best = std::move(node);
            if (std::abs(f) < 1e-9) break;
            if (f * fh < 0) { low = high; fl = fh; } else fl /= 2;
            high = at; fh = f;
            if (low > high) { std::swap(low, high); std::swap(fl, fh); }
        }
        if (last > 1e-3 * scale) return beside(a, b, p, test);
        return best;
    }

    // The zero of `test` between two nodes where a pitchfork may lie. The equations are singular at a pitchfork, where two curves cross, and Newton's
    // method stalls near it: it is solved at four places to the sides, and the point between them interpolated.
    std::optional<Node> beside(const Node& a, const Node& b, std::size_t p, const std::function<double(const Node&)>& test) {
        const std::size_t w = a.z.size();
        Vector chord(w);
        for (std::size_t i = 0; i < w; ++i) chord[i] = b.z[i] - a.z[i];
        const double length = std::sqrt(dot(chord, chord));
        for (auto& c : chord) c /= length;
        const auto sample = [&](double at) -> std::optional<Sample> {
            auto z = a.z;
            for (std::size_t i = 0; i < w; ++i) z[i] += at * chord[i];
            auto node = correct(z, chord, p);
            if (!node) return {};
            if (dot(node->tangent, a.tangent) < 0) for (auto& c : node->tangent) c = -c;
            const double value = test(*node);
            return Sample{at, value, std::move(*node)};
        };
        std::vector<Sample> s{{0, test(a), a}, {length, test(b), b}};
        bool refined = false;
        for (double reach = 0.15 * length; reach > 0.02 * length; reach /= 4) {
            // The zero by interpolation: `at` and the point as polynomials in the test value.
            const double at = zeroOf(s).first;
            if (!(at > 0 && at < length)) break;
            std::vector<Sample> near;
            for (const double side : {-1.5, -0.5, 0.5, 1.5})
                if (const double t = at + side * reach; t > 0 && t < length) if (auto q = sample(t)) near.push_back(std::move(*q));
            const auto up = std::count_if(near.begin(), near.end(), [](const auto& q) { return q.value > 0; });
            if (near.size() < 3 || !up || up == std::ptrdiff_t(near.size())) break;
            s = std::move(near);
            refined = true;
        }
        const double scale = std::max(std::abs(test(a)), std::abs(test(b)));      // so close to a zero every value is small
        if (!refined || std::any_of(s.begin(), s.end(), [&](const auto& q) { return std::abs(q.value) > 0.3 * scale; })) return {};
        const auto [at, z] = zeroOf(s);
        const auto& nearest = *std::min_element(s.begin(), s.end(), [](const auto& x, const auto& y) { return std::abs(x.value) < std::abs(y.value); });
        Node node = nearest.node;
        node.z = z;
        if (std::abs(node.largest - 1) < 0.2) node.largest = 1;
        return node;
    }
    struct Sample { double at, value; Node node; };
    static std::pair<double, Vector> zeroOf(const std::vector<Sample>& s) {   // Lagrange's formula at test value 0
        double at = 0;
        Vector z(s.front().node.z.size(), 0.0);
        for (std::size_t i = 0; i < s.size(); ++i) {
            double weight = 1;
            for (std::size_t j = 0; j < s.size(); ++j)
                if (j != i) weight *= s[j].value / (s[j].value - s[i].value);
            at += weight * s[i].at;
            for (std::size_t c = 0; c < z.size(); ++c) z[c] += weight * s[i].node.z[c];
        }
        return {at, z};
    }

    // The orbit of period q that passes through a turn of the curve at z, `out` being the side the curve does not reach: found
    // on that side, then on the other by reflection. Nothing at a fold, where no orbit lies beyond the turn.
    struct Passing { Node beyond, before; };
    std::optional<Passing> through(const Vector& z, std::size_t q, double out) {
        const Vector x(z.begin(), z.end() - 1);
        for (const double delta : {2e-3, 1e-2, 4e-2}) {   // too near the point its equation is almost singular
            const auto beyond = atParameter(x, z.back() + out * delta, q);
            if (!beyond) continue;
            Vector mirrored = x;
            double shift = 0;
            for (std::size_t i = 0; i < x.size(); ++i) {
                const double d = beyond->z[i] - x[i];
                shift = std::max(shift, std::abs(d));
                mirrored[i] -= d;
            }
            if (shift > 0.05) continue;      // another orbit, elsewhere
            if (const auto before = atParameter(mirrored, z.back() - out * delta, q)) return Passing{*beyond, *before};
        }
        return {};
    }

    OrbitCurvePoint point(const Node& node, bool turn) const {
        return {parameter(node.z.back()), Vector(node.z.begin(), node.z.end() - 1), node.largest, turn};
    }
    // Whether `next` continues the curve: hardly turned, and near where the tangent led. Beside a pitchfork a long step would end on
    // another curve (the step control of Allgower & Georg 1990, Numerical Continuation Methods, ch. 6).
    static bool along(const Node& node, const Vector& guess, const Node& next, double h) {
        double off = 0;
        for (std::size_t i = 0; i < guess.size(); ++i) off += (next.z[i] - guess[i]) * (next.z[i] - guess[i]);
        if (dot(next.tangent, node.tangent) < 0.95 || std::sqrt(off) > 0.2 * h + 1e-9) return false;
        if (!node.rate || node.largest > 2) return true;     // near stability the curves lie close: their multipliers tell them apart
        const double change = *node.rate * h;
        return std::abs(next.fork - node.fork - change) <= 0.1 + 0.3 * std::abs(change);
    }
    // The curve from `node` in the sense of `direction`, to the window's ends or until the step or the budget is used up.
    std::vector<OrbitCurvePoint> trace(Node node, std::size_t p, double direction) {
        std::vector<OrbitCurvePoint> points{point(node, false)};
        const std::size_t n = node.z.size() - 1;
        if (node.tangent[n] * direction < 0) for (auto& c : node.tangent) c = -c;
        double h = o_.firstStep;
        try {
            for (int step = 0; step < 4000; ++step) {
                auto guess = node.z;
                for (std::size_t i = 0; i <= n; ++i) guess[i] += h * node.tangent[i];
                auto next = correct(guess, node.tangent, p);
                if (next && dot(next->tangent, node.tangent) < 0) for (auto& c : next->tangent) c = -c;
                if (!next || !along(node, guess, *next, h)) {
                    if ((h /= 2) < o_.smallestStep) break;
                    continue;
                }
                std::vector<std::pair<Node, bool>> between;
                bool missed = false;
                const auto keep = [&](const std::optional<Node>& at, bool turn) { if (at) between.push_back({*at, turn}); else missed = true; };
                if (node.tangent[n] * next->tangent[n] < 0)
                    keep(locate(node, *next, p, [n](const Node& q) { return q.tangent[n]; }), true);
                if (node.tangent[n] * next->tangent[n] > 0 && node.fork * next->fork < 0)     // a symmetric cycle ends in a pitchfork
                    keep(beside(node, *next, p, [](const Node& q) { return q.fork; }), false);
                if (node.flip * next->flip < 0)
                    keep(locate(node, *next, p, [](const Node& q) { return q.flip; }), false);
                if (missed && h / 2 >= o_.smallestStep) { h /= 2; continue; }
                if (between.size() == 2) {
                    const auto distance = [&](const Node& q) { double sum = 0; for (std::size_t i = 0; i <= n; ++i) sum += (q.z[i] - node.z[i]) * node.tangent[i]; return sum; };
                    if (distance(between[0].first) > distance(between[1].first)) std::swap(between[0], between[1]);
                    auto middle = between[0].first.z;
                    for (std::size_t i = 0; i <= n; ++i) middle[i] = (middle[i] + between[1].first.z[i]) / 2;
                    if (const auto at = correct(middle, node.tangent, p)) between.insert(between.begin() + 1, {*at, false});
                }
                for (const auto& [at, turn] : between) if (std::abs(at.z[n]) <= 1) points.push_back(point(at, turn));
                if (std::abs(next->z[n]) > 1) {      // the orbit at the window's end
                    const double edge = next->z[n] > 0 ? 1 : -1, t = (edge - node.z[n]) / (next->z[n] - node.z[n]);
                    Vector x(n);
                    for (std::size_t i = 0; i < n; ++i) x[i] = node.z[i] + t * (next->z[i] - node.z[i]);
                    if (const auto at = atParameter(x, edge, p)) points.push_back(point(*at, false));
                    break;
                }
                points.push_back(point(*next, false));
                next->rate = (next->fork - node.fork) / h;
                node = std::move(*next);
                h = std::min(o_.largestStep, 1.5 * h);
            }
        } catch (const Exhausted&) {}
        return points;
    }

    // Straight to the start's parameter.
    void back(const Node& from, std::size_t p) {
        if (from.z.back() == 0) return partner(from.z, p);
        follow(from, p, from.z.back() > 0 ? -1 : 1, false);
    }

    // Along the curve from `node`, first towards larger (+1) or smaller (-1) parameters, to the window's end or back at the
    // start's parameter. `events`: list the bifurcations; else only the orbit at the start's parameter is wanted.
    void follow(Node node, std::size_t p, double direction, bool events) {
        const std::size_t n = node.z.size() - 1;
        if (node.tangent[n] * direction < 0) for (auto& c : node.tangent) c = -c;
        const double first = node.z[n];
        double h = o_.firstStep;
        bool left = std::abs(first) > 1e-9, stable = node.largest < 1 + 1e-6;
        for (int step = 0; step < 400; ++step) {
            auto guess = node.z;
            for (std::size_t i = 0; i <= n; ++i) guess[i] += h * node.tangent[i];
            auto next = correct(guess, node.tangent, p);
            if (next && dot(next->tangent, node.tangent) < 0) for (auto& c : next->tangent) c = -c;
            if (!next || !along(node, guess, *next, h)) {
                if ((h /= 2) < o_.smallestStep) return;
                continue;
            }
            const double s0 = node.z[n], s1 = next->z[n];
            if (events) {
                if (node.flip * next->flip < 0)
                    if (const auto at = locate(node, *next, p, [](const Node& q) { return q.flip; }); at && record("flip", at->z, p) && stable)
                        born(at->z, 2 * p, s1 > s0 ? 1 : -1);
                const bool turned = node.tangent[n] * next->tangent[n] < 0;
                if (turned) {
                    if (const auto at = locate(node, *next, p, [n](const Node& q) { return q.tangent[n]; })) turn(at->z, p, node.tangent[n] > 0 ? 1 : -1);
                    stable = next->largest < 1 + 1e-6;
                } else if (node.fork * next->fork < 0) {
                    if (const auto at = beside(node, *next, p, [](const Node& q) { return q.fork; }); at && record("pitchfork", at->z, p) && stable)
                        born(at->z, p, s1 > s0 ? 1 : -1);
                }
                stable = stable && next->largest < 1 + 1e-6;
            }
            if (left && s0 * s1 <= 0 && s0 != s1) {          // at the start's parameter again
                Vector x(next->z.begin(), next->z.end() - 1);
                for (std::size_t i = 0; i < n; ++i) x[i] = node.z[i] + (next->z[i] - node.z[i]) * s0 / (s0 - s1);
                if (const auto at = atParameter(x, 0, p)) partner(at->z, p);
                return;
            }
            left = left || std::abs(s1) > 1e-9;
            if (std::abs(s1) > 1) return;
            next->rate = (next->fork - node.fork) / h;
            node = std::move(*next);
            h = std::min(o_.largestStep, 1.5 * h);
        }
    }

    // The curve turns at z: a fold, or the orbit through z that this one was born from.
    void turn(const Vector& z, std::size_t p, double out) {
        if (p % 2 == 0) {
            const auto half = orbitAt(z, p);
            double gap = 0;
            for (std::size_t i = 0; i + 1 < z.size(); ++i) {
                const bool angle = std::find(settings_.angles.begin(), settings_.angles.end(), i) != settings_.angles.end();
                const double d = half.points[p / 2][i] - half.points[0][i];
                gap = std::max(gap, std::abs(angle ? std::remainder(d, o_.wrap) : d));
            }
            if (gap < 1e-2)
                if (const auto parent = through(z, p / 2, out)) {
                    const auto at = locate(parent->beyond, parent->before, p / 2, [](const Node& q) { return q.flip; });
                    record("flip", at ? at->z : z, p / 2);
                    return back(parent->before, p / 2);
                }
        }
        if (const auto parent = through(z, p, out)) {   // its own critical point is where the two meet
            const auto at = locate(parent->beyond, parent->before, p, [](const Node& q) { return q.fork; });
            record("pitchfork", at ? at->z : z, p);
            return back(parent->before, p);
        }
        record("fold", z, p);
    }

    // The attracting orbit born at z where a stable one lost its stability, on the side `out`; it is followed to the window's end.
    void born(const Vector& z, std::size_t p, double out) {
        if (p > o_.maxPeriod) return;
        const double s = z.back() + out * 2e-3;
        const auto [system, driver] = family_(parameter(s));
        Vector x(z.begin(), z.end() - 1);
        const auto orbit = orbitAt(z, p);
        const std::size_t n = x.size();
        const auto direction = critical(orbit.monodromy, n);
        for (std::size_t i = 0; i < n; ++i) x[i] += 1e-2 * direction[i];
        if ((spent_ += 400) > o_.maxPeriods) throw Exhausted{};
        const auto settled = settleAttractor(*system, driver, settings_, x, 400, p, o_.wrap, o_.tolerance);
        if (!settled.orbit || settled.orbit->period != p) return;
        if (const auto node = atParameter(settled.orbit->points.front(), s, p)) follow(*node, p, out, true);
    }
    // The direction of the multiplier 1 of DP^p, by inverse iteration.
    static Vector critical(Vector a, std::size_t n) {
        Vector v(n, 1.0);
        for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= 1 - 1e-9;
        for (int k = 0; k < 4; ++k) {
            eliminate(a, n, &v);
            const double length = std::sqrt(dot(v, v));
            for (auto& c : v) c /= length;
        }
        return v;
    }

    const DrivenFamily& family_;
    StroboscopicSettings settings_, quick_;
    double m0_;
    OrbitBranchOptions o_;
    std::size_t spent_{};
    bool amplitude_{};      // the parameter moves the drive's amplitude alone
    OrbitBranches result_;
};

}  // namespace

OrbitBranches orbitBranches(const DrivenFamily& family, const StroboscopicSettings& settings, const ForcedOrbit& orbit, double parameter,
                            const OrbitBranchOptions& options) {
    if (!(options.window > 0) || orbit.points.empty()) throw std::invalid_argument("orbit branches: need an orbit and a positive window");
    return Follower(family, settings, parameter, options).run(orbit);
}

std::vector<OrbitCurvePoint> orbitCurve(const DrivenFamily& family, const StroboscopicSettings& settings, const std::vector<double>& state,
                                        std::size_t period, double parameter, double first, double last, const OrbitBranchOptions& options) {
    if (!(first < last) || parameter < first || parameter > last) throw std::invalid_argument("orbit curve: the parameter lies outside its range");
    auto o = options;
    o.window = (last - first) / 2;
    return Follower(family, settings, (first + last) / 2, o).curve(state, parameter, period);
}

std::vector<std::vector<double>> orbitNear(const DrivenFamily& family, const StroboscopicSettings& settings, const std::vector<double>& state,
                                           std::size_t period, double from, double to, const OrbitBranchOptions& options) {
    auto o = options;
    o.window = std::max(std::abs(to - from), 1e-6);
    try { return Follower(family, settings, from, o).near(state, to, period); } catch (const Exhausted&) { return {}; }
}

}  // namespace dynsyslab::core
