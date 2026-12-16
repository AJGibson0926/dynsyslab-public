#pragma once
// The Riccati matrix P(t) of a linear system that moves, e' = A(t) e + B(t) u with the cost e'Qe + u'Ru:
//
//     -P' = A'P + P A - P S P + Q,   S = B R^-1 B',   u = -R^-1 B' P e.
//
// With p1 I <= P <= p2 I and Q >= q I the loop decays at least at the rate q / (2 p2), however fast A and B move: V = e'Pe has
// V' <= -q |e|^2. A gain solved from the algebraic equation at each instant leaves P' out, and has a speed limit for that reason
// (Kalman 1960, Bol. Soc. Mat. Mexicana 5:102-119; periodic case: Bittanti, Laub & Willems 1991, The Riccati Equation, ch. 6;
// docs/architecture/MOVING_TARGET_GAIN.md).
//
// P is found backwards in time. The solution that does not depend on the far end is the one wanted: each stretch of time is
// solved from beyond its end, from two different end values, and the distance is doubled until both agree. When they never do, or P grows
// without bound, the input does not reach the errors over any window, and at() throws.
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <vector>

namespace dynsyslab::core {

// One instant: n x n, row major. `guess` is any positive definite end value, best the algebraic solution there; `slowest` a
// decay rate of the loop, which sets how far ahead to look first.
struct RiccatiInstant { std::vector<double> A, S; };
struct RiccatiEnd { std::vector<double> guess; double slowest{}; };

struct MovingRiccatiProblem {
    std::size_t dimension{};
    std::vector<double> statePenalty;                        // Q
    std::function<RiccatiInstant(double)> at;
    std::function<RiccatiEnd(double)> end;
    // The problem repeats with `period` from `periodicFrom` on (0: never). It only saves work.
    double period{}, periodicFrom{};
    double tolerance{1e-5};                                  // relative, between the two end values; the steps are good to about 1e-6
};

// P(t), solved on request in stretches and kept. Safe to share between threads.
class MovingRiccati {
public:
    explicit MovingRiccati(MovingRiccatiProblem problem);
    [[nodiscard]] std::vector<double> at(double time) const;
private:
    struct Stretch { std::vector<double> time, P, rate; };   // increasing times; P and P' there
    [[nodiscard]] Stretch solve(double start, double stop) const;
    [[nodiscard]] Stretch backward(double from, double to, std::vector<double> P) const;
    [[nodiscard]] std::vector<double> rate(const RiccatiInstant& at, const std::vector<double>& P) const;
    MovingRiccatiProblem problem_;
    mutable std::mutex mutex_;
    mutable std::map<long long, Stretch> stretches_;
    mutable double anchor_{}, length_{};
    mutable bool begun_{};
};

}  // namespace dynsyslab::core
