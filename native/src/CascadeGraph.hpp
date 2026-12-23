#pragma once
// The box graph of the cascade certificate (CascadeCertificate.hpp): a grid of cells on D (one rectangle or several patches), an
// outer approximation of the period map on it, and its strongly connected components (Dellnitz & Junge 2002, Handbook of
// Dynamical Systems 2:221; Kalies, Mischaikow & VanderVorst 2005, Found. Comput. Math. 5:409). Internal header, shared by
// CascadeCertificate.cpp (start and end parts) and CascadeIsolation.cpp (isolation part).
#include <dynsyslab/core/CascadeCertificate.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace dynsyslab::core::cascade {

inline numerics::Interval turnsOf(long m) { return numerics::Interval(double(2 * m)) * numerics::piInterval(); }

struct Cell { long i{}, j{}; int patch{}; };
struct Node {
    Cell cell;
    numerics::IMat2 derivative{};
    LohnerSet image;
    std::vector<int> next;
    int component{-1};
    std::array<double, 2> direction{1, 0};   // approximate unstable direction, of unit length
};
inline long long key(const Cell& c) {
    return (static_cast<long long>(c.patch) << 56) | (static_cast<long long>(c.i) << 28) | static_cast<long long>(c.j);
}

struct Grid {   // D is one rectangle or several patches, each divided into n x n cells
    std::vector<numerics::IVec2> patches;
    long n{};
    bool angular{};
    Grid(const DrivenSineOscillator& osc, const numerics::IVec2& domain, const InvariantGraphOptions& options);
    [[nodiscard]] double edge(const numerics::IVec2& p, int axis, long k) const {
        return k == n ? p[axis].hi : p[axis].lo + (p[axis].hi - p[axis].lo) * double(k) / double(n);
    }
    [[nodiscard]] numerics::IVec2 box(const Cell& c) const {
        const auto& p = patches[std::size_t(c.patch)];
        return {numerics::Interval(edge(p, 0, c.i), edge(p, 0, c.i + 1)), numerics::Interval(edge(p, 1, c.j), edge(p, 1, c.j + 1))};
    }
    [[nodiscard]] std::vector<Cell> cells() const;
    // Numbers of full turns by which a patch may have to be moved to meet the set [lo, hi] in x.
    [[nodiscard]] std::array<long, 2> turns(const numerics::IVec2& p, const numerics::Interval& x) const;
    [[nodiscard]] bool contains(const numerics::IVec2& whole) const;
    // The image given to a box too large to enclose: it may go anywhere in D.
    [[nodiscard]] LohnerSet everywhere() const;
};

template <class F>
void parallel(std::size_t count, unsigned threads, F work) {
    std::atomic<std::size_t> next{0};
    std::mutex guard;
    std::string failure;
    auto run = [&] {
        try {
            for (;;) {
                const auto first = next.fetch_add(16);
                if (first >= count) return;
                for (auto k = first; k < std::min(count, first + 16); ++k) work(k);
            }
        } catch (const std::exception& error) {
            next = count;
            const std::lock_guard<std::mutex> lock(guard);
            failure = error.what();
        }
    };
    std::vector<std::thread> pool;
    for (unsigned t = 1; t < std::max(1u, threads); ++t) pool.emplace_back(run);
    run();
    for (auto& t : pool) t.join();
    if (!failure.empty()) throw std::runtime_error("cascade certificate: " + failure);
}

// Every transition of the map between the given cells, over-approximated: the images are enclosed, then connected.
[[nodiscard]] std::vector<Node> transitions(const DrivenSineOscillator& osc, const Grid& grid, const std::vector<Cell>& cells, unsigned threads);
// The arrows of nodes whose cells and images are already set: an arrow wherever an image may meet a cell of the list.
void connect(const Grid& grid, std::vector<Node>& nodes, unsigned threads);
// Strongly connected components with at least one cycle (Tarjan 1972, SIAM J. Comput. 1:146); sets Node::component.
int components(std::vector<Node>& nodes);
// The four children of every cell on a cycle.
[[nodiscard]] std::vector<Cell> refine(const std::vector<Node>& nodes);

}  // namespace dynsyslab::core::cascade
