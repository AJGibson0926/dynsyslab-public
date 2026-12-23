#pragma once
// The structure layer of a point board: what is computed for each plot, and its traces. The public side is
// dynsyslab_viewer/PointBoardStructures.hpp.
#include "dynsyslab_viewer/PlotInteractionModel.hpp"
#include "dynsyslab_viewer/PointBoardStructures.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <future>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace dsl::pointboard {

constexpr UINT_PTR kStructureTimer = 0x5354;   // polls the worker threads

struct PlotWindow { std::size_t xState{}, yState{}; double xMin{}, xMax{}, yMin{}, yMax{}; };

class StructureLayer {
public:
    void set(std::string key, PlaneStructureSource source, PointBoardStructures shown);
    [[nodiscard]] bool active() const noexcept { return source_ && (shown_.equilibria || shown_.manifolds || shown_.field); }
    // Adds the traces for plot `tile` to `figure` (before the points, so these lie under them) and, when the answer is for another
    // window or size, asks for a new one.
    void addTo(HWND board, std::size_t tile, const PlotWindow& window, const std::vector<double>& slice, const PlotTransform& plot, Figure& figure);
    void poll(HWND board);

private:
    using Answer = std::shared_ptr<const dynsyslab::core::PlaneStructures>;
    struct Entry {
        PlotWindow computed;               // what `answer` is for
        std::size_t across{}, down{};
        bool equilibria{}, manifolds{};
        Answer answer;
        std::shared_future<Answer> pending;
        PlotWindow asked;
        std::size_t askedAcross{}, askedDown{};
        bool askedEquilibria{}, askedManifolds{};
    };
    PlaneStructureSource source_;
    PointBoardStructures shown_;
    std::string key_;
    std::unordered_map<std::size_t, Entry> tiles_;
};

}  // namespace dsl::pointboard
