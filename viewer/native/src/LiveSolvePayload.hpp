#pragma once

#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"

#include <filesystem>
#include <limits>

namespace dsl {
inline constexpr char kLiveSolveSchema[] = "dynsyslab.live-solve/v1";

// A place in the tree of a job being solved: the whole of it, or one batch, system, cluster or trajectory. Trajectories are
// numbered through their system.
struct LiveSolveNode {
    static constexpr std::size_t all = std::numeric_limits<std::size_t>::max();
    std::string batch;        // empty: every batch
    std::size_t run = all, cluster = all, trajectory = all;
};

[[nodiscard]] bool isLiveSolve(const CatalogItem& item);
[[nodiscard]] LiveSolveNode liveSolveNode(const CatalogItem& item);
// Adds the systems, clusters and trajectories of the job below `job`, as the Solver's tree has them; batches only when there
// are several. A job that ended early has the trajectories it got to.
void addLiveSolveTree(Catalog& catalog, const CatalogItem& job, const json::Value& document);

// Every trajectory below `node`, one over the other: the phase plane, the states against time, and the amplitudes.
Payload buildLiveSolvePayload(const json::Value& document, const std::string& view, const std::string& source,
                              const LiveSolveNode& node = {});
// The observables of the same trajectories, from the archives the finished job wrote.
Payload buildLiveSolveObservables(const CatalogItem& item, const std::filesystem::path& projectRoot,
                                  const std::filesystem::path& archiveRoot, const std::optional<PhaseSpaceDomain>& domain);
}  // namespace dsl
