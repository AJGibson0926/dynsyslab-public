#pragma once
// Ergodic-average sidecars of sweep orbits, written by `sweep labels` beside the orbit labels (SweepLabels.cpp;
// core/ErgodicPartition.hpp; docs/architecture/ERGODIC_PARTITION.md). Computed from the stored samples only.
#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

// Fixes the root's dictionary box, when it has none, from the sample ranges of `chunks` (angle components [-pi, pi)).
void fixErgodicBox(const std::filesystem::path& root, const std::vector<std::filesystem::path>& chunks,
                   const std::vector<std::size_t>& angles);

// Writes the sidecar of every chunk that has none. The root's dictionary box is fixed on first use from the sample
// ranges of `chunks` (angle components [-pi, pi)). Returns the number of sidecars written.
std::size_t writeChunkErgodic(const std::filesystem::path& root, const std::vector<std::filesystem::path>& chunks,
                              const std::vector<std::size_t>& angles);

// One run archive's orbit (count x dimension samples). Returns true when a sidecar was written.
bool writeRunErgodic(const std::filesystem::path& root, const std::string& key, const double* states, std::size_t count,
                     std::size_t dimension, double coordinate, const std::vector<std::size_t>& angles);

}  // namespace dynsyslab::workflow::detail
