#pragma once
#include "SweepLod.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include <dynsyslab/core/SweepResults.hpp>
#include <map>

namespace dsl {
struct SweepRunArchive { double coordinate{}; std::size_t samples{}; };
using SweepChunkPtr = std::shared_ptr<const dynsyslab::core::SweepChunkRecord>;
// Only one bounded decoded chunk cache; metadata never retains sample/state arrays.
SweepChunkPtr sweepChunkMetadata(const std::filesystem::path&, const std::optional<SweepRunArchive>&);
// A view's headers of an earlier session (once per view), and storing them after a load that had to open many archives.
void restoreSweepChunkMetadata(const std::string& view);
struct SweepSampleSource;
void keepSweepChunkMetadata(const std::string& view, const std::vector<SweepSampleSource>&);
struct SweepSampleSource {
    std::filesystem::path path;
    std::optional<SweepRunArchive> run;
    SweepChunkPtr metadata;
    struct Row { std::size_t row{}, group{}, first{}; SweepOrbitStyle style; };
    std::vector<Row> rows;
    std::string packedIdentity;   // of a packed chunk: no file is examined
};
struct SweepDisplayPage {
    std::map<std::size_t, Trace> traces;
    std::shared_ptr<SweepLodData> data = std::make_shared<SweepLodData>();
};
// The identity a packed chunk had as a loose file (size and time), so packing keeps its display copy; else its digest.
std::string sweepPackedIdentity(const std::string& sha256, std::uint64_t bytes, std::int64_t modifiedUnixNanoseconds);
using SweepDisplayPages = std::map<double, SweepDisplayPage>;
// The samples of every source, by page (the value of a second axis). Angles are not read here: their chunks open from
// metadata and the plot reads them when a view needs them.
SweepDisplayPages buildSweepDisplay(const std::vector<SweepSampleSource>&, std::size_t component,
    double wrap, std::vector<std::string>& warnings);
} // namespace dsl
