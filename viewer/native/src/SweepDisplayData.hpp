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
struct SweepSampleSource {
    std::filesystem::path path;
    std::optional<SweepRunArchive> run;
    SweepChunkPtr metadata;
    struct Row { std::size_t row{}, group{}, first{}; SweepOrbitStyle style; };
    std::vector<Row> rows;
    std::string packedSha256;
};
struct SweepDisplayPage {
    std::map<std::size_t, Trace> traces;
    std::shared_ptr<SweepLodData> data = std::make_shared<SweepLodData>();
};
using SweepDisplayPages = std::map<double, SweepDisplayPage>;
using SweepDisplayProgress = std::function<void(SweepDisplayPages)>;
SweepDisplayPages buildSweepDisplay(const std::vector<SweepSampleSource>&, std::size_t component,
    double wrap, std::vector<std::string>& warnings, const SweepDisplayProgress& progress = {});
// Stream the archived section values into a ready-to-paint fit, without building
// the exact spatial index needed for subsequent deep zooms.
std::shared_ptr<SweepRaster> buildWrappedSweepFit(const std::vector<SweepSampleSource>&,
    std::size_t component, double wrap, const std::array<std::vector<std::uint32_t>, 5>& palettes,
    const std::string& overviewKey, SweepView& bounds, const SweepView* previousBounds = nullptr,
    const SweepRasterProgress& preview = {});
} // namespace dsl
