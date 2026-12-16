#include "KromParentSpectrum.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <algorithm>
#include <map>
#include <mutex>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;

// The K-ROM this one was extracted from. Steps that keep every pair (an input map, a readout) are walked through to the
// extraction behind them.
std::filesystem::path extractionParent(json::Value metadata) {
    for (int step = 0; step < 16; ++step) {
        const auto source = std::filesystem::u8path(metadata.at("source_krom").string());
        std::error_code ignored;
        if (source.empty() || !std::filesystem::is_regular_file(source, ignored)) return {};
        if (metadata.at("method").string() == "krom-extract") return source;
        metadata = json::parse(dynsyslab::core::readNpz(source).metadataJson());
    }
    return {};
}
}  // namespace

Trace parentEigenvalues(const json::Value& metadata, const std::vector<std::complex<double>>& own,
                        const std::function<std::vector<std::complex<double>>(const std::filesystem::path&)>& plane) {
    Trace trace;
    trace.label = "parent K-ROM only"; trace.role = "parent"; trace.color = "#5B6270"; trace.opacity = 0.28;
    trace.marker = true; trace.markerShape = "open-circle"; trace.lineStyle = "none";
    try {
        const auto parent = extractionParent(metadata);
        if (parent.empty()) return trace;
        double size = 0;
        for (const auto z : own) size = std::max(size, std::abs(z));
        for (const auto z : plane(parent)) {
            if (!std::isfinite(std::abs(z)) || std::any_of(own.begin(), own.end(), [&](auto w) { return std::abs(z - w) <= 1e-9 * std::max(size, 1e-12); })) continue;
            trace.x.push_back(z.real()); trace.y.push_back(z.imag());
        }
    } catch (const std::exception&) { trace.x.clear(); trace.y.clear(); }  // the parent is context; the K-ROM itself still shows
    return trace;
}

}  // namespace dsl
