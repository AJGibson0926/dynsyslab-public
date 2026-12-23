#include "SweepDisplayData.hpp"
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>
#include <dynsyslab/core/SectionSampling.hpp>
#include <dynsyslab/core/SweepColourData.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <future>
#include <iomanip>
#include <limits>
#include <list>
#include <unordered_map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>

namespace dsl {
namespace {
using Record = dynsyslab::core::SweepChunkRecord;
std::string stamp(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run,
    const std::string& packedIdentity = {}) {
    std::ostringstream out;
    out << std::setprecision(17) << path.lexically_normal().u8string() << '|';
    std::error_code error;
    if (!packedIdentity.empty()) out << packedIdentity;
    else if (const auto size = std::filesystem::file_size(path, error); !error)
        out << size << '|' << std::filesystem::last_write_time(path).time_since_epoch().count();
    else if (const auto identity = dynsyslab::core::packedSweepChunkInfo(path)) out << identity->sha256;
    else throw std::filesystem::filesystem_error("Unable to identify sweep chunk", path, error);
    if (run) out << '|' << run->samples << '|' << run->coordinate;
    return out.str();
}
std::string displayPartKey(const SweepSampleSource& source, std::size_t component, double wrap,
    const std::vector<SweepSampleSource::Row>& rows) {
    std::ostringstream key;
    key << stamp(source.path, source.run, source.packedIdentity) << '|' << component << '|' << std::setprecision(17) << wrap;
    for (const auto& row : rows) key << ',' << row.row;
    return key.str();
}
SweepChunkPtr read(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run, bool valueOnly) {
    if (!run) {
        const auto arrays = dynsyslab::core::readNpzSelectedStored(path, valueOnly
            ? std::vector<std::string>{"value"} : std::vector<std::string>{"section_state", "value"});
        auto record = std::make_shared<Record>();
        record->values = arrays.at("value").doubles();
        if (arrays.contains("section_state")) {
            const auto& states = arrays.at("section_state");
            record->dimension = states.shape.size() == 2 ? states.shape[1] : 1;
            record->sampleStates = states.doubles();
        }
        return record;
    }
    const auto index = dynsyslab::core::readNpzIndexStored(path);
    const auto archive = dynsyslab::core::isRecordedArchive(index.metadataJson) ? dynsyslab::core::readNpz(path)
        : dynsyslab::core::readNpzSelectedStored(path, {"values"});
    const auto& values = archive.at("values");
    if (values.shape.size() != 2 || !values.shape[1]) throw std::runtime_error("Run has no state samples");
    const auto states = values.doubles();
    const auto rows = values.shape[0], dimension = values.shape[1], count = std::min(run->samples, rows);
    auto record = std::make_shared<Record>();
    record->pointCount = record->axisCount = 1; record->dimension = dimension;
    record->orbitPoints = {0}; record->orbitStarts = {0}; record->orbitCoordinates = {run->coordinate};
    record->sampleCounts = {double(count)};
    record->sampleStates.assign(states.begin() + (rows - count) * dimension, states.end());
    for (std::size_t i = 0; i < count; ++i) record->values.push_back(record->sampleStates[i * dimension]);
    return record;
}
SweepChunkPtr summary(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run) {
    auto result = std::make_shared<Record>();
    if (run) {
        // The point index already records the retained sample count for an indexed trajectory.
        // Its full values array is needed only when its columns are first drawn.
        result->pointCount = result->axisCount = result->dimension = 1;
        result->orbitPoints = {0}; result->orbitStarts = {0}; result->orbitCoordinates = {run->coordinate};
        result->sampleCounts = {double(run->samples)};
        return result;
    }
    const auto archive = dynsyslab::core::readNpzSelectedStored(path,
        {"metadata_json", "orbit_coordinates", "point_coordinates", "orbit_point", "orbit_start", "point_index", "sample_count", "final_state"});
    const auto metadata = dynsyslab::core::json::parse(archive.metadataJson());
    const auto schema = metadata.at("schema").string();
    const bool legacy = schema == "dynsyslab.sweep-chunk/v1";
    if (!legacy && schema != dynsyslab::core::kSweepChunkSchema) throw std::runtime_error("Not a sweep chunk: " + path.u8string());
    const auto& coordinates = archive.at(legacy ? "point_coordinates" : "orbit_coordinates");
    const auto& states = archive.at("final_state");
    result->sweepId = metadata.at("sweep_id").string();
    const auto& settings = metadata.at("sweep");
    if (!legacy && std::holds_alternative<double>(settings.at("value_component").storage())
        && std::holds_alternative<double>(settings.at("wrap_period").storage())) {
        result->metadata = dynsyslab::core::json::Value::Object{
            {"value_component", settings.at("value_component")}, {"wrap_period", settings.at("wrap_period")}};
    }
    result->pointCount = static_cast<std::size_t>(metadata.at("point_count").number());
    result->axisCount = coordinates.shape.size() == 2 ? coordinates.shape[1] : 1;
    result->dimension = states.shape.size() == 2 ? states.shape[1] : 1;
    result->orbitCoordinates = coordinates.doubles();
    result->sampleCounts = archive.at("sample_count").doubles();
    result->orbitPoints = archive.at(legacy ? "point_index" : "orbit_point").doubles();
    result->orbitStarts = legacy ? std::vector<double>(result->orbitPoints.size(), 0) : archive.at("orbit_start").doubles();
    if (result->sampleCounts.size() != result->orbitCount() || result->orbitStarts.size() != result->orbitCount())
        throw std::runtime_error("Inconsistent sweep chunk metadata");
    return result;
}
std::size_t bytes(const Record& r) {
    return sizeof(r) + sizeof(double) * (r.orbitPoints.size() + r.orbitStarts.size() + r.orbitCoordinates.size()
        + r.sampleCounts.size() + r.initialStates.size() + r.finalStates.size() + r.sampleOrbits.size()
        + r.sampleTimes.size() + r.sampleStates.size() + r.values.size());
}
struct CacheEntry { std::string key; SweepChunkPtr data; std::size_t size{}; };
struct ChunkCache {
    std::size_t budget;
    std::size_t limit;
    std::list<CacheEntry> entries;
    std::unordered_map<std::string, std::list<CacheEntry>::iterator> byKey;
    std::size_t bytes{};
    void add(const std::string& key, const SweepChunkPtr& record) {
        const auto size = dsl::bytes(*record);
        while (!entries.empty() && (bytes + size > budget || entries.size() >= limit)) {
            const auto& oldest = entries.front();
            bytes -= oldest.size;
            byKey.erase(oldest.key);
            entries.pop_front();
        }
        if (size > budget) return;
        byKey.emplace(key, entries.emplace(entries.end(), CacheEntry{key, record, size}));
        bytes += size;
    }
};
// The headers must hold the largest diagram whole: one that does not fit is read again in full at every reload.
ChunkCache raw{16u * 1024u * 1024u, 8192}, summaries{128u * 1024u * 1024u, 65536};
std::mutex mutex;
std::atomic<std::size_t> opened{0};   // headers read from their archives since the last keepSweepChunkMetadata
SweepChunkPtr cached(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run, bool metadata, bool valueOnly = false,
    const std::string& packedIdentity = {}) {
    auto& cache = metadata ? summaries : raw;
    const auto key = stamp(path, run, packedIdentity) + (valueOnly ? "|value" : "");
    const auto hit = [&]() -> SweepChunkPtr {
        const auto found = cache.byKey.find(key);
        if (found == cache.byKey.end()) return {};
        cache.entries.splice(cache.entries.end(), cache.entries, found->second);
        return found->second->data;
    };
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (auto record = hit()) return record;
    }
    const auto record = metadata ? summary(path, run) : read(path, run, valueOnly);
    if (metadata && !run) ++opened;
    std::lock_guard<std::mutex> lock(mutex);
    if (auto existing = hit()) return existing;
    cache.add(key, record);
    return record;
}
} // namespace
std::string sweepPackedIdentity(const std::string& sha256, std::uint64_t bytes, std::int64_t modifiedUnixNanoseconds) {
#ifdef _MSC_VER
    if (bytes && modifiedUnixNanoseconds > 0) {
        // The pack stores Unix time; MSVC file times count from 1601-01-01.
        using Duration = std::filesystem::file_time_type::duration;
        const auto unixTime = std::chrono::duration_cast<Duration>(std::chrono::nanoseconds(modifiedUnixNanoseconds));
        const auto epoch = std::chrono::duration_cast<Duration>(std::chrono::seconds(11644473600ll));
        return std::to_string(bytes) + '|' + std::to_string((unixTime + epoch).count());
    }
#else
    (void)bytes; (void)modifiedUnixNanoseconds;
#endif
    return sha256;
}
SweepChunkPtr sweepChunkMetadata(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run) {
    return cached(path, run, true);
}
void restoreSweepChunkMetadata(const std::string& view) {
    static std::set<std::string> restored;
    std::lock_guard<std::mutex> lock(mutex);
    if (view.empty() || !restored.insert(view).second) return;
    std::vector<dynsyslab::core::SweepChunkSummary> stored;
    if (!dynsyslab::core::readSweepChunkSummaries(view, stored)) return;
    for (const auto& item : stored) if (!summaries.byKey.count(item.identity)) summaries.add(item.identity, item.record);
}
void keepSweepChunkMetadata(const std::string& view, const std::vector<SweepSampleSource>& sources) {
    if (view.empty() || opened.load() < 64) return;   // a running sweep adds a few files at a time: those are read again next session
    opened = 0;
    std::vector<dynsyslab::core::SweepChunkSummary> kept;
    for (const auto& source : sources)
        if (!source.run && source.packedIdentity.empty()) try { kept.push_back({stamp(source.path, {}), source.metadata}); } catch (const std::exception&) {}
    dynsyslab::core::writeSweepChunkSummaries(view, kept);
}
std::map<double, SweepDisplayPage> buildSweepDisplay(const std::vector<SweepSampleSource>& sources,
    std::size_t component, double wrap, std::vector<std::string>& warnings) {
    std::uint64_t total = 0;
    for (const auto& source : sources) for (const auto& row : source.rows)
        total += static_cast<std::uint64_t>(source.metadata->sampleCounts.at(row.row));
    const bool small = total <= 50000;   // few enough for exact traces beside the raster
    struct Batch { SweepDisplayPages pages; std::vector<std::string> warnings; };
    const auto open = [component, wrap, small](const SweepSampleSource& source) {
        Batch batch;
        const auto& meta = *source.metadata;
        const auto axes = std::max<std::size_t>(1, meta.axisCount);
        std::map<double, std::vector<SweepSampleSource::Row>> byPage;
        for (const auto& row : source.rows)
            byPage[meta.axisCount > 1 ? meta.orbitCoordinates.at(row.row * axes + 1) : 0].push_back(row);
        for (const auto& [page, rows] : byPage) {
            auto& display = batch.pages[page];
            SweepLodData::Part part;
            part.styles.resize(meta.orbitCount());
            SweepSamples::Source columns;
            columns.identity = displayPartKey(source, component, wrap, rows);
            columns.period = wrap;
            columns.persistent = !small;
            std::uint32_t first = 0;
            for (const auto& row : rows) {
                part.styles[row.row] = row.style;
                display.traces[row.group];
                const auto count = static_cast<std::uint32_t>(meta.sampleCounts.at(row.row));
                columns.spans.push_back({meta.orbitCoordinates.at(row.row * axes), first, count, static_cast<std::uint32_t>(row.row), 0});
                first += count;
            }
            columns.load = [path = source.path, run = source.run, metadata = source.metadata, rows, component, wrap, total = first,
                identity = source.packedIdentity] {
                const auto& meta = *metadata;
                // The writer stores the already wrapped selected component in value.npy.
                // Inflate the full section states only for older archives or a changed component/wrap.
                const bool valueOnly = !run && meta.metadata.at("value_component").number(-1) == double(component)
                    && meta.metadata.at("wrap_period").number(-1) == wrap;
                const auto record = cached(path, run, false, valueOnly, identity);
                std::vector<double> values;
                values.reserve(total);
                for (const auto& row : rows) {
                    const auto count = static_cast<std::size_t>(meta.sampleCounts.at(row.row)), dimension = record->dimension;
                    for (std::size_t sample = row.first; sample < row.first + count; ++sample)
                        values.push_back(component < dimension && record->sampleStates.size() >= (sample + 1) * dimension
                            ? dynsyslab::core::wrapToPeriod(record->sampleStates[sample * dimension + component], wrap)
                            // A run can hold fewer samples than its index entry announced; a chunk cannot.
                            : sample < record->values.size() || !run ? record->values.at(sample)
                            : std::numeric_limits<double>::quiet_NaN());
                }
                return values;
            };
            try {
                if (small) {
                    const auto values = columns.load();
                    for (std::size_t k = 0, at = 0; k < rows.size(); ++k) {
                        auto& trace = display.traces[rows[k].group];
                        trace.sweepCategories.resize(kSweepModeCount);
                        for (std::uint32_t n = 0; n < columns.spans[k].count; ++n, ++at) {
                            if (std::isnan(values[at])) continue;
                            trace.x.push_back(columns.spans[k].x); trace.y.push_back(values[at]);
                            for (std::size_t m = 0; m < kSweepModeCount; ++m) trace.sweepCategories[m].push_back(rows[k].style.at(m, n));
                        }
                    }
                    columns.load = [values] { return values; };
                }
                part.samples = SweepSamples::open(std::move(columns));
                display.data->add(std::move(part));
            } catch (const std::exception& error) { batch.warnings.push_back(std::string("Sweep display: ") + error.what()); }
        }
        return batch;
    };

    // Opening an angle only reads metadata; other values are converted here. Four readers overlap archive access, each
    // with its own database connection, and the result keeps the order of the sources.
    std::vector<Batch> batches(sources.size());
    const std::size_t parallel = small ? 1 : std::min<std::size_t>(4, sources.size());
    std::vector<std::future<void>> readers;
    for (std::size_t i = 0; i < parallel; ++i)
        readers.push_back(std::async(parallel > 1 ? std::launch::async : std::launch::deferred, [&, i] {
            for (auto at = i; at < sources.size(); at += parallel) batches[at] = open(sources[at]);
        }));
    for (auto& reader : readers) reader.get();
    SweepDisplayPages pages;
    for (auto& batch : batches) {
        warnings.insert(warnings.end(), batch.warnings.begin(), batch.warnings.end());
        for (auto& [value, incoming] : batch.pages) {
            auto& display = pages[value];
            for (auto& part : incoming.data->parts) display.data->add(std::move(part));
            for (auto& [group, trace] : incoming.traces) {
                auto& target = display.traces[group];
                target.x.insert(target.x.end(), trace.x.begin(), trace.x.end());
                target.y.insert(target.y.end(), trace.y.begin(), trace.y.end());
                if (target.sweepCategories.size() < trace.sweepCategories.size())
                    target.sweepCategories.resize(trace.sweepCategories.size());
                for (std::size_t m = 0; m < trace.sweepCategories.size(); ++m)
                    target.sweepCategories[m].insert(target.sweepCategories[m].end(),
                        trace.sweepCategories[m].begin(), trace.sweepCategories[m].end());
            }
        }
    }
    return pages;
}
} // namespace dsl
