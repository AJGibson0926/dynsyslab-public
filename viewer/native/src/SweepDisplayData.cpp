#include "SweepDisplayData.hpp"
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>
#include <dynsyslab/core/SectionSampling.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <algorithm>
#include <chrono>
#include <deque>
#include <future>
#include <iomanip>
#include <list>
#include <unordered_map>
#include <mutex>
#include <sstream>
#include <stdexcept>

namespace dsl {
namespace {
using Record = dynsyslab::core::SweepChunkRecord;
std::string stamp(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run,
    const std::string& packedSha256 = {}) {
    std::ostringstream out;
    out << std::setprecision(17) << path.lexically_normal().u8string() << '|';
    std::error_code error;
    if (const auto size = std::filesystem::file_size(path, error); !error)
        out << size << '|' << std::filesystem::last_write_time(path).time_since_epoch().count();
    else if (!packedSha256.empty()) out << packedSha256;
    else if (const auto identity = dynsyslab::core::packedSweepChunkInfo(path)) out << identity->sha256;
    else throw std::filesystem::filesystem_error("Unable to identify sweep chunk", path, error);
    if (run) out << '|' << run->samples << '|' << run->coordinate;
    return out.str();
}
std::string displayPartKey(const SweepSampleSource& source, std::size_t component, double wrap,
    const std::vector<SweepSampleSource::Row>& rows) {
    std::ostringstream key;
    key << stamp(source.path, source.run, source.packedSha256) << '|' << component << '|' << std::setprecision(17) << wrap;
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
        // Its full values array is needed only when building a previously unseen display tree.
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
SweepChunkPtr cached(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run, bool metadata, bool valueOnly = false) {
    struct Entry { std::string key; SweepChunkPtr data; std::size_t size{}; };
    struct Cache {
        std::list<Entry> entries;
        std::unordered_map<std::string, std::list<Entry>::iterator> byKey;
        std::size_t bytes{};
    };
    static Cache raw, summaries;
    static std::mutex mutex;
    auto& cache = metadata ? summaries : raw;
    const auto key = stamp(path, run) + (valueOnly ? "|value" : "");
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
    constexpr std::size_t budget = 16u * 1024u * 1024u;
    const auto size = bytes(*record);
    std::lock_guard<std::mutex> lock(mutex);
    if (auto existing = hit()) return existing;
    while (!cache.entries.empty() && (cache.bytes + size > budget || cache.entries.size() >= 8192)) {
        const auto& oldest = cache.entries.front();
        cache.bytes -= oldest.size;
        cache.byKey.erase(oldest.key);
        cache.entries.pop_front();
    }
    if (size <= budget) {
        const auto entry = cache.entries.emplace(cache.entries.end(), Entry{key, record, size});
        cache.byKey.emplace(key, entry);
        cache.bytes += size;
    }
    return record;
}
} // namespace
SweepChunkPtr sweepChunkMetadata(const std::filesystem::path& path, const std::optional<SweepRunArchive>& run) {
    return cached(path, run, true);
}
std::map<double, SweepDisplayPage> buildSweepDisplay(const std::vector<SweepSampleSource>& sources,
    std::size_t component, double wrap, std::vector<std::string>& warnings, const SweepDisplayProgress& progress) {
    std::uint64_t total = 0;
    for (const auto& source : sources) for (const auto& row : source.rows)
        total += static_cast<std::uint64_t>(source.metadata->sampleCounts.at(row.row));
    const bool small = total <= 50000;
    struct Batch { SweepDisplayPages pages; std::vector<std::string> warnings; };
    const auto indexSource = [component, wrap, small](const SweepSampleSource& source) {
        Batch batch;
        const auto& meta = *source.metadata;
        const auto axes = std::max<std::size_t>(1, meta.axisCount);
        std::map<double, std::vector<SweepSampleSource::Row>> byPage;
        for (const auto& row : source.rows)
            byPage[meta.axisCount > 1 ? meta.orbitCoordinates.at(row.row * axes + 1) : 0].push_back(row);
        for (const auto& [page, rows] : byPage) {
            auto& display = batch.pages[page];
            SweepLodData::Part part; part.styles.resize(meta.orbitCount());
            const auto key = displayPartKey(source, component, wrap, rows);
            for (const auto& row : rows) { part.styles[row.row] = row.style; display.traces[row.group]; }
            const auto load = [path = source.path, run = source.run, metadata = source.metadata, rows,
                component, wrap, axes, tracePage = small ? &display : nullptr] {
                const auto& meta = *metadata;
                // The writer stores the already wrapped selected component in value.npy.
                // Inflate the full section states only for older archives or a changed component/wrap.
                const bool valueOnly = !run && meta.metadata.at("value_component").number(-1) == double(component)
                    && meta.metadata.at("wrap_period").number(-1) == wrap;
                const auto record = cached(path, run, false, valueOnly);
                std::vector<SweepPoint> points;
                for (const auto& row : rows) {
                    auto* trace = tracePage ? &tracePage->traces[row.group] : nullptr;
                    if (trace) trace->sweepCategories.resize(5);
                    const double x = meta.orbitCoordinates.at(row.row * axes);
                    const auto count = static_cast<std::size_t>(meta.sampleCounts.at(row.row));
                    for (std::size_t n = 0; n < count && row.first + n < record->values.size(); ++n) {
                        const auto sample = row.first + n, dimension = record->dimension;
                        const double y = component < dimension && record->sampleStates.size() >= (sample + 1) * dimension
                            ? dynsyslab::core::wrapToPeriod(record->sampleStates[sample * dimension + component], wrap) : record->values[sample];
                        points.push_back({x, y, static_cast<std::uint32_t>(row.row), static_cast<std::uint32_t>(n)});
                        if (trace) {
                            trace->x.push_back(x); trace->y.push_back(y);
                            for (std::size_t m = 0; m < 5; ++m) trace->sweepCategories[m].push_back(row.style.at(m, n));
                        }
                    }
                }
                return points;
            };
            try {
                if (small) {
                    auto points = load();
                    part.tree = SweepLodTree::acquire(key, [&] { return std::move(points); });
                } else if (wrap > 0 && meta.axisCount == 1) {
                    SweepView bounds{meta.orbitCoordinates.at(rows.front().row), meta.orbitCoordinates.at(rows.front().row),
                        -wrap / 2, wrap / 2};
                    std::uint64_t count = 0;
                    for (const auto& row : rows) {
                        const auto x = meta.orbitCoordinates.at(row.row);
                        bounds.x0 = std::min(bounds.x0, x);
                        bounds.x1 = std::max(bounds.x1, x);
                        count += static_cast<std::uint64_t>(meta.sampleCounts.at(row.row));
                    }
                    part.tree = SweepLodTree::defer(key, count, bounds, load);
                } else part.tree = SweepLodTree::acquire(key, load, true);
                display.data->add(std::move(part));
            } catch (const std::exception& error) { batch.warnings.push_back(std::string("Sweep display cache: ") + error.what()); }
        }
        return batch;
    };

    SweepDisplayPages pages;
    auto nextPublication = std::chrono::steady_clock::now();
    const auto collect = [&](Batch batch) {
        warnings.insert(warnings.end(), batch.warnings.begin(), batch.warnings.end());
        for (auto& [value, incoming] : batch.pages) {
            auto& display = pages[value];
            for (const auto& part : incoming.data->parts) display.data->add(part);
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
        const auto now = std::chrono::steady_clock::now();
        if (progress && !small && !pages.empty() && now >= nextPublication) {
            auto snapshot = pages;
            for (auto& entry : snapshot) entry.second.data = std::make_shared<SweepLodData>(*entry.second.data);
            progress(std::move(snapshot));
            nextPublication = now + std::chrono::seconds(3);
        }
    };
    if (small || sources.size() < 2) {
        for (const auto& source : sources) collect(indexSource(source));
    } else if (!progress) {
        // Reuse each worker's SQLite connections throughout the batch.
        constexpr std::size_t parallel = 4;
        std::vector<Batch> pending(sources.size());
        std::array<std::future<void>, parallel> workers;
        for (std::size_t i = 0; i < parallel; ++i)
            workers[i] = std::async(std::launch::async, [&, i] {
                for (auto at = i; at < sources.size(); at += parallel) pending[at] = indexSource(sources[at]);
            });
        for (auto& worker : workers) worker.get();
        for (auto& batch : pending) collect(std::move(batch));
    } else {
        // Four workers overlap compressed-archive reads and tree construction.
        // Keep the output order deterministic and bound completed-but-uncollected chunks.
        constexpr std::size_t parallel = 4;
        constexpr std::size_t window = 32;
        for (std::size_t begin = 0; begin < sources.size(); begin += window) {
            const auto end = std::min(sources.size(), begin + window);
            std::vector<Batch> pending(end - begin);
            std::array<std::future<void>, parallel> workers;
            for (std::size_t i = 0; i < parallel; ++i)
                workers[i] = std::async(std::launch::async, [&, first = begin + i] {
                    for (std::size_t at = first; at < end; at += parallel)
                        pending[at - begin] = indexSource(sources[at]);
                });
            for (auto& worker : workers) worker.get();
            for (auto& batch : pending) collect(std::move(batch));
        }
    }
    return pages;
}

std::shared_ptr<SweepRaster> buildWrappedSweepFit(const std::vector<SweepSampleSource>& sources,
    std::size_t component, double wrap, const std::array<std::vector<std::uint32_t>, 5>& palettes,
    const std::string& overviewKey, SweepView& bounds, const SweepView* previousBounds,
    const SweepRasterProgress& preview) {
    auto data = std::make_shared<SweepLodData>();
    data->overviewKey = overviewKey;
    for (const auto& source : sources) {
        if (source.rows.empty()) continue;
        const auto& meta = *source.metadata;
        if (meta.axisCount != 1) return {};
        const bool valueOnly = !source.run && meta.metadata.at("value_component").number(-1) == double(component)
            && meta.metadata.at("wrap_period").number(-1) == wrap;
        auto samples = std::make_shared<SweepLodData::Part::Samples>();
        samples->bounds = {meta.orbitCoordinates.at(source.rows.front().row), meta.orbitCoordinates.at(source.rows.front().row),
            -wrap / 2, wrap / 2};
        SweepLodData::Part part;
        part.signature = 1469598103934665603ull;
        part.styles.resize(meta.orbitCount());
        // The streamed fit and the spatial index represent the same original rows.
        // Use one identity so reopening the trees preserves the fitted tile cache.
        for (const unsigned char byte : displayPartKey(source, component, wrap, source.rows))
            part.signature = (part.signature ^ byte) * 1099511628211ull;
        for (const auto& row : source.rows) {
            const auto x = meta.orbitCoordinates.at(row.row);
            samples->bounds.x0 = std::min(samples->bounds.x0, x);
            samples->bounds.x1 = std::max(samples->bounds.x1, x);
            part.styles[row.row] = row.style;
            samples->count += static_cast<std::uint64_t>(meta.sampleCounts.at(row.row));
        }
        const auto* input = &source;
        samples->visit = [input, component, wrap, valueOnly](const SweepProjection& p,
            const SweepPointSink& emit, const std::function<bool()>& cancelled) {
            const auto record = cached(input->path, input->run, false, valueOnly);
            const auto& meta = *input->metadata;
            // Same parameter for the whole orbit. Fold samples into half-pixel
            // vertical bins before mixing colors. Address colors retain sample
            // phase and therefore use the original representatives.
            const int bins = 2 * p.height;
            const auto step = (p.view.y1 - p.view.y0) / bins;
            const auto scale = 1.0 / step;
            std::vector<std::uint32_t> density(bins);
            for (const auto& row : input->rows) {
                if (cancelled && cancelled()) return false;
                const auto x = meta.orbitCoordinates.at(row.row);
                if (x < p.view.x0 || x > p.view.x1) continue;
                const auto count = static_cast<std::size_t>(meta.sampleCounts.at(row.row));
                if (row.first > record->values.size() || count > record->values.size() - row.first)
                    throw std::runtime_error("Inconsistent sweep sample counts");
                const auto* values = record->values.data() + row.first;
                const auto dimension = record->dimension;
                const bool stateAvailable = component < dimension && (row.first + count) <= record->sampleStates.size() / dimension;
                const auto value = [&](std::size_t i) {
                    return stateAvailable ? dynsyslab::core::wrapToPeriod(
                        record->sampleStates[(row.first + i) * dimension + component], wrap) : values[i];
                };
                if (row.style.addressBase && row.style.bands > 1) {
                    for (std::size_t i = 0; i < count; ++i) {
                        const double y = value(i);
                        if (y >= p.view.y0 && y <= p.view.y1)
                            emit({x, y, std::uint32_t(row.row), std::uint32_t(i)}, 1);
                    }
                    continue;
                }
                std::fill(density.begin(), density.end(), 0);
                int first = bins, last = 0;
                for (std::size_t i = 0; i < count; ++i) {
                    const double y = value(i);
                    if (!(y >= p.view.y0 && y <= p.view.y1)) continue;
                    const int bin = std::min(bins - 1, static_cast<int>((y - p.view.y0) * scale));
                    ++density[bin];
                    first = std::min(first, bin);
                    last = std::max(last, bin);
                }
                for (int bin = first; bin <= last; ++bin)
                    if (density[bin]) emit({x, p.view.y0 + (bin + 0.5) * step, std::uint32_t(row.row), 0}, density[bin]);
            }
            return true;
        };
        part.samples = std::move(samples);
        data->add(std::move(part));
    }
    if (data->count <= 5000000) return {};
    bounds = data->bounds;
    if (previousBounds && previousBounds->y0 == bounds.y0 && previousBounds->y1 == bounds.y1) {
        // Growth inside the existing horizontal margin does not need a new tile grid.
        // Keep the fitted scale unless a new point would otherwise be clipped.
        const double span = previousBounds->x1 - previousBounds->x0;
        if (span > 0 && bounds.x0 >= previousBounds->x0 - 0.01 * span
            && bounds.x1 <= previousBounds->x1 + 0.01 * span
            && bounds.x1 - bounds.x0 >= 0.98 * span) {
            bounds = *previousBounds;
        }
    }
    const double dx = bounds.x1 > bounds.x0 ? bounds.x1 - bounds.x0 : 1;
    SweepRasterRequest request{data, {{bounds.x0 - 0.01 * dx, bounds.x1 + 0.01 * dx,
        bounds.y0, bounds.y1}, kSweepFitWidth, kSweepFitHeight, false, 0, kSweepFitDetailPixels}, palettes.front(), 0};
    request.palettes = palettes;
    request.palettes.front().clear();
    auto frame = renderFittedSweepRaster(request, [&](auto early) {
        if (preview) {
            early->request.data.reset();
            preview(std::move(early));
        }
    });
    if (frame) {
        frame->request.data.reset();  // The loader's sample sources are scoped to this fit.
        frame->sourceRevision = 0;    // Exact spatial revision is determined after indexing.
    }
    return frame;
}
} // namespace dsl
