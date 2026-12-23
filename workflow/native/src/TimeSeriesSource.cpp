#include "TimeSeriesSource.hpp"
#include "CoordinateChannels.hpp"
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/LongPath.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow::postprocess_detail {
namespace c = dynsyslab::core;
using J = json::Value;

c::DataReference dataReference(const std::filesystem::path& path, const std::string& role) {
    const auto absolute = std::filesystem::absolute(path).lexically_normal();
    return {absolute.generic_u8string(), c::sha256File(absolute), role};
}

// A referenced solver record that cannot be opened keeps its locator with an empty digest; a method
// that needs its states fails when it opens it.
c::DataReference stateSourceReference(const std::string& path) {
    const auto file = std::filesystem::u8path(path);
    std::error_code error;
    if (!std::filesystem::is_regular_file(dynsyslab::core::extendedLengthPath(file), error))
        return {std::filesystem::absolute(file).lexically_normal().generic_u8string(), "", "state_source"};
    return dataReference(file, "state_source");
}

bool isStateRecord(const J& meta) {
    if (!meta.at("coordinate_provider").isNull()) return false;
    const auto space = meta.at("value_space").string();
    if (!space.empty()) return space == "state" || space == "physical-state" || space == "dynamical-state";
    // Archives of these methods written before they recorded a value space.
    static const std::set<std::string> derived{"receiver_signals", "receiver-signals", "delay_pairs", "delay-pairs",
        "state_readout", "state-readout", "affine_dynamics", "affine-dynamics", "reference_signal", "reference-signal"};
    return derived.count(meta.at("method").string()) == 0;
}

bool isStateRecord(const SourceData& source) {
    return isStateRecord(source.metadataJson.empty() ? J{} : json::parse(source.metadataJson));
}

namespace {

bool solveMethod(const J& meta) {
    const auto method = meta.at("method").string();
    return method.empty() || method == "solve";
}

bool storesSourceStates(const std::filesystem::path& path, const J& meta) {
    for (const auto& name : meta.at("recorded_archive").at("arrays").array())
        if (name.string() == "source_states") return true;
    std::error_code error;
    return std::filesystem::is_regular_file(c::extendedLengthPath(path), error)
        && c::readNpzIndexStored(path).contains("source_states");
}

// Where the states behind a record are: a state record is its own source; a derived series is followed through the
// records it was computed from, so xi of (e, e') of a solve finds the solve and not (e, e'). When that chain is
// broken, the states stored with the series (source_states) stand in. nullopt when there are none.
std::optional<c::DataReference> stateSourceOf(const std::filesystem::path& path, const J& meta, int depth = 0) {
    const auto method = meta.at("method").string();
    const auto kind = meta.at("coordinate_transform_kind").string();
    auto named = meta.at("state_source_archive").string();
    if (isStateRecord(meta)) {
        if (solveMethod(meta) || method == "coordinate_transform" || method == "coordinate-transform" || method == "prehistory")
            return dataReference(path, "state_source");
        if (named.empty()) named = meta.at("source_archive").string();
        if (named.empty()) return std::nullopt;
        return stateSourceReference(named);
    }
    if (named.empty() && (solveMethod(meta) || kind == "hankel_basis")) return std::nullopt;  // measured data
    if (kind == "resample" && !storesSourceStates(path, meta)) return std::nullopt;  // no states at the new times
    if (named.empty()) named = meta.at("source_archive").string();
    if (named.empty()) {
        if (storesSourceStates(path, meta)) return dataReference(path, "state_source");
        return std::nullopt;
    }
    const auto next = std::filesystem::u8path(named);
    std::error_code error;
    if (!std::filesystem::is_regular_file(c::extendedLengthPath(next), error) || depth > 64)
        return storesSourceStates(path, meta) ? dataReference(path, "state_source") : stateSourceReference(named);
    const auto text = c::readNpzIndexStored(next).metadataJson;
    return stateSourceOf(next, text.empty() ? J{} : json::parse(text), depth + 1);
}

}  // namespace

void carryInputs(const SourceData& source, const std::vector<double>& times, c::NpzRecord& archive, J& meta) {
    const auto& u = source.inputs();
    const auto width = source.inputDimension(), n = times.size();
    if (!width || n < 2 || std::all_of(u.begin(), u.end(), [](double v) { return v == 0.0; })) return;
    const auto& clock = source.time();
    const auto skip = [&](const char* why) { meta.object()["inputs_not_carried"] = why; };
    const double span = 1e-9 * (clock.back() - clock.front());
    if (times.front() < clock.front() - span || times.back() > clock.back() + span)
        return skip("the output clock leaves the source record");
    std::vector<double> out;
    if (!source.record.inputsOnIntervals) {  // at samples: the recorded input, linear between them
        for (const double t : times) {
            const auto k = std::min(std::size_t(std::lower_bound(clock.begin(), clock.end(), t) - clock.begin()), clock.size() - 1);
            const bool exact = clock[k] == t || k == 0;
            const double f = exact ? 0.0 : std::clamp((t - clock[k - 1]) / (clock[k] - clock[k - 1]), 0.0, 1.0);
            for (std::size_t j = 0; j < width; ++j)
                out.push_back(exact ? u[k * width + j] : u[(k - 1) * width + j] + f * (u[k * width + j] - u[(k - 1) * width + j]));
        }
        archive.arrays["control_values"] = c::NpyArray::fromDoubles({n, width}, std::move(out));
        return;
    }
    // Held inputs: each output step must lie within steps of one value.
    const auto interval = [&](double t) {
        const auto after = std::size_t(std::upper_bound(clock.begin(), clock.end(), t) - clock.begin());
        return std::min(after ? after - 1 : 0, clock.size() - 2);
    };
    for (std::size_t k = 0; k + 1 < n; ++k) {
        const double slack = 1e-9 * (times[k + 1] - times[k]);
        const auto first = interval(times[k] + slack), last = interval(times[k + 1] - slack);
        for (std::size_t i = first + 1; i <= last; ++i)
            if (!std::equal(u.begin() + std::ptrdiff_t(i * width), u.begin() + std::ptrdiff_t((i + 1) * width),
                            u.begin() + std::ptrdiff_t(first * width)))
                return skip("the held input changes within an output step");
        out.insert(out.end(), u.begin() + std::ptrdiff_t(first * width), u.begin() + std::ptrdiff_t((first + 1) * width));
    }
    archive.arrays["control_interval_values"] = c::NpyArray::fromDoubles({n - 1, width}, std::move(out));
}

void describeRecord(SourceData& source) {
    const auto meta = source.metadataJson.empty() ? J{} : json::parse(source.metadataJson);
    const auto method = meta.at("method").string();
    const auto kind = meta.at("coordinate_transform_kind").string();
    const bool hankelBasis = kind == "hankel_basis";
    const bool measured = meta.at("coordinate_provider").string() == "measured"
                       || (meta.at("value_space").string() == "history-coordinates" && !hankelBasis);
    const bool solve = solveMethod(meta);
    const auto names = timeSeriesColumnNames(source);
    std::vector<c::ChannelDescriptor> channels;
    for (std::size_t k = 0; k < source.dimension(); ++k) {
        std::string observable;
        if (solve || kind == "identity") observable = "state";
        else if (hankelBasis) observable = names[k];
        else if (kind == "observable") {
            observable = meta.at("coordinate_observable").string();
            if (source.dimension() > 1 && !observable.empty()) observable += "[" + std::to_string(k) + "]";
        } else if (kind == "channels" && k < meta.at("coordinate_channels").array().size()) {
            const auto& channel = meta.at("coordinate_channels").array()[k];
            observable = channel.at("base").string();
            if (channel.at("derivative_source").string() != "none" && !channel.at("derivative_source").isNull())
                observable += "'";
        }
        if (measured) observable.clear();
        channels.push_back({names[k], observable, ""});
    }
    auto& record = source.record;
    record.channels = std::move(channels);
    record.origin = {};
    record.system = meta.at("system_configuration");
    record.stateSource.reset();
    record.origin.method = solve ? "solve" : method;
    record.origin.inputs.push_back(dataReference(source.path, "time_series"));
    // A state domain exists whenever a producing solve does, even if a channel was computed
    // numerically ("measured" provider) rather than as an analytic observable.
    if (solve && isStateRecord(meta)) record.stateSource = record.origin.inputs.front();
    else record.stateSource = stateSourceOf(source.path, meta);
}

c::TimeSeriesRecord loadTimeSeriesRecords(const std::vector<std::filesystem::path>& paths) {
    std::vector<c::TimeSeriesRecord> records;
    for (const auto& path : paths) {
        auto record = loadSource(path).record;
        record.inputs.reset(); record.inputsOnIntervals = false;  // the samples only
        records.push_back(std::move(record));
    }
    return c::joinTimeSeriesRecords(records);
}

SourceData joinedTimeSeries(const SourceData& full, const J& settings) {
    // Time series only: inputs and other side data are not part of the joined record.
    auto part = [](c::TimeSeriesRecord record) { record.inputs.reset(); record.inputsOnIntervals = false; return record; };
    std::vector<c::TimeSeriesRecord> parts{part(full.record)};
    for (const auto& path : settings.at("additional_time_series").array())
        parts.push_back(part(loadSource(std::filesystem::u8path(path.string())).record));
    SourceData view{full.path, {}, c::joinTimeSeriesRecords(parts)};
    auto meta = full.metadataJson.empty() ? J::Object{} : json::parse(full.metadataJson).object();
    J::Array names;
    for (const auto& channel : view.record.channels) names.emplace_back(channel.name);
    meta["coordinate_names"] = names;
    view.metadataJson = json::dump(J(meta));
    return view;
}

}  // namespace dynsyslab::workflow::postprocess_detail
