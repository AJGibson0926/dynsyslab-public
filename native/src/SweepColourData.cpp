#include "dynsyslab/core/SweepColourData.hpp"

#include "SidecarPack.hpp"

#include <algorithm>
#include <chrono>
#include <cstring>
#include <fstream>
#include <numeric>
#include <system_error>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dynsyslab::core {
namespace fs = std::filesystem;

// ---- label index -----------------------------------------------------------------------------------------------------

IndexedSweepLabels::IndexedSweepLabels(SweepOrbitLabels data) : labels(std::move(data)) {
    const auto& rows = labels.orbits;
    std::size_t row = 0;
    for (; row < rows.size() && rows[row].row == row; ++row) {}
    if (row == rows.size()) return;  // native sidecars store each row in orbit order
    sparseRows.resize(rows.size());
    std::iota(sparseRows.begin(), sparseRows.end(), std::size_t{});
    std::stable_sort(sparseRows.begin(), sparseRows.end(),
                     [&](std::size_t a, std::size_t b) { return rows[a].row < rows[b].row; });
}

const SweepOrbitLabel* IndexedSweepLabels::find(std::size_t row) const {
    const auto& rows = labels.orbits;
    if (sparseRows.empty()) return row < rows.size() ? &rows[row] : nullptr;
    const auto match = std::lower_bound(sparseRows.begin(), sparseRows.end(), row,
        [&](std::size_t index, std::size_t value) { return rows[index].row < value; });
    return match != sparseRows.end() && rows[*match].row == row ? &rows[*match] : nullptr;
}

namespace {
void encodeLabels(ByteWriter& out, const IndexedSweepLabels& data) {
    const auto& labels = data.labels;
    out.text(labels.source); out.value(std::uint64_t(labels.dimension)); out.counts(labels.angles); out.value(labels.seconds);
    out.value(std::uint64_t(labels.orbits.size()));
    for (const auto& o : labels.orbits) {
        out.value(std::uint64_t(o.row)); out.value(o.coordinate); out.value(std::uint64_t(o.period)); out.value(std::uint64_t(o.bands));
        out.numbers(o.centroids); out.value(o.diameter); out.text(o.resonance);
        for (const double v : {o.multiplierReal, o.multiplierImag, o.exponent, o.meanAngle, o.angleSpan, o.winding, o.mirrorDistance}) out.value(v);
        out.text(o.error); out.counts(o.radices); out.value(std::uint8_t(o.hasRadices)); out.value(std::int64_t(o.start));
    }
}

IndexedSweepLabels decodeLabels(ByteReader& in) {
    SweepOrbitLabels labels;
    labels.source = in.text(); labels.dimension = std::size_t(in.value<std::uint64_t>()); labels.angles = in.counts(); labels.seconds = in.value<double>();
    const auto count = in.value<std::uint64_t>();
    in.need(count);     // an orbit takes far more than a byte
    labels.orbits.resize(std::size_t(count));
    for (auto& o : labels.orbits) {
        o.row = std::size_t(in.value<std::uint64_t>()); o.coordinate = in.value<double>();
        o.period = std::size_t(in.value<std::uint64_t>()); o.bands = std::size_t(in.value<std::uint64_t>());
        o.centroids = in.numbers(); o.diameter = in.value<double>(); o.resonance = in.text();
        for (double* v : {&o.multiplierReal, &o.multiplierImag, &o.exponent, &o.meanAngle, &o.angleSpan, &o.winding, &o.mirrorDistance}) *v = in.value<double>();
        o.error = in.text(); o.radices = in.counts(); o.hasRadices = in.value<std::uint8_t>() != 0; o.start = long(in.value<std::int64_t>());
    }
    return IndexedSweepLabels(std::move(labels));
}

void encodeErgodic(ByteWriter& out, const SweepErgodic& data) {
    out.text(data.source); out.numbers(data.box.lower); out.numbers(data.box.upper); out.value(std::uint64_t(data.maxWave));
    out.value(std::uint64_t(data.orbits.size()));
    for (const auto& o : data.orbits) {
        out.value(std::uint64_t(o.row)); out.value(o.coordinate); out.value(std::uint64_t(o.averages.samples)); out.value(o.averages.error);
        out.value(std::uint64_t(o.averages.coefficients.size()));
        for (const auto& a : o.averages.coefficients) { out.value(a.real()); out.value(a.imag()); }
    }
}

SweepErgodic decodeErgodic(ByteReader& in) {
    SweepErgodic data;
    data.source = in.text(); data.box.lower = in.numbers(); data.box.upper = in.numbers(); data.maxWave = std::size_t(in.value<std::uint64_t>());
    const auto count = in.value<std::uint64_t>();
    in.need(count);
    data.orbits.resize(std::size_t(count));
    for (auto& o : data.orbits) {
        o.row = std::size_t(in.value<std::uint64_t>()); o.coordinate = in.value<double>();
        o.averages.samples = std::size_t(in.value<std::uint64_t>()); o.averages.error = in.value<double>();
        const auto n = in.value<std::uint64_t>();
        in.need(n);
        o.averages.coefficients.resize(std::size_t(n));
        for (auto& a : o.averages.coefficients) { const double re = in.value<double>(); a = {re, in.value<double>()}; }
    }
    return data;
}
}  // namespace

namespace {
SidecarStore<IndexedSweepLabels>& labelStore() {
    static SidecarStore<IndexedSweepLabels> store({"labels", sweepLabelsPath, [](const fs::path& path) -> std::optional<IndexedSweepLabels> {
        auto labels = readSweepLabels(path);
        if (!labels) return {};
        return IndexedSweepLabels(std::move(*labels));
    }, encodeLabels, decodeLabels});
    return store;
}
SidecarStore<SweepErgodic>& ergodicStore() {
    static SidecarStore<SweepErgodic> store({"ergodic", sweepErgodicPath, readSweepErgodic, encodeErgodic, decodeErgodic});
    return store;
}
}  // namespace

void releaseSweepSidecars() {
    labelStore().release();
    ergodicStore().release();
}

SweepLabelIndex loadSweepLabelIndex(const fs::path& root, const std::vector<SweepOrbitRef>& orbits) {
    SweepLabelIndex sidecars;
    for (const auto& orbit : orbits) sidecars.try_emplace(orbit.key);
    labelStore().load(root, sidecars);
    return sidecars;
}

SweepErgodicIndex loadSweepErgodicIndex(const fs::path& root, const std::vector<SweepOrbitRef>& orbits) {
    SweepErgodicIndex sidecars;
    for (const auto& orbit : orbits) sidecars.try_emplace(orbit.key);
    ergodicStore().load(root, sidecars);
    return sidecars;
}

// ---- display cache ---------------------------------------------------------------------------------------------------

namespace {
constexpr std::uint64_t kSeed = 1469598103934665603ull, kPrime = 1099511628211ull;

void mix(std::uint64_t& hash, const void* data, std::size_t bytes) {
    const auto* p = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < bytes; ++i) hash = (hash ^ p[i]) * kPrime;
}
template <class T> void mix(std::uint64_t& hash, const T& value) { mix(hash, &value, sizeof(T)); }

void put(std::ostream& out, std::uint64_t v) { out.write(reinterpret_cast<const char*>(&v), sizeof(v)); }
void put(std::ostream& out, const std::string& s) { put(out, s.size()); out.write(s.data(), std::streamsize(s.size())); }
bool get(std::istream& in, std::uint64_t& v) { return bool(in.read(reinterpret_cast<char*>(&v), sizeof(v))); }
bool get(std::istream& in, std::string& s) {
    std::uint64_t n{};
    if (!get(in, n) || n > (1u << 26)) return false;
    s.resize(n);
    return bool(in.read(s.data(), std::streamsize(n)));
}
void putStrings(std::ostream& out, const std::vector<std::string>& v) { put(out, v.size()); for (const auto& s : v) put(out, s); }
bool getStrings(std::istream& in, std::vector<std::string>& v) {
    std::uint64_t n{};
    if (!get(in, n) || n > (1u << 24)) return false;
    v.resize(n);
    for (auto& s : v) if (!get(in, s)) return false;
    return true;
}
}  // namespace

fs::path sweepViewerCacheFolder() {
    auto base = fs::temp_directory_path() / "viewer_compute_archive";
#ifdef _WIN32
    wchar_t local[MAX_PATH];
    const auto size = GetEnvironmentVariableW(L"LOCALAPPDATA", local, MAX_PATH);
    if (size && size < MAX_PATH) base = fs::path(local) / L"DynSysLab" / L"Viewer";
#endif
    return base / "sweep-colours-v1";
}

namespace {
fs::path cacheFolder() { return sweepViewerCacheFolder(); }
std::string idOf(const std::string& text) {
    std::uint64_t id = kSeed;
    mix(id, text.data(), text.size());
    return std::to_string(id);
}
}  // namespace

fs::path sweepColourCachePath(const fs::path& root, std::uint64_t signature) {
    return cacheFolder() / (idOf(root.generic_u8string()) + "-" + std::to_string(signature) + ".bin");
}

std::uint64_t sweepOrbitId(const SweepOrbitRef& orbit) {
    std::uint64_t hash = kSeed;
    mix(hash, orbit.key.data(), orbit.key.size());
    mix(hash, orbit.row);
    return hash;
}

std::uint64_t sweepColourSignature(const fs::path& root, const std::vector<SweepOrbitRef>& orbits) {
    std::uint64_t hash = kSeed;
    mix(hash, kSweepColourDataVersion);
    mix(hash, orbits.size());
    for (const auto& orbit : orbits) {
        mix(hash, orbit.key.data(), orbit.key.size());
        mix(hash, orbit.row);
        mix(hash, orbit.chain.data(), orbit.chain.size());
        mix(hash, orbit.coordinate);
    }
    std::error_code error;
    for (const auto* folder : {L"sweep_labels", L"sweep_ergodic"}) {
        const auto stamp = fs::last_write_time(root / folder, error);
        mix(hash, error ? std::int64_t{-1} : std::int64_t(stamp.time_since_epoch().count()));
    }
    return hash;
}

namespace {
bool getMode(std::istream& in, SweepColourMode& m) {
    std::uint64_t legends{}, keys{};
    if (!get(in, m.name) || !getStrings(in, m.labels) || !getStrings(in, m.colors) || !get(in, legends) || legends > (1u << 24)) return false;
    m.legend.resize(legends);
    for (auto& l : m.legend) { std::uint64_t v; if (!get(in, v)) return false; l = v; }
    if (!get(in, keys) || keys > (1u << 16)) return false;
    m.key.resize(keys);
    for (auto& k : m.key) if (!getStrings(in, k.colors) || !get(in, k.text)) return false;
    return true;
}

void putMode(std::ostream& out, const SweepColourMode& m) {
    put(out, m.name); putStrings(out, m.labels); putStrings(out, m.colors);
    put(out, m.legend.size());
    for (const auto l : m.legend) put(out, l);
    put(out, m.key.size());
    for (const auto& k : m.key) { putStrings(out, k.colors); put(out, k.text); }
}

bool getSnapshot(std::istream& in, SweepColourSnapshot& out) {
    std::uint64_t count{}, modes{};
    if (!get(in, count) || count > (1ull << 28)) return false;
    out.colours.resize(count);
    for (auto& c : out.colours) {
        std::uint64_t bands, shift, base, flags, cats, lambda;
        if (!get(in, bands) || !get(in, shift) || !get(in, base) || !get(in, flags) || !get(in, cats) || !get(in, lambda)) return false;
        const auto bits = static_cast<std::uint32_t>(lambda);
        std::memcpy(&c.lambda, &bits, sizeof(bits));
        c.bands = bands; c.shift = shift; c.addressBase = base; c.labelled = flags & 1;
        c.band = std::uint16_t(cats); c.resonance = std::uint16_t(cats >> 16); c.attractor = std::uint16_t(cats >> 32);
        c.ergodic = std::uint16_t(cats >> 48);
    }
    if (!get(in, modes) || modes > 16) return false;
    out.modes.resize(modes);
    for (auto& m : out.modes) if (!getMode(in, m)) return false;
    return true;
}

void putSnapshot(std::ostream& out, const SweepColourSnapshot& snapshot) {
    put(out, snapshot.colours.size());
    for (const auto& c : snapshot.colours) {
        put(out, c.bands); put(out, c.shift); put(out, c.addressBase); put(out, c.labelled ? 1 : 0);
        put(out, std::uint64_t(c.band) | std::uint64_t(c.resonance) << 16 | std::uint64_t(c.attractor) << 32 | std::uint64_t(c.ergodic) << 48);
        std::uint32_t bits{};
        std::memcpy(&bits, &c.lambda, sizeof(bits));
        put(out, std::uint64_t(bits));
    }
    put(out, snapshot.modes.size());
    for (const auto& m : snapshot.modes) putMode(out, m);
}

// A cache file is the data version, a tag, the body, and the tag again: written last, so an interrupted write never reads back.
template <class Body> bool readTagged(const fs::path& path, std::uint64_t tag, Body body) noexcept {
    try {
        std::ifstream in(path, std::ios::binary);
        std::uint64_t version{}, first{}, last{};
        return get(in, version) && version == kSweepColourDataVersion && get(in, first) && first == tag && body(in)
            && get(in, last) && last == tag;
    } catch (...) { return false; }
}

template <class Body> bool writeTagged(const fs::path& path, std::uint64_t tag, Body body) noexcept {
    fs::path temporary;
    try {
        fs::create_directories(path.parent_path());
        temporary = path;
        temporary += "." + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()) + ".tmp";
        bool written = false;
        {
            std::ofstream out(temporary, std::ios::binary);
            put(out, kSweepColourDataVersion);
            put(out, tag);
            body(out);
            put(out, tag);
            out.close();
            written = bool(out);
        }
        if (written) {
#ifdef _WIN32
            if (MoveFileExW(temporary.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING)) return true;
#else
            fs::rename(temporary, path);
            return true;
#endif
        }
    } catch (...) {}
    if (!temporary.empty()) { std::error_code ignored; fs::remove(temporary, ignored); }
    return false;
}

constexpr std::uint64_t kSummaryTag = 0x72616d6d75'5331ull;
constexpr std::uint64_t kLatestTag = 0x7473657461'4c31ull, kFirstFrameTag = 0x656d617246'3131ull;
fs::path viewPath(const char* kind, const std::string& view) { return cacheFolder() / (std::string(kind) + idOf(view) + ".bin"); }

// A snapshot answers one state of a growing archive: only the newest few are ever read again.
void pruneSnapshots(const fs::path& kept) noexcept {
    try {
        const auto name = kept.filename().string();
        const auto prefix = name.substr(0, name.find('-') + 1);
        std::vector<std::pair<fs::file_time_type, fs::path>> files;
        for (const auto& entry : fs::directory_iterator(kept.parent_path()))
            if (const auto other = entry.path().filename().string(); other.rfind(prefix, 0) == 0 && entry.path().extension() == ".bin")
                files.push_back({entry.last_write_time(), entry.path()});
        std::sort(files.begin(), files.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        std::error_code ignored;
        for (std::size_t i = 3; i < files.size(); ++i) if (files[i].second != kept) fs::remove(files[i].second, ignored);
    } catch (...) {}
}
}  // namespace

bool readSweepColourCache(const fs::path& root, std::uint64_t signature, SweepColourSnapshot& out) noexcept {
    SweepColourSnapshot read;
    if (!readTagged(sweepColourCachePath(root, signature), signature, [&](std::istream& in) { return getSnapshot(in, read); })) return false;
    out = std::move(read);
    return true;
}

void writeSweepColourCache(const fs::path& root, std::uint64_t signature, const SweepColourSnapshot& snapshot) noexcept {
    const auto path = sweepColourCachePath(root, signature);
    if (writeTagged(path, signature, [&](std::ostream& out) { putSnapshot(out, snapshot); })) pruneSnapshots(path);
}

bool readSweepChunkSummaries(const std::string& view, std::vector<SweepChunkSummary>& out) noexcept {
    std::vector<SweepChunkSummary> read;
    const auto numbers = [](std::istream& in, std::vector<double>& values, std::uint64_t count) {
        values.resize(count);
        return bool(in.read(reinterpret_cast<char*>(values.data()), std::streamsize(count * sizeof(double))));
    };
    const auto body = [&](std::istream& in) {
        std::string name;
        std::uint64_t count{};
        if (!get(in, name) || name != view || !get(in, count) || count > (1u << 24)) return false;
        for (std::uint64_t i = 0; i < count; ++i) {
            SweepChunkSummary item;
            auto record = std::make_shared<SweepChunkRecord>();
            std::uint64_t points{}, axes{}, dimension{}, orbits{}, settings{};
            if (!get(in, item.identity) || !get(in, record->sweepId) || !get(in, points) || !get(in, axes) || !get(in, dimension)
                || !get(in, orbits) || !get(in, settings) || !axes || axes > 64 || orbits > (1u << 24)) return false;
            record->pointCount = points; record->axisCount = axes; record->dimension = dimension;
            if (settings) {
                std::vector<double> values;
                if (!numbers(in, values, 2)) return false;
                record->metadata = json::Value::Object{{"value_component", values[0]}, {"wrap_period", values[1]}};
            }
            if (!numbers(in, record->orbitCoordinates, orbits * axes) || !numbers(in, record->orbitPoints, orbits)
                || !numbers(in, record->orbitStarts, orbits) || !numbers(in, record->sampleCounts, orbits)) return false;
            item.record = std::move(record);
            read.push_back(std::move(item));
        }
        return true;
    };
    if (!readTagged(viewPath("headers-", view), kSummaryTag, body)) return false;
    out = std::move(read);
    return true;
}

void writeSweepChunkSummaries(const std::string& view, const std::vector<SweepChunkSummary>& summaries) noexcept {
    for (const auto& item : summaries) {
        const auto& r = *item.record;
        if (r.orbitCoordinates.size() != r.orbitCount() * r.axisCount || r.orbitStarts.size() != r.orbitCount()
            || r.sampleCounts.size() != r.orbitCount()) return;
    }
    (void)writeTagged(viewPath("headers-", view), kSummaryTag, [&](std::ostream& out) {
        const auto numbers = [&](const std::vector<double>& values) {
            out.write(reinterpret_cast<const char*>(values.data()), std::streamsize(values.size() * sizeof(double)));
        };
        put(out, view);
        put(out, summaries.size());
        for (const auto& item : summaries) {
            const auto& r = *item.record;
            const bool settings = std::holds_alternative<json::Value::Object>(r.metadata.storage())
                && std::holds_alternative<double>(r.metadata.at("value_component").storage())
                && std::holds_alternative<double>(r.metadata.at("wrap_period").storage());
            put(out, item.identity); put(out, r.sweepId); put(out, r.pointCount); put(out, r.axisCount); put(out, r.dimension);
            put(out, r.orbitCount()); put(out, settings ? 1 : 0);
            if (settings) numbers({r.metadata.at("value_component").number(), r.metadata.at("wrap_period").number()});
            numbers(r.orbitCoordinates); numbers(r.orbitPoints); numbers(r.orbitStarts); numbers(r.sampleCounts);
        }
    });
}

bool readSweepColourLatest(const std::string& view, SweepColourLatest& out) noexcept {
    SweepColourLatest read;
    const auto body = [&](std::istream& in) {
        std::string name;
        if (!get(in, name) || name != view || !getSnapshot(in, read.snapshot)) return false;
        read.orbits.resize(read.snapshot.colours.size());
        read.coordinates.resize(read.snapshot.colours.size());
        const auto bytes = std::streamsize(read.orbits.size() * 8);
        return bool(in.read(reinterpret_cast<char*>(read.orbits.data()), bytes))
            && bool(in.read(reinterpret_cast<char*>(read.coordinates.data()), bytes));
    };
    if (!readTagged(viewPath("latest-", view), kLatestTag, body)) return false;
    out = std::move(read);
    return true;
}

void writeSweepColourLatest(const std::string& view, const SweepColourLatest& latest) noexcept {
    const auto count = latest.snapshot.colours.size();
    if (latest.orbits.size() != count || latest.coordinates.size() != count) return;
    (void)writeTagged(viewPath("latest-", view), kLatestTag, [&](std::ostream& out) {
        put(out, view);
        putSnapshot(out, latest.snapshot);
        out.write(reinterpret_cast<const char*>(latest.orbits.data()), std::streamsize(count * 8));
        out.write(reinterpret_cast<const char*>(latest.coordinates.data()), std::streamsize(count * 8));
    });
}

bool readSweepFirstFrame(const std::string& view, SweepFirstFrame& out) noexcept {
    SweepFirstFrame read;
    std::string name;
    if (!readTagged(viewPath("first-", view), kFirstFrameTag, [&](std::istream& in) {
            return get(in, name) && name == view && getMode(in, read.sweeps) && getStrings(in, read.curveSweeps); })) return false;
    out = std::move(read);
    return true;
}

void writeSweepFirstFrame(const std::string& view, const SweepFirstFrame& frame) noexcept {
    (void)writeTagged(viewPath("first-", view), kFirstFrameTag, [&](std::ostream& out) {
        put(out, view); putMode(out, frame.sweeps); putStrings(out, frame.curveSweeps); });
}

}  // namespace dynsyslab::core
