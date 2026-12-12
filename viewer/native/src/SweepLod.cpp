#include "SweepLod.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <list>
#include <map>
#include <mutex>
#include <stdexcept>
#include <tuple>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
namespace {
struct Node {
    SweepView box;
    SweepPoint representative;
    std::uint32_t first{}, count{}, left{}, right{};
};
constexpr std::size_t pageSize = 65536;
using PageKey = std::pair<std::uint64_t, std::uint64_t>;
struct Page {
    std::shared_ptr<const std::vector<char>> bytes;
    std::list<PageKey>::iterator age;
};
struct Pages {
    std::mutex mutex;
    std::map<PageKey, Page> entries;
    std::list<PageKey> recent;
    std::size_t bytes{};
};
Pages& pages() { static Pages value; return value; }
class Reader {
public:
    Reader(const std::filesystem::path& path, std::uint64_t id, SweepLodStats& stats)
        : id_(id), stats_(stats) {
#ifdef _WIN32
        const auto file = CreateFileW(path.c_str(), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
            nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (file != INVALID_HANDLE_VALUE) {
            LARGE_INTEGER size{};
            if (GetFileSizeEx(file, &size) && size.QuadPart > 0
                && size.QuadPart <= static_cast<long long>(mappedPages * pageSize)) {
                if (const auto mapping = CreateFileMappingW(file, nullptr, PAGE_READONLY, 0, 0, nullptr)) {
                    view_ = static_cast<const char*>(MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0));
                    size_ = static_cast<std::size_t>(size.QuadPart);
                    CloseHandle(mapping);
                }
            }
            CloseHandle(file);
        }
        if (view_) return;
#endif
        file_.open(path, std::ios::binary);
        if (!file_) throw std::runtime_error("Sweep display cache is unavailable");
    }
    ~Reader() {
#ifdef _WIN32
        if (view_) UnmapViewOfFile(view_);
#endif
    }
    template<class T> T at(std::uint64_t offset) {
        T result{};
#ifdef _WIN32
        if (view_) {
            if (offset > size_ || sizeof(T) > size_ - offset) throw std::runtime_error("Invalid sweep display cache offset");
            const auto first = offset / pageSize, last = (offset + sizeof(T) - 1) / pageSize;
            if (!used_[first]) touch(first);
            if (first != last && !used_[last]) touch(last);
            std::memcpy(&result, view_ + offset, sizeof(T));
            return result;
        }
#endif
        auto* destination = reinterpret_cast<char*>(&result);
        std::size_t remaining = sizeof(T);
        while (remaining) {
            const auto within = static_cast<std::size_t>(offset % pageSize);
            const auto& bytes = block(offset / pageSize);
            if (within >= bytes.size()) throw std::runtime_error("Invalid sweep display cache offset");
            const auto n = std::min(remaining, bytes.size() - within);
            std::memcpy(destination, bytes.data() + within, n);
            destination += n; offset += n; remaining -= n;
        }
        return result;
    }
private:
#ifdef _WIN32
    static constexpr std::size_t mappedPages = 128;
    const char* view_{};
    std::size_t size_{};
    std::array<bool, mappedPages> used_{};
    void touch(std::size_t page) {
        used_[page] = true;
        stats_.bytesRead += std::min(pageSize, size_ - page * pageSize);
    }
#endif
    struct Local { std::uint64_t page = UINT64_MAX; std::shared_ptr<const std::vector<char>> bytes; };
    std::array<Local, 2> local_{};
    std::size_t next_{};
    const std::vector<char>& block(std::uint64_t page) {
        for (const auto& local : local_) if (local.page == page) return *local.bytes;
        auto& cache = pages();
        std::lock_guard<std::mutex> guard(cache.mutex);
        const auto key = std::make_pair(id_, page);
        auto found = cache.entries.find(key);
        if (found == cache.entries.end()) {
            auto bytes = std::make_shared<std::vector<char>>(pageSize);
            file_.clear(); file_.seekg(static_cast<std::streamoff>(page * pageSize));
            file_.read(bytes->data(), pageSize);
            bytes->resize(static_cast<std::size_t>(file_.gcount()));
            if (bytes->empty()) throw std::runtime_error("Truncated sweep display cache");
            stats_.bytesRead += bytes->size();
            while (cache.bytes + bytes->size() > SweepLodTree::cacheBudget && !cache.entries.empty()) {
                const auto oldest = cache.entries.find(cache.recent.front());
                cache.bytes -= oldest->second.bytes->size();
                cache.entries.erase(oldest);
                cache.recent.pop_front();
            }
            cache.bytes += bytes->size();
            auto age = cache.recent.insert(cache.recent.end(), key);
            found = cache.entries.emplace(key, Page{std::move(bytes), age}).first;
        } else cache.recent.splice(cache.recent.end(), cache.recent, found->second.age);
        const auto& entry = found->second;
        auto& local = local_[next_++ % local_.size()]; local = {page, entry.bytes};
        return *local.bytes;
    }

    std::ifstream file_;
    std::uint64_t id_;
    SweepLodStats& stats_;
};
std::uint32_t build(std::vector<Node>& nodes, std::vector<SweepPoint>& points, std::uint32_t first, std::uint32_t count,
    double xScale = 0, double yScale = 0) {
    const auto index = static_cast<std::uint32_t>(nodes.size());
    Node node; node.first = first; node.count = count;
    const auto& seed = points[first]; node.box = {seed.x, seed.x, seed.y, seed.y};
    for (std::size_t i = first; i < std::size_t(first) + count; ++i) {
        node.box.x0 = std::min(node.box.x0, points[i].x); node.box.x1 = std::max(node.box.x1, points[i].x);
        node.box.y0 = std::min(node.box.y0, points[i].y); node.box.y1 = std::max(node.box.y1, points[i].y);
    }
    nodes.push_back(node);
    if (!xScale && !yScale) {
        xScale = node.box.x1 > node.box.x0 ? 1.0 / (node.box.x1 - node.box.x0) : 1;
        yScale = node.box.y1 > node.box.y0 ? 1.0 / (node.box.y1 - node.box.y0) : 1;
    }
    if (count > 8 && (node.box.x1 > node.box.x0 || node.box.y1 > node.box.y0)) {
        // Normalize the two units: a 1e-9 parameter interval must be as searchable as a
        // unit-width interval beside a state coordinate spanning several radians.
        const bool x = (node.box.x1 - node.box.x0) * xScale > (node.box.y1 - node.box.y0) * yScale;
        const auto middle = first + count / 2;
        std::nth_element(points.begin() + first, points.begin() + middle, points.begin() + first + count,
            [x](const auto& a, const auto& b) { return x ? a.x < b.x : a.y < b.y; });
        node.left = build(nodes, points, first, count / 2, xScale, yScale);
        node.right = build(nodes, points, middle, count - count / 2, xScale, yScale);
    }
    node.representative = points[first + count / 2];
    nodes[index] = node;
    return index;
}
void hash(std::uint64_t& value, std::uint64_t part) { value = (value ^ part) * 1099511628211ull; }
struct IndexHeader {
    std::uint64_t version{}, count{}, nodes{}, keyBytes{};
    SweepView bounds;
};
std::shared_ptr<void> pinIndex(const std::filesystem::path& path) {
#ifdef _WIN32
    // The cache pruner may run in another Viewer. Deny deletion while any active
    // plot refers to the index, but allow readers and last-use timestamp updates.
    const auto handle = CreateFileW(path.c_str(), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE,
        nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (handle != INVALID_HANDLE_VALUE) return {handle, [](void* value) { CloseHandle(value); }};
    return {};
#else
    return std::make_shared<std::ifstream>(path, std::ios::binary);
#endif
}
constexpr std::uint64_t indexVersion = 1;
constexpr std::uint64_t diskBudget = 12ull * 1024 * 1024 * 1024;
constexpr const char* scratchPrefix = "sweep-lod-v2-";

void pruneOrphanIndexes(const std::filesystem::path& root) {
#ifdef _WIN32
    const auto cutoff = std::filesystem::file_time_type::clock::now() - std::chrono::hours(1);
    std::error_code error;
    for (std::filesystem::directory_iterator it(root, error), end; !error && it != end; it.increment(error)) {
        if (it->path().filename().u8string().rfind(scratchPrefix, 0) != 0 || it->path().extension() != ".bin") continue;
        if (it->last_write_time(error) < cutoff && !error) std::filesystem::remove(it->path(), error);
        error.clear();
    }
#else
    (void)root;
#endif
}

struct DiskCache {
    std::filesystem::path folder;
    std::uint64_t bytes{};
    explicit DiskCache(const std::filesystem::path& root) : folder(root / "sweep-index-v1") {
        pruneOrphanIndexes(root);
        std::error_code error;
        std::filesystem::create_directories(folder, error);
        using Entry = std::tuple<std::filesystem::file_time_type, std::filesystem::path, std::uint64_t>;
        std::vector<Entry> entries;
        for (std::filesystem::directory_iterator it(folder, error), end; !error && it != end; it.increment(error)) {
            if (it->path().extension() != ".bin") continue;
            const auto size = it->file_size(error); if (error) { error.clear(); continue; }
            const auto time = it->last_write_time(error); if (error) { error.clear(); continue; }
            bytes += size;
            entries.emplace_back(time, it->path(), size);
        }
        std::sort(entries.begin(), entries.end());
        const auto expire = std::filesystem::file_time_type::clock::now() - std::chrono::hours(24 * 30);
        for (const auto& [time, path, size] : entries) {
            if (time >= expire && bytes <= diskBudget) break;
            if (std::filesystem::remove(path, error)) bytes -= size;
            error.clear();
        }
    }
    std::filesystem::path file(const std::string& identity) const {
        auto value = std::uint64_t{1469598103934665603ull};
        for (unsigned char ch : identity) hash(value, ch);
        return folder / (std::to_string(value) + ".bin");
    }
};

} // namespace

double SweepProjection::x(double parameter) const {
    if (!logarithmic) return parameter;
    const double d = parameter - accumulation;
    return d == 0 ? 0 : std::copysign(std::max(0.0, std::log10(std::abs(d)) + 7.0), d);
}

double sweepWrappedValue(double value, double first, double period) {
    if (!(period > 0) || (value >= first && value < first + period)) return value;
    const double offset = std::fmod(value - first, period);
    return first + (offset < 0 ? offset + period : offset);
}

struct SweepLodTree::Deferred {
    std::string identity;
    std::function<std::vector<SweepPoint>()> load;
    std::once_flag once;
    std::shared_ptr<const SweepLodTree> tree;
};

std::shared_ptr<const SweepLodTree> SweepLodTree::defer(std::string identity, std::uint64_t count,
    SweepView bounds, std::function<std::vector<SweepPoint>()> load) {
    auto tree = std::shared_ptr<SweepLodTree>(new SweepLodTree);
    tree->count_ = count;
    tree->bounds_ = bounds;
    for (const unsigned char byte : identity) hash(tree->signature_, byte);
    tree->deferred_ = std::make_unique<Deferred>();
    tree->deferred_->identity = std::move(identity);
    tree->deferred_->load = std::move(load);
    return tree;
}

std::shared_ptr<const SweepLodTree> SweepLodTree::acquire(const std::string& identity,
    const std::function<std::vector<SweepPoint>()>& load, bool persistent) {
    static std::mutex mutex;
    static std::map<std::string, std::weak_ptr<const SweepLodTree>> known;
    static std::atomic<std::uint64_t> serial{0};
    {
        std::lock_guard<std::mutex> guard(mutex);
        if (const auto found = known.find(identity); found != known.end())
            if (auto tree = found->second.lock()) return tree;
        if (known.size() > 8192) for (auto i = known.begin(); i != known.end();)
            i = i->second.expired() ? known.erase(i) : std::next(i);
    }
    const auto folder = std::filesystem::temp_directory_path() / "viewer_compute_archive";
    auto tree = std::shared_ptr<SweepLodTree>(new SweepLodTree);
    tree->id_ = ++serial;
    for (const unsigned char byte : identity) hash(tree->signature_, byte);
    DiskCache* disk = nullptr;
    std::filesystem::path cached;
    if (persistent) {
        static DiskCache cache(folder);
        disk = &cache;
        cached = cache.file(identity);
        auto pin = pinIndex(cached);
        std::ifstream file(cached, std::ios::binary);
        IndexHeader header{};
        if (file.read(reinterpret_cast<char*>(&header), sizeof(header)) && header.version == indexVersion
            && header.keyBytes == identity.size() && header.count <= UINT32_MAX && header.nodes <= UINT32_MAX
            && (header.count == 0) == (header.nodes == 0)) {
            std::string key(identity.size(), '\0');
            const auto offset = sizeof(header) + key.size();
            std::error_code error;
            const auto bytes = std::filesystem::file_size(cached, error);
            if (pin && !error && bytes == offset + header.nodes * sizeof(Node) + header.count * sizeof(SweepPoint)
                && file.read(key.data(), key.size()) && key == identity) {
                tree->cachePin_ = std::move(pin);
                tree->path_ = cached;
                tree->persistent_ = true;
                tree->count_ = header.count;
                tree->nodes_ = header.nodes;
                tree->bounds_ = header.bounds;
                tree->dataOffset_ = offset;
                const auto now = std::filesystem::file_time_type::clock::now();
                const auto lastUsed = std::filesystem::last_write_time(cached, error);
                if (!error && now - lastUsed > std::chrono::hours(24))
                    std::filesystem::last_write_time(cached, now, error);
                std::lock_guard<std::mutex> guard(mutex);
                known[identity] = tree;
                return tree;
            }
        }
    }
    auto points = load();
    points.erase(std::remove_if(points.begin(), points.end(), [](const auto& p) {
        return !std::isfinite(p.x) || !std::isfinite(p.y);
    }), points.end());
    if (points.size() > UINT32_MAX) throw std::runtime_error("Sweep display chunk exceeds index capacity");
    tree->count_ = points.size();
    std::vector<Node> nodes;
    if (!points.empty()) { build(nodes, points, 0, static_cast<std::uint32_t>(points.size())); tree->bounds_ = nodes[0].box; }
    tree->nodes_ = nodes.size();
    std::filesystem::create_directories(folder);
    // Unique per process invocation without relying on archive identities or credential paths.
    tree->path_ = folder / (std::string(scratchPrefix) + std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count())
        + "-" + std::to_string(tree->id_) + ".bin");
    std::ofstream file(tree->path_, std::ios::binary | std::ios::trunc);
    const IndexHeader header{indexVersion, tree->count_, tree->nodes_, identity.size(), tree->bounds_};
    file.write(reinterpret_cast<const char*>(&header), sizeof(header));
    file.write(identity.data(), static_cast<std::streamsize>(identity.size()));
    tree->dataOffset_ = sizeof(header) + identity.size();
    file.write(reinterpret_cast<const char*>(nodes.data()), static_cast<std::streamsize>(nodes.size() * sizeof(Node)));
    file.write(reinterpret_cast<const char*>(points.data()), static_cast<std::streamsize>(points.size() * sizeof(SweepPoint)));
    file.close();
    if (!file) throw std::runtime_error("Cannot write sweep display cache");
    const auto bytes = tree->dataOffset_ + tree->nodes_ * sizeof(Node) + tree->count_ * sizeof(SweepPoint);
    std::lock_guard<std::mutex> guard(mutex);
    if (disk && bytes <= diskBudget - std::min(diskBudget, disk->bytes)) {
        std::error_code error;
        if (!std::filesystem::exists(cached, error)) {
            std::filesystem::rename(tree->path_, cached, error);
            if (!error) {
                tree->cachePin_ = pinIndex(cached);
                tree->path_ = std::move(cached);
                tree->persistent_ = true;
                disk->bytes += bytes;
            }
        }
    }
    if (!tree->persistent_) tree->cachePin_ = pinIndex(tree->path_);
    known[identity] = tree;
    return tree;
}

SweepLodTree::~SweepLodTree() {
    cachePin_.reset();
    std::error_code error;
    if (!persistent_ && !path_.empty()) std::filesystem::remove(path_, error);
}
std::size_t SweepLodTree::residentBytes() {
    auto& cache = pages(); std::lock_guard<std::mutex> guard(cache.mutex); return cache.bytes;
}
bool SweepLodTree::visit(const SweepProjection& p,
    const std::function<void(const SweepPoint&, std::uint64_t)>& emit,
    const std::function<bool()>& cancelled, SweepLodStats& stats) const {
    if (!count_) return true;
    const auto& v = p.view;
    const double sx = p.width / (v.x1 - v.x0), sy = p.height / (v.y1 - v.y0);
    if (!(sx > 0 && sy > 0 && std::isfinite(sx) && std::isfinite(sy))) return true;
    if (p.x(bounds_.x1) < v.x0 || p.x(bounds_.x0) > v.x1 || bounds_.y1 < v.y0 || bounds_.y0 > v.y1) return true;
    if (deferred_) {
        if (cancelled && cancelled()) return false;
        auto& index = *deferred_;
        std::call_once(index.once, [&] {
            index.tree = acquire(index.identity, index.load, true);
            index.load = {};
        });
        return index.tree->visit(p, emit, cancelled, stats);
    }
    Reader reader(path_, id_, stats);
    std::vector<std::uint32_t> pending{0};
    while (!pending.empty()) {
        if (cancelled && cancelled()) return false;
        const auto index = pending.back(); pending.pop_back();
        const auto node = reader.at<Node>(dataOffset_ + std::uint64_t(index) * sizeof(Node)); ++stats.nodes;
        const auto& b = node.box;
        const double x0 = p.x(b.x0), x1 = p.x(b.x1);
        if (x1 < v.x0 || x0 > v.x1 || b.y1 < v.y0 || b.y0 > v.y1) continue;
        const bool inside = x0 >= v.x0 && x1 <= v.x1 && b.y0 >= v.y0 && b.y1 <= v.y1;
        // The representative is an original sample, within the display tolerance.
        if (inside && (x1 - x0) * sx <= p.detailPixels && (b.y1 - b.y0) * sy <= p.detailPixels) {
            emit(node.representative, node.count); ++stats.aggregates; continue;
        }
        if (node.left) { pending.push_back(node.right); pending.push_back(node.left); continue; }
        for (std::uint64_t i = node.first; i < std::uint64_t(node.first) + node.count; ++i) {
            if ((i & 63) == 0 && cancelled && cancelled()) return false;
            const auto point = reader.at<SweepPoint>(dataOffset_ + nodes_ * sizeof(Node) + i * sizeof(SweepPoint)); ++stats.samples;
            const double x = p.x(point.x);
            if (x >= v.x0 && x <= v.x1 && point.y >= v.y0 && point.y <= v.y1) emit(point, 1);
        }
    }
    return true;
}

bool SweepLodData::Part::visit(const SweepProjection& p, const SweepPointSink& emit,
    const std::function<bool()>& cancelled, SweepLodStats& stats) const {
    const auto scan = [&](const SweepProjection& projection, const SweepPointSink& sink) {
        return tree ? tree->visit(projection, sink, cancelled, stats) : samples->visit(projection, sink, cancelled);
    };
    if (!(p.valuePeriod > 0)) return scan(p, emit);
    // Open a periodic viewport in canonical index coordinates, retaining the
    // full viewport scale in every copy so detail is uniform at the seam.
    const double half = p.valuePeriod / 2;
    const double first = p.valuePeriod * std::floor((p.view.y0 + half) / p.valuePeriod);
    for (const double shift : {first, first + p.valuePeriod}) {
        if (shift - half >= p.view.y1) break;
        auto projection = p;
        projection.view.y0 -= shift;
        projection.view.y1 -= shift;
        projection.valuePeriod = 0;
        if (!scan(projection, [&](SweepPoint point, std::uint64_t count) {
            point.y += shift;
            if (point.y >= p.view.y0 && point.y < p.view.y1) emit(point, count);
        })) return false;
    }
    return true;
}

void SweepLodData::add(Part part) {
    if ((!part.tree && !part.samples) || !part.count()) return;
    const auto box = part.bounds();
    if (!count) bounds = box;
    else { bounds.x0 = std::min(bounds.x0, box.x0); bounds.x1 = std::max(bounds.x1, box.x1);
        bounds.y0 = std::min(bounds.y0, box.y0); bounds.y1 = std::max(bounds.y1, box.y1); }
    count += part.count();
    if (!part.geometrySignature) part.geometrySignature = part.tree ? part.tree->signature() : part.signature;
    part.signature = part.geometrySignature;
    for (const auto& style : part.styles) {
        for (const auto c : style.category) hash(part.signature, c);
        hash(part.signature, style.addressBase);
        hash(part.signature, style.bands);
        hash(part.signature, style.shift);
    }
    hash(revision, part.signature);
    parts.push_back(std::move(part));
}
} // namespace dsl
