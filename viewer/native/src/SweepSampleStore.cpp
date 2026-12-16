// The disposable cache behind SweepSamples: append-only segment files, mapped into memory.
//
// A segment is a run of entries {header, 32-bit plane, 16-bit plane}, each a multiple of 64 bytes. The header names the
// chunk by a 128-bit hash of its identity (path, size, time or digest, component, period, rows) and is complete once its
// checksum is set, which happens last; an entry cut short by a crash is skipped and an entry that fails its checksum is
// converted again. The process that writes a segment holds it open for writing, so a second Viewer starts its own.
#include "SweepSamples.hpp"
#include <algorithm>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <unordered_map>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dsl {
#ifdef _WIN32
namespace {
namespace fs = std::filesystem;
constexpr std::uint64_t kMagic = 0x31534c4f43504c53ull;        // "SLPCOLS1"
constexpr std::uint64_t kSegment = 256ull << 20;
constexpr std::uint64_t kBudget = 6ull << 30;                  // all segments
constexpr std::uint64_t kSpare = 4ull << 30;                   // disk space always left free
struct Header {
    std::uint64_t magic, bytes, count, keyA, keyB, checksum;   // checksum: 0 while the entry is being written
    double y0, range;
    std::uint64_t missing, reserved[7];
};
static_assert(sizeof(Header) == 128);

struct Key {
    std::uint64_t a{}, b{};
    bool operator==(const Key& o) const { return a == o.a && b == o.b; }
};
struct KeyHash { std::size_t operator()(const Key& k) const { return static_cast<std::size_t>(k.a); } };
Key keyOf(const std::string& identity) {
    Key key{1469598103934665603ull, 0x9e3779b97f4a7c15ull};
    for (const unsigned char byte : identity) {
        key.a = (key.a ^ byte) * 1099511628211ull;
        key.b = (key.b + byte) * 0xbf58476d1ce4e5b9ull;
        key.b ^= key.b >> 29;
    }
    return key;
}
std::uint64_t checksum(const unsigned char* data, std::uint64_t bytes) {
    std::uint64_t sum[4] = {1, 2, 3, 4};
    for (std::uint64_t i = 0; i + 32 <= bytes; i += 32) {
        std::uint64_t word[4];
        std::memcpy(word, data + i, 32);
        for (int k = 0; k < 4; ++k) sum[k] = (sum[k] ^ word[k]) * 0x9e3779b97f4a7c15ull;
    }
    return (sum[0] ^ (sum[1] >> 7) ^ (sum[2] << 9) ^ (sum[3] >> 13)) | 1;
}

struct Segment {
    fs::path path;
    HANDLE file{INVALID_HANDLE_VALUE}, mapping{};
    unsigned char* base{};
    std::uint64_t used{};
    ~Segment() {
        if (base) UnmapViewOfFile(base);
        if (mapping) CloseHandle(mapping);
        if (file != INVALID_HANDLE_VALUE) CloseHandle(file);
    }
    // Writing needs the file to itself among writers; readers come along whether or not a writer exists.
    static std::shared_ptr<Segment> open(const fs::path& path, bool write, bool create) {
        auto s = std::make_shared<Segment>();
        s->path = path;
        s->file = CreateFileW(path.c_str(), write ? GENERIC_READ | GENERIC_WRITE : GENERIC_READ,
            write ? FILE_SHARE_READ : FILE_SHARE_READ | FILE_SHARE_WRITE, nullptr, create ? CREATE_NEW : OPEN_EXISTING,
            FILE_ATTRIBUTE_NORMAL | FILE_ATTRIBUTE_NOT_CONTENT_INDEXED, nullptr);
        if (s->file == INVALID_HANDLE_VALUE) return {};
        LARGE_INTEGER size{};
        if (create) {
            size.QuadPart = kSegment;
            if (!SetFilePointerEx(s->file, size, nullptr, FILE_BEGIN) || !SetEndOfFile(s->file)) {
                s.reset();
                std::error_code ignored;
                fs::remove(path, ignored);
                return {};
            }
        } else if (!GetFileSizeEx(s->file, &size) || std::uint64_t(size.QuadPart) != kSegment) return {};
        s->mapping = CreateFileMappingW(s->file, nullptr, write ? PAGE_READWRITE : PAGE_READONLY, 0, 0, nullptr);
        if (s->mapping) s->base = static_cast<unsigned char*>(MapViewOfFile(s->mapping, write ? FILE_MAP_WRITE : FILE_MAP_READ, 0, 0, 0));
        return s->base ? s : nullptr;
    }
};

class Store {
public:
    static Store& instance() { static Store store; return store; }

    std::shared_ptr<const SweepColumns> find(const std::string& identity, std::uint64_t count) {
        const auto key = keyOf(identity);
        std::pair<std::shared_ptr<Segment>, std::uint64_t> entry;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            const auto found = entries_.find(key);
            if (found == entries_.end()) return {};
            entry = found->second;
        }
        const auto* at = entry.first->base + entry.second;
        const auto& header = *reinterpret_cast<const Header*>(at);
        const auto* planes = at + sizeof(Header);
        if (header.count != count || header.checksum != checksum(planes, header.bytes - sizeof(Header))) {
            std::lock_guard<std::mutex> lock(mutex_);
            entries_.erase(key);
            return {};
        }
        auto columns = std::make_shared<SweepColumns>();
        columns->high = reinterpret_cast<const std::uint32_t*>(planes);
        columns->low = reinterpret_cast<const std::uint16_t*>(planes + 4 * count);
        columns->count = count; columns->y0 = header.y0; columns->range = header.range;
        columns->missing = header.missing != 0;
        columns->owner = std::move(entry.first);
        return columns;
    }

    std::unique_ptr<SweepStoreSlot> reserve(const std::string& identity, std::uint64_t count) {
        const std::uint64_t bytes = sizeof(Header) + (6 * count + 63) / 64 * 64;
        if (!count || bytes > kSegment / 4) return {};
        const auto key = keyOf(identity);
        std::lock_guard<std::mutex> lock(mutex_);
        if ((!writer_ || writer_->used + bytes > kSegment) && !nextWriter()) return {};
        auto segment = writer_;
        const auto offset = segment->used;
        segment->used += bytes;
        auto* header = reinterpret_cast<Header*>(segment->base + offset);
        *header = {kMagic, bytes, count, key.a, key.b, 0, 0, 1, 0, {}};
        auto* planes = segment->base + offset + sizeof(Header);
        auto slot = std::make_unique<SweepStoreSlot>();
        slot->owner = segment;
        slot->high = reinterpret_cast<std::uint32_t*>(planes);
        slot->low = reinterpret_cast<std::uint16_t*>(planes + 4 * count);
        slot->commit = [this, segment, header, planes, bytes, key, offset](double y0, double range, bool missing) {
            header->y0 = y0; header->range = range; header->missing = missing;
            const auto sum = checksum(planes, bytes - sizeof(Header));
            std::atomic_thread_fence(std::memory_order_release);
            header->checksum = sum;
            std::lock_guard<std::mutex> lock(mutex_);
            entries_[key] = {segment, offset};
        };
        return slot;
    }

private:
    Store() {
        std::error_code error;
        root_ = fs::temp_directory_path(error) / "viewer_compute_archive" / "sweep-samples-v1";
        fs::create_directories(root_, error);
        std::vector<fs::path> files;
        for (const auto& file : fs::directory_iterator(root_, error)) if (file.path().extension() == ".bin") files.push_back(file.path());
        for (const auto& path : files) {
            // Only a segment with room is worth holding for writing.
            auto segment = Segment::open(path, false, false);
            if (!segment) continue;
            const auto end = scan(segment, false);
            if (!writer_ && kSegment - end > (8u << 20)) {
                segment.reset();
                if (auto writable = Segment::open(path, true, false)) segment = writer_ = writable;
                else segment = Segment::open(path, false, false);
                if (!segment) continue;
            }
            segment->used = scan(segment, true);
        }
    }
    std::uint64_t scan(const std::shared_ptr<Segment>& segment, bool enter) {
        std::uint64_t at = 0;
        while (at + sizeof(Header) <= kSegment) {
            const auto& header = *reinterpret_cast<const Header*>(segment->base + at);
            if (header.magic != kMagic || header.bytes < sizeof(Header) || header.bytes % 64 || header.bytes > kSegment - at
                || (header.bytes - sizeof(Header)) / 6 < header.count) break;
            if (enter && header.checksum) entries_[{header.keyA, header.keyB}] = {segment, at};
            at += header.bytes;
        }
        return at;
    }
    // Under mutex_. Removes the oldest segments beyond the budget; one in use cannot be deleted and simply stays.
    bool nextWriter() {
        writer_.reset();
        std::error_code error;
        std::vector<std::pair<fs::file_time_type, fs::path>> files;
        for (const auto& file : fs::directory_iterator(root_, error))
            if (file.path().extension() == ".bin") files.push_back({fs::last_write_time(file.path(), error), file.path()});
        std::sort(files.begin(), files.end());
        auto total = files.size() * kSegment;
        for (const auto& file : files) {
            if (total + kSegment <= kBudget) break;
            if (fs::remove(file.second, error)) total -= kSegment;
        }
        if (total + kSegment > kBudget) return false;
        const auto space = fs::space(root_, error);
        if (error || space.available < kSpare + kSegment) return false;
        const auto stamp = std::chrono::system_clock::now().time_since_epoch().count();
        writer_ = Segment::open(root_ / ("segment-" + std::to_string(stamp) + "-" + std::to_string(GetCurrentProcessId()) + ".bin"), true, true);
        return writer_ != nullptr;
    }
    fs::path root_;
    std::mutex mutex_;
    std::unordered_map<Key, std::pair<std::shared_ptr<Segment>, std::uint64_t>, KeyHash> entries_;
    std::shared_ptr<Segment> writer_;
};
}  // namespace

std::shared_ptr<const SweepColumns> findStoredColumns(const std::string& identity, std::uint64_t count) {
    return Store::instance().find(identity, count);
}
std::unique_ptr<SweepStoreSlot> reserveStoredColumns(const std::string& identity, std::uint64_t count) {
    return Store::instance().reserve(identity, count);
}
void expireObsoleteSweepCaches() noexcept {
    try {
        const auto root = fs::temp_directory_path() / "viewer_compute_archive" / "sweep-index-v1";
        std::error_code error;
        const auto limit = fs::file_time_type::clock::now() - std::chrono::hours(48);
        std::vector<fs::path> old;
        for (const auto& file : fs::directory_iterator(root, error)) {
            const auto written = fs::last_write_time(file.path(), error);
            if (!error && written > limit) return;      // an earlier version is still in use
            if (!error) old.push_back(file.path());
        }
        for (const auto& path : old) fs::remove(path, error);
    } catch (...) {}
}
#else
std::shared_ptr<const SweepColumns> findStoredColumns(const std::string&, std::uint64_t) { return {}; }
std::unique_ptr<SweepStoreSlot> reserveStoredColumns(const std::string&, std::uint64_t) { return {}; }
void expireObsoleteSweepCaches() noexcept {}
#endif
}  // namespace dsl
