#include "SidecarPack.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/numerics/ParallelRows.hpp>

#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <system_error>
#ifdef _WIN32
#include <windows.h>
#endif

namespace dynsyslab::core {
namespace {
namespace fs = std::filesystem;
constexpr std::uint64_t kMagic = 0x3130'6b63'6170'6c73ull;   // "slpack01"; a new layout takes a new number

// An entry: magic, body bytes, body checksum, body; the body begins with the sidecar's name and stamp.
struct Head { std::uint64_t magic, bytes, checksum; };

std::uint64_t checksum(const char* data, std::size_t bytes) {
    std::uint64_t sum = 0x9e3779b97f4a7c15ull ^ bytes;
    for (; bytes >= 8; data += 8, bytes -= 8) {
        std::uint64_t word;
        std::memcpy(&word, data, 8);
        sum = (sum ^ word) * 0x9fb21c651e98df25ull;
        sum ^= sum >> 32;
    }
    for (; bytes; ++data, --bytes) sum = (sum ^ static_cast<unsigned char>(*data)) * 1099511628211ull;
    return sum;
}

}  // namespace

fs::path SidecarPack::pathFor(const std::string& kind, const fs::path& root) {
    auto name = root.lexically_normal();
    if (!name.has_filename()) name = name.parent_path();      // "root/" and "root/." are "root"
    return sweepViewerCacheFolder() / (kind + "-" + sha256Text(name.generic_u8string()).substr(0, 16) + ".bin");
}

SidecarPack::SidecarPack(fs::path file) : file_(std::move(file)) {
#ifdef _WIN32
    const HANDLE in = CreateFileW(file_.c_str(), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (in == INVALID_HANDLE_VALUE) return;
    LARGE_INTEGER size{};
    const HANDLE map = GetFileSizeEx(in, &size) && size.QuadPart ? CreateFileMappingW(in, nullptr, PAGE_READONLY, 0, 0, nullptr) : nullptr;
    if (map) {
        mapping_ = std::shared_ptr<const void>(MapViewOfFile(map, FILE_MAP_READ, 0, 0, std::size_t(size.QuadPart)), [](const void* p) { if (p) UnmapViewOfFile(p); });
        if (mapping_) data_ = {static_cast<const char*>(mapping_.get()), std::size_t(size.QuadPart)};
        CloseHandle(map);
    }
    CloseHandle(in);
#endif
    std::size_t at = 0;
    while (data_.size() - at >= sizeof(Head)) {
        Head head;
        std::memcpy(&head, data_.data() + at, sizeof head);
        if (head.magic != kMagic || head.bytes > data_.size() - at - sizeof head) break;
        ByteReader body(data_.substr(at + sizeof head, std::size_t(head.bytes)));
        try {
            const auto name = body.text();
            SidecarStamp stamp;
            stamp.bytes = body.value<std::uint64_t>();
            stamp.time = body.value<std::int64_t>();
            auto& entry = entries_[name];
            live_ += sizeof head + std::size_t(head.bytes) - (entry.bytes ? sizeof head + entry.bytes : 0);
            entry = {stamp, at + sizeof head, std::size_t(head.bytes), std::size_t(body.at - data_.data())};
        } catch (const std::exception&) { break; }
        at += sizeof head + std::size_t(head.bytes);
    }
    data_ = data_.substr(0, at);                // an entry cut short by a crash is dropped and overwritten by the next save
}

std::optional<std::string_view> SidecarPack::find(const std::string& sidecar, const SidecarStamp& stamp) const {
    const auto found = entries_.find(sidecar);
    if (found == entries_.end() || !(found->second.stamp == stamp)) return {};
    const auto& entry = found->second;
    Head head;
    std::memcpy(&head, data_.data() + entry.at - sizeof head, sizeof head);
    if (head.checksum != checksum(data_.data() + entry.at, entry.bytes)) return {};
    return data_.substr(entry.data, entry.at + entry.bytes - entry.data);
}

void SidecarPack::add(const std::string& sidecar, const SidecarStamp& stamp, const std::string& bytes) {
    ByteWriter body;
    body.text(sidecar); body.value(stamp.bytes); body.value(stamp.time);
    body.bytes += bytes;
    const Head head{kMagic, body.bytes.size(), checksum(body.bytes.data(), body.bytes.size())};
    const std::lock_guard guard(lock_);
    added_.append(reinterpret_cast<const char*>(&head), sizeof head);
    added_ += body.bytes;
}

std::optional<std::unordered_map<std::wstring, SidecarStamp>> listSidecars(const fs::path& folder) {
    std::unordered_map<std::wstring, SidecarStamp> files;
    std::error_code error, ignored;
    for (fs::directory_iterator it(folder, error), end; !error && it != end; it.increment(error))
        files[it->path().filename().wstring()] = {it->file_size(ignored), std::int64_t(it->last_write_time(ignored).time_since_epoch().count())};
    if (error && error != std::errc::no_such_file_or_directory) return {};
    return files;
}

void onReaders(std::size_t count, const std::function<void(std::size_t)>& body) {
    numerics::parallelRows(count, body, 6);
}

void SidecarPack::save() noexcept {
#ifdef _WIN32
    try {
        if (added_.empty()) return;
        const auto known = data_.size();       // a mapped file cannot be cut: the view goes first
        data_ = {};
        entries_.clear();
        mapping_.reset();
        std::error_code error;
        fs::create_directories(file_.parent_path(), error);
        if (fs::space(file_.parent_path(), error).available < (4ull << 30) || error) return;
        const HANDLE out = CreateFileW(file_.c_str(), GENERIC_READ | GENERIC_WRITE, FILE_SHARE_READ, nullptr, OPEN_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr);
        if (out == INVALID_HANDLE_VALUE) return;               // another window saves: these are read from their sidecars once more
        LARGE_INTEGER size{}, at{};
        // Appends where this pack ended, unless another process appended since: then its entries stay and these are left out.
        // Mostly replaced entries: start again with the new ones.
        const bool fresh = known > (64u << 20) && live_ < known / 2;
        bool ok = GetFileSizeEx(out, &size) != 0;
        if (ok && std::uint64_t(size.QuadPart) > known && !fresh) {
            Head next{};
            DWORD got{};
            at.QuadPart = LONGLONG(known);
            ok = SetFilePointerEx(out, at, nullptr, FILE_BEGIN) && ReadFile(out, &next, sizeof next, &got, nullptr);
            if (ok && got == sizeof next && next.magic == kMagic && next.bytes <= std::uint64_t(size.QuadPart) - known - sizeof next) ok = false;
        }
        at.QuadPart = fresh ? 0 : LONGLONG(known);
        ok = ok && SetFilePointerEx(out, at, nullptr, FILE_BEGIN) && SetEndOfFile(out);
        for (std::size_t done = 0; ok && done < added_.size();) {
            DWORD wrote{};
            ok = WriteFile(out, added_.data() + done, DWORD(std::min<std::size_t>(added_.size() - done, 64u << 20)), &wrote, nullptr) && wrote;
            done += wrote;
        }
        CloseHandle(out);
        added_.clear();
    } catch (...) {}
#endif
}

}  // namespace dynsyslab::core
