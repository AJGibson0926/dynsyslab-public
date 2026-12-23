#pragma once
// One file with the parsed sidecars of an archive root (band labels, ergodic averages), so that a diagram does not open thousands of
// small JSON files again: 6,600 of them took over a minute from a cold disk. Append-only and disposable: the sidecars are the record,
// and an entry counts only while its sidecar has the size and time it was read at.
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace dynsyslab::core {

[[nodiscard]] std::filesystem::path sweepViewerCacheFolder();   // defined in SweepColourData.cpp

struct SidecarStamp {
    std::uint64_t bytes{};
    std::int64_t time{};
    bool operator==(const SidecarStamp& o) const { return bytes == o.bytes && time == o.time; }
};

// Plain bytes of this computer: numbers as they are in memory, lists with their length first.
struct ByteWriter {
    std::string bytes;
    template <class T> void value(T v) { bytes.append(reinterpret_cast<const char*>(&v), sizeof v); }
    void text(const std::string& s) { value(std::uint32_t(s.size())); bytes += s; }
    void numbers(const std::vector<double>& v) { value(std::uint32_t(v.size())); if (!v.empty()) bytes.append(reinterpret_cast<const char*>(v.data()), 8 * v.size()); }
    void counts(const std::vector<std::size_t>& v) { value(std::uint32_t(v.size())); for (const auto x : v) value(std::uint64_t(x)); }
};
struct ByteReader {
    const char* at;
    const char* end;
    explicit ByteReader(std::string_view data) : at(data.data()), end(data.data() + data.size()) {}
    void need(std::uint64_t n) const { if (n > std::uint64_t(end - at)) throw std::runtime_error("sidecar pack: short entry"); }
    template <class T> T value() { need(sizeof(T)); T v; std::memcpy(&v, at, sizeof v); at += sizeof v; return v; }
    std::string text() { const auto n = value<std::uint32_t>(); need(n); std::string s(at, n); at += n; return s; }
    std::vector<double> numbers() {
        const std::uint64_t n = value<std::uint32_t>();
        need(8 * n);
        std::vector<double> v(std::size_t(n), 0.0);
        if (n) std::memcpy(v.data(), at, std::size_t(8 * n));
        at += 8 * n;
        return v;
    }
    std::vector<std::size_t> counts() {
        const std::uint64_t n = value<std::uint32_t>();
        need(8 * n);
        std::vector<std::size_t> v(std::size_t(n), 0);
        for (auto& x : v) x = std::size_t(value<std::uint64_t>());
        return v;
    }
};

class SidecarPack {
public:
    explicit SidecarPack(std::filesystem::path file);         // reads what is there; a file that is not a pack counts as empty
    // The bytes stored for a sidecar, valid until save(). Any thread.
    [[nodiscard]] std::optional<std::string_view> find(const std::string& sidecar, const SidecarStamp& stamp) const;
    void add(const std::string& sidecar, const SidecarStamp& stamp, const std::string& bytes);   // any thread
    void save() noexcept;                                      // the last call: appends what was added; nothing when another process is writing
    // `kind` names the layout of the bytes: another layout takes another kind.
    [[nodiscard]] static std::filesystem::path pathFor(const std::string& kind, const std::filesystem::path& archiveRoot);

private:
    struct Entry { SidecarStamp stamp; std::size_t at{}, bytes{}, data{}; };   // data: where the stored bytes begin
    std::filesystem::path file_;
    std::string_view data_;                    // the file, mapped: only the entries asked for are read from the disk
    std::shared_ptr<const void> mapping_;
    std::string added_;
    std::unordered_map<std::string, Entry> entries_;
    std::size_t live_{};
    std::mutex lock_;
};

// The sidecars of `keys` in one folder: from memory, from the pack, or from their files (then added to the pack). A sidecar that is
// not there yet is null and looked for again on the next call. One instance per kind, for the life of the process.
template <class Data> class SidecarStore {
public:
    using Pointer = std::shared_ptr<const Data>;
    struct Kind {
        std::string name;                                                                      // of the pack
        std::function<std::filesystem::path(const std::filesystem::path&, const std::string&)> path;   // root, key
        std::function<std::optional<Data>(const std::filesystem::path&)> read;
        std::function<void(ByteWriter&, const Data&)> encode;
        std::function<Data(ByteReader&)> decode;
    };
    explicit SidecarStore(Kind kind) : kind_(std::move(kind)) {}
    void load(const std::filesystem::path& root, std::map<std::string, Pointer>& wanted);
    void release() { const std::lock_guard<std::mutex> guard(lock_); read_.clear(); }   // the next load reads again

private:
    using Listing = std::unordered_map<std::wstring, SidecarStamp>;
    Pointer one(const std::filesystem::path& root, const std::string& key, const Listing* listed, SidecarPack* pack);
    Pointer known(const std::string& id) {
        const std::lock_guard<std::mutex> guard(lock_);
        const auto found = read_.find(id);
        return found == read_.end() ? nullptr : found->second;
    }
    static std::string idOf(const std::filesystem::path& root, const std::string& key) { return root.generic_u8string() + "|" + key; }
    Kind kind_;
    std::mutex lock_;
    std::unordered_map<std::string, Pointer> read_;
};

// The folder as listed, or nothing when it cannot be listed.
[[nodiscard]] std::optional<std::unordered_map<std::wstring, SidecarStamp>> listSidecars(const std::filesystem::path& folder);
void onReaders(std::size_t count, const std::function<void(std::size_t)>& body);   // a few threads: files, not arithmetic

template <class Data> typename SidecarStore<Data>::Pointer SidecarStore<Data>::one(const std::filesystem::path& root, const std::string& key,
                                                                                   const Listing* listed, SidecarPack* pack) {
    const auto id = idOf(root, key);
    if (auto already = known(id)) return already;
    std::optional<Data> data;
    try {
        const auto path = kind_.path(root, key);
        const auto name = path.filename();
        SidecarStamp stamp;
        if (listed) {
            const auto there = listed->find(name.wstring());
            if (there == listed->end()) return nullptr;
            stamp = there->second;
        }
        if (pack) if (const auto bytes = pack->find(name.u8string(), stamp)) {
            try { ByteReader in(*bytes); data = kind_.decode(in); } catch (const std::exception&) {}
        }
        if (!data) {
            data = kind_.read(path);
            if (data && pack) { ByteWriter out; kind_.encode(out, *data); pack->add(name.u8string(), stamp, out.bytes); }
        }
    } catch (const std::exception&) {}
    if (!data) return nullptr;
    auto result = std::make_shared<const Data>(std::move(*data));
    const std::lock_guard<std::mutex> guard(lock_);
    read_[id] = result;
    return result;
}

template <class Data> void SidecarStore<Data>::load(const std::filesystem::path& root, std::map<std::string, Pointer>& wanted) {
    if (wanted.size() < 16) {
        for (auto& [key, data] : wanted) data = one(root, key, nullptr, nullptr);
        return;
    }
    // Many sidecars, some of them missing: the folder is listed once, on every call, so that new ones become visible.
    const auto files = listSidecars(kind_.path(root, "").parent_path());
    std::size_t unread = 0;
    std::vector<typename std::map<std::string, Pointer>::value_type*> entries;
    for (auto& entry : wanted) {
        entries.push_back(&entry);
        if (!known(idOf(root, entry.first))) ++unread;
    }
    // A few new sidecars of a running sweep are read directly; many at once (a diagram's first opening) come from the pack.
    std::unique_ptr<SidecarPack> pack;
    if (files && std::min(unread, files->size()) >= 16) pack = std::make_unique<SidecarPack>(SidecarPack::pathFor(kind_.name, root));
    onReaders(entries.size(), [&](std::size_t i) { entries[i]->second = one(root, entries[i]->first, files ? &*files : nullptr, pack.get()); });
    if (pack) pack->save();
}

}  // namespace dynsyslab::core
