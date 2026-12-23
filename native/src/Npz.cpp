#include <dynsyslab/core/LongPath.hpp>
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/BuildInfo.hpp>
#include <dynsyslab/core/Json.hpp>

#include <archive.h>
#include <archive_entry.h>

#include <algorithm>
#include <chrono>
#include <cstring>
#include <memory>
#include <sstream>
#include <stdexcept>

#ifdef _WIN32
#include <windows.h>
#endif

namespace dynsyslab::core {
namespace {

[[noreturn]] void archiveError(archive* handle, const char* context) {
    const char* detail = archive_error_string(handle);
    throw std::runtime_error(std::string(context) + (detail ? ": " + std::string(detail) : ""));
}

ArrayType arrayType(const std::string& descriptor) {
    if (descriptor == "<f8" || descriptor == "=f8" || descriptor == "|f8") return ArrayType::float64;
    if (descriptor == "<f4" || descriptor == "=f4" || descriptor == "|f4") return ArrayType::float32;
    if (descriptor == "<i8" || descriptor == "=i8" || descriptor == "|i8") return ArrayType::int64;
    if (descriptor == "<i4" || descriptor == "=i4" || descriptor == "|i4") return ArrayType::int32;
    if (descriptor == "<u8" || descriptor == "=u8" || descriptor == "|u8") return ArrayType::uint64;
    if (descriptor == "<u4" || descriptor == "=u4" || descriptor == "|u4") return ArrayType::uint32;
    if (descriptor == "|u1") return ArrayType::uint8;
    if (descriptor == "|b1") return ArrayType::boolean;
    if (descriptor == "<c16" || descriptor == "=c16") return ArrayType::complex128;
    if (descriptor.rfind("<U", 0) == 0 || descriptor.rfind("=U", 0) == 0) return ArrayType::unicode;
    return ArrayType::unknown;
}

std::string field(const std::string& header, const std::string& name) {
    const auto key = header.find("'" + name + "'");
    const auto colon = key == std::string::npos ? key : header.find(':', key);
    const auto quote = colon == std::string::npos ? colon : header.find_first_of("'\"", colon);
    const auto end = quote == std::string::npos ? quote : header.find(header[quote], quote + 1);
    return end == std::string::npos ? std::string{} : header.substr(quote + 1, end - quote - 1);
}

std::vector<std::size_t> shape(const std::string& header) {
    const auto key = header.find("'shape'");
    const auto open = key == std::string::npos ? key : header.find('(', key);
    const auto close = open == std::string::npos ? open : header.find(')', open);
    if (close == std::string::npos) throw std::runtime_error("invalid NPY shape header");
    std::vector<std::size_t> result;
    std::stringstream values(header.substr(open + 1, close - open - 1));
    std::string token;
    while (std::getline(values, token, ',')) {
        const auto first = token.find_first_not_of(" \t");
        if (first != std::string::npos) result.push_back(static_cast<std::size_t>(std::stoull(token.substr(first))));
    }
    return result;
}

void makeRowMajor(NpyArray& array) {
    if (array.shape.size()<2) return;
    const std::size_t count=array.elementCount();
    if (!count || array.data.size()%count)
        throw std::runtime_error("Fortran-ordered NPY byte count is invalid");
    const std::size_t width=array.data.size()/count;
    const auto source=array.data;
    std::vector<std::size_t> cStride(array.shape.size(),1);
    for (std::size_t axis=array.shape.size()-1;axis>0;--axis)
        cStride[axis-1]=cStride[axis]*array.shape[axis];
    for (std::size_t destination=0;destination<count;++destination) {
        std::size_t remainder=destination,origin=0,fortranStride=1;
        for (std::size_t axis=0;axis<array.shape.size();++axis) {
            const std::size_t index=remainder/cStride[axis];
            remainder%=cStride[axis]; origin+=index*fortranStride;
            fortranStride*=array.shape[axis];
        }
        std::memcpy(array.data.data()+destination*width,
                    source.data()+origin*width,width);
    }
}

NpyArray parseNpy(const std::vector<std::uint8_t>& bytes) {
    constexpr unsigned char magic[]{0x93, 'N', 'U', 'M', 'P', 'Y'};
    if (bytes.size() < 10 || !std::equal(std::begin(magic), std::end(magic), bytes.begin()))
        throw std::runtime_error("invalid NPY magic");
    const unsigned major = bytes[6];
    std::size_t headerLength = 0, offset = 0;
    if (major == 1) {
        headerLength = bytes[8] | (static_cast<std::size_t>(bytes[9]) << 8); offset = 10;
    } else if (major == 2 || major == 3) {
        if (bytes.size() < 12) throw std::runtime_error("truncated NPY header");
        headerLength = bytes[8] | (static_cast<std::size_t>(bytes[9]) << 8)
            | (static_cast<std::size_t>(bytes[10]) << 16) | (static_cast<std::size_t>(bytes[11]) << 24);
        offset = 12;
    } else throw std::runtime_error("unsupported NPY version");
    if (offset + headerLength > bytes.size()) throw std::runtime_error("truncated NPY header");
    const std::string header(reinterpret_cast<const char*>(bytes.data() + offset), headerLength);
    const bool fortran=header.find("'fortran_order': True") != std::string::npos;
    NpyArray result;
    result.descriptor = field(header, "descr");
    result.type = arrayType(result.descriptor);
    if (result.type == ArrayType::unknown)
        throw std::runtime_error("unsupported NPY dtype: " + result.descriptor);
    result.shape = shape(header);
    result.data.assign(bytes.begin() + static_cast<std::ptrdiff_t>(offset + headerLength), bytes.end());
    if (fortran) makeRowMajor(result);
    return result;
}

std::vector<std::uint8_t> encodeNpy(const NpyArray& array) {
    std::ostringstream header;
    header << "{'descr': '" << array.descriptor << "', 'fortran_order': False, 'shape': (";
    for (std::size_t index = 0; index < array.shape.size(); ++index) {
        if (index) header << ", ";
        header << array.shape[index];
    }
    if (array.shape.size() == 1) header << ',';
    header << "), }";
    std::string text = header.str();
    const std::size_t prefix = 10;
    const std::size_t padding = (64 - ((prefix + text.size() + 1) % 64)) % 64;
    text.append(padding, ' '); text.push_back('\n');
    if (text.size() > 65535) throw std::runtime_error("NPY v1 header is too large");
    std::vector<std::uint8_t> result;
    result.reserve(prefix + text.size() + array.data.size());
    const std::uint8_t magic[]{0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0,
        static_cast<std::uint8_t>(text.size() & 0xff), static_cast<std::uint8_t>((text.size() >> 8) & 0xff)};
    result.insert(result.end(), std::begin(magic), std::end(magic));
    result.insert(result.end(), text.begin(), text.end());
    result.insert(result.end(), array.data.begin(), array.data.end());
    return result;
}

std::string arrayName(const char* path) {
    std::filesystem::path value = path ? std::filesystem::u8path(path) : std::filesystem::path{};
    return value.extension() == L".npy" ? value.stem().u8string() : std::string{};
}

// The next entry, or false at the end. Anything libarchive cannot read is an error, not the end of the file.
bool nextEntry(archive* handle, archive_entry*& entry, const std::filesystem::path& path) {
    const int status = archive_read_next_header(handle, &entry);
    if (status == ARCHIVE_EOF) return false;
    if (status == ARCHIVE_OK || status == ARCHIVE_WARN) return true;
    throw std::runtime_error("unreadable NPZ archive " + path.u8string() + ": "
        + (archive_error_string(handle) ? archive_error_string(handle) : "unknown error"));
}

std::vector<std::uint8_t> readEntry(archive* handle, std::size_t size, const std::filesystem::path& path) {
    std::vector<std::uint8_t> bytes(size);
    for (std::size_t offset = 0; offset < size;) {
        const auto count = archive_read_data(handle, bytes.data() + offset, size - offset);
        if (count <= 0) throw std::runtime_error("truncated or damaged NPZ entry in " + path.u8string());
        offset += static_cast<std::size_t>(count);
    }
    return bytes;
}

void writeEntry(archive* handle, archive_entry* entry, const void* data, std::size_t size, const char* context) {
    if (archive_write_header(handle, entry) != ARCHIVE_OK
        || archive_write_data(handle, data, size) != static_cast<la_ssize_t>(size)
        || archive_write_finish_entry(handle) != ARCHIVE_OK) archiveError(handle, context);
}

struct Reader {
    std::vector<std::uint8_t> packed;
    std::unique_ptr<archive, int (*)(archive*)> handle{archive_read_new(), archive_read_free};
    archive* get() const { return handle.get(); }
};
using Entry = std::unique_ptr<archive_entry, void (*)(archive_entry*)>;

Reader openReader(const std::filesystem::path& path) {
    // libarchive reads standard input for an empty name.
    if (path.empty()) throw std::invalid_argument("no archive path was given");
    Reader reader;
    if (!reader.get()) throw std::runtime_error("unable to allocate archive reader");
    archive_read_support_format_zip(reader.get());
    archive_read_support_filter_all(reader.get());
    int opened;
    if (auto pack = readPackedSweepChunk(path)) {
        reader.packed = std::move(*pack);
        opened = archive_read_open_memory(reader.get(), reader.packed.data(), reader.packed.size());
    } else {
#ifdef _WIN32
        opened = archive_read_open_filename_w(reader.get(), path.c_str(), 10240);
#else
        opened = archive_read_open_filename(reader.get(), path.c_str(), 10240);
#endif
    }
    if (opened != ARCHIVE_OK) archiveError(reader.get(), "unable to open NPZ archive");
    return reader;
}

}  // namespace

NpzRecord readNpzStored(const std::filesystem::path& path) {
    const auto handle = openReader(path);
    NpzRecord result;
    archive_entry* entry = nullptr;
    while (nextEntry(handle.get(), entry, path)) {
        const std::string name = arrayName(archive_entry_pathname(entry));
        const auto size = archive_entry_size(entry);
        if (name.empty() || size < 0) { archive_read_data_skip(handle.get()); continue; }
        result.arrays.emplace(name, parseNpy(readEntry(handle.get(), static_cast<std::size_t>(size), path)));
    }
    return result;
}

PackedSweepMembers npzMembers(const std::vector<std::uint8_t>& npz, const std::vector<std::string>& names) {
    Reader reader;
    if (!reader.get()) throw std::runtime_error("unable to allocate archive reader");
    archive_read_support_format_zip(reader.get());
    archive_read_support_filter_all(reader.get());
    if (archive_read_open_memory(reader.get(), npz.data(), npz.size()) != ARCHIVE_OK) archiveError(reader.get(), "unable to open NPZ archive");
    PackedSweepMembers result;
    archive_entry* entry = nullptr;
    while (nextEntry(reader.get(), entry, "chunk")) {
        const auto name = arrayName(archive_entry_pathname(entry));
        const auto size = archive_entry_size(entry);
        if (size < 0 || std::find(names.begin(), names.end(), name) == names.end()) { archive_read_data_skip(reader.get()); continue; }
        result.emplace_back(name, readEntry(reader.get(), static_cast<std::size_t>(size), "chunk"));
    }
    return result;
}

bool NpzIndex::contains(const std::string& name) const {
    return std::find(arrays.begin(), arrays.end(), name) != arrays.end();
}

NpzRecord readNpzSelectedStored(const std::filesystem::path& path, const std::vector<std::string>& names) {
    NpzRecord result;
    if (auto packed = readPackedSweepMembers(path, names)) {
        for (auto& [name, bytes] : *packed) result.arrays.emplace(std::move(name), parseNpy(bytes));
        return result;
    }
    const auto handle = openReader(path);
    archive_entry* entry = nullptr;
    while (nextEntry(handle.get(), entry, path)) {
        const std::string name = arrayName(archive_entry_pathname(entry));
        const auto size = archive_entry_size(entry);
        if (size < 0 || std::find(names.begin(), names.end(), name) == names.end()) {
            archive_read_data_skip(handle.get()); continue;
        }
        result.arrays.emplace(name, parseNpy(readEntry(handle.get(), static_cast<std::size_t>(size), path)));
    }
    return result;
}

NpzIndex readNpzIndexStored(const std::filesystem::path& path) {
    const auto handle = openReader(path);
    NpzIndex result;
    archive_entry* entry = nullptr;
    while (nextEntry(handle.get(), entry, path)) {
        const std::string name = arrayName(archive_entry_pathname(entry));
        const auto size = archive_entry_size(entry);
        if (name.empty() || size < 0) { archive_read_data_skip(handle.get()); continue; }
        result.arrays.push_back(name);
        if (name != "metadata_json") { archive_read_data_skip(handle.get()); continue; }
        result.metadataJson = parseNpy(readEntry(handle.get(), static_cast<std::size_t>(size), path)).string();
    }
    return result;
}

// Adds the active run provenance to metadata_json; numerical arrays are never touched.
static NpyArray withRunProvenance(const NpyArray& array) {
    const auto& provenance = activeRunProvenance();
    if (provenance.empty()) return array;
    auto text = array.string();
    const auto end = text.find_last_not_of(" \r\n\t");
    if (end == std::string::npos || text[end] != '}' || text.front() != '{') return array;
    if (text.find("\"run_provenance\"") != std::string::npos) {  // copied from a parent archive
        auto metadata = json::parse(text);
        metadata.at("run_provenance") = json::parse(provenance);
        return NpyArray::fromString(json::dump(metadata));
    }
    text.resize(end);
    if (text.find_first_not_of(" \r\n\t", 1) != std::string::npos) text += ",";
    return NpyArray::fromString(text + "\"run_provenance\":" + provenance + "}");
}

void writeTextZip(const std::filesystem::path& path, const std::vector<std::pair<std::string, std::string>>& entries) {
    std::filesystem::create_directories(extendedLengthPath(path.parent_path()));
    const std::unique_ptr<archive, int (*)(archive*)> owner(archive_write_new(), archive_write_free);
    archive* const handle = owner.get();
    if (!handle) throw std::runtime_error("unable to allocate archive writer");
    archive_write_set_format_zip(handle);
    archive_write_set_options(handle, "zip:compression=deflate");
#ifdef _WIN32
    const int opened = archive_write_open_filename_w(handle, path.c_str());
#else
    const int opened = archive_write_open_filename(handle, path.c_str());
#endif
    if (opened != ARCHIVE_OK) archiveError(handle, "unable to create ZIP");
    for (const auto& [name, text] : entries) {
        const Entry entry(archive_entry_new(), archive_entry_free);
        archive_entry_set_pathname(entry.get(), name.c_str());
        archive_entry_set_filetype(entry.get(), AE_IFREG);
        archive_entry_set_perm(entry.get(), 0644);
        archive_entry_set_size(entry.get(), static_cast<la_int64_t>(text.size()));
        archive_entry_set_mtime(entry.get(), 315532800, 0);  // 1980-01-01, the ZIP epoch
        writeEntry(handle, entry.get(), text.data(), text.size(), "unable to write ZIP entry");
    }
    if (archive_write_close(handle) != ARCHIVE_OK) archiveError(handle, "unable to finish ZIP");
}

// libarchive option for the ZIP codec (lzma is ZIP method 14, as written by Python's zipfile).
static const char* zipOption(ArchiveCompression compression) {
    switch (compression) {
    case ArchiveCompression::lzma: return "zip:compression=lzma";
    case ArchiveCompression::stored: return "zip:compression=store";
    case ArchiveCompression::deflate: break;
    }
    return "zip:compression=deflate";
}

void writeNpz(const std::filesystem::path& path, const NpzRecord& record, const NpzWriteOptions& options) {
    const bool replaceExisting = options.replaceExisting;
    std::filesystem::create_directories(extendedLengthPath(path.parent_path()));
    const auto token = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    const auto temporary = path.parent_path() / (path.filename().wstring() + L"."
        + std::to_wstring(token) + L".partial");
    archive* handle = archive_write_new();
    if (!handle) throw std::runtime_error("unable to allocate archive writer");
    archive_write_set_format_zip(handle);
    if (archive_write_set_options(handle, zipOption(options.compression)) != ARCHIVE_OK) {
        archive_write_free(handle);
        throw std::runtime_error("this libarchive build cannot write "
            + archiveCompressionName(options.compression) + " ZIP entries");
    }
#ifdef _WIN32
    const int opened = archive_write_open_filename_w(handle, temporary.c_str());
#else
    const int opened = archive_write_open_filename(handle, temporary.c_str());
#endif
    if (opened != ARCHIVE_OK) {
        const std::string detail = archive_error_string(handle) ? archive_error_string(handle) : "unknown error";
        archive_write_free(handle);
        throw std::runtime_error("unable to create NPZ archive: " + detail);
    }
    try {
        for (const auto& [name, array] : record.arrays) {
            const auto bytes = encodeNpy(name == "metadata_json" && options.addRunProvenance
                ? withRunProvenance(array) : array);
            const Entry entry(archive_entry_new(), archive_entry_free);
            archive_entry_set_pathname(entry.get(), (name + ".npy").c_str());
            archive_entry_set_filetype(entry.get(), AE_IFREG);
            archive_entry_set_perm(entry.get(), 0644);
            archive_entry_set_size(entry.get(), static_cast<la_int64_t>(bytes.size()));
            writeEntry(handle, entry.get(), bytes.data(), bytes.size(), "unable to write NPZ entry");
        }
        // Closing writes the last block and the central directory: a full disk shows up here.
        if (archive_write_close(handle) != ARCHIVE_OK) archiveError(handle, "unable to finish NPZ archive");
        archive_write_free(handle);
        handle = nullptr;
#ifdef _WIN32
        // libarchive supports long paths; the final Win32 rename must use them too.
        const auto extended = [](const std::filesystem::path& source) { return extendedLengthPath(source).wstring(); };
        if (!MoveFileExW(extended(temporary).c_str(), extended(path).c_str(), (replaceExisting ? MOVEFILE_REPLACE_EXISTING : 0) | MOVEFILE_WRITE_THROUGH))
            throw std::runtime_error("unable to atomically publish NPZ archive");
#else
        if (replaceExisting) std::filesystem::rename(temporary, path);
        else {
            std::filesystem::create_hard_link(temporary, path);
            std::error_code ignored; std::filesystem::remove(temporary, ignored);
        }
#endif
    } catch (...) {
        if (handle) { archive_write_close(handle); archive_write_free(handle); }
        std::error_code ignored; std::filesystem::remove(temporary, ignored);
        throw;
    }
}

void writeNpzAtomic(const std::filesystem::path& path, const NpzRecord& record) {
    writeNpz(path, record, {archiveCompression(), true, true});
}
void writeNpzAtomicNew(const std::filesystem::path& path, const NpzRecord& record) {
    writeNpz(path, record, {archiveCompression(), false, true});
}

}  // namespace dynsyslab::core
