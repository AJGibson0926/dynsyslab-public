#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>

#include <algorithm>
#include <stdexcept>

namespace dynsyslab::core {
NpzRecord readNpzSelectedStored(const std::filesystem::path&, const std::vector<std::string>&) {
    throw std::runtime_error("NPZ archive support is unavailable in this build");
}

NpzRecord readNpzStored(const std::filesystem::path&) {
    throw std::runtime_error("This DynSysLab build does not include native NPZ support");
}

bool NpzIndex::contains(const std::string& name) const {
    return std::find(arrays.begin(),arrays.end(),name)!=arrays.end();
}

NpzIndex readNpzIndexStored(const std::filesystem::path&) {
    throw std::runtime_error("This DynSysLab build does not include native NPZ support");
}

void writeNpzAtomic(const std::filesystem::path&, const NpzRecord&) {
    throw std::runtime_error("This DynSysLab build does not include native NPZ support");
}

void writeNpz(const std::filesystem::path&, const NpzRecord&, const NpzWriteOptions&) {
    throw std::runtime_error("This DynSysLab build does not include native NPZ support");
}

void writeNpzAtomicNew(const std::filesystem::path& path, const NpzRecord& record) {
    writeNpzAtomic(path,record);
}

}  // namespace dynsyslab::core
