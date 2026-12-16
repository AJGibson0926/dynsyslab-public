#include "dynsyslab_viewer/Model.hpp"
#include "ArchiveCatalog.hpp"
#include "HierarchyCatalog.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveIndex.hpp>
#include <dynsyslab/core/ArchiveLinks.hpp>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <set>
#include <sstream>

namespace dsl {
namespace {

std::string lower(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char item) {
        return static_cast<char>(std::tolower(item));
    });
    return value;
}

std::string systemToken(std::string value) {
    value = lower(std::move(value));
    std::string result;
    for (const unsigned char item : value)
        if (std::isalnum(item)) result.push_back(static_cast<char>(item));
    return result;
}

void canonicalize(Catalog& catalog) {
    for (auto& item : catalog.items) {
        const auto previous = item.system;
        item.system = canonicalSystemLabel(previous);
        for (auto& tag : item.tags)
            if (systemToken(tag) == systemToken(previous)) tag = item.system;
        if (item.kind == "system_run" &&
            systemToken(item.label) == systemToken(previous)) item.label = item.system;
    }
}

Catalog baseCatalog(const std::filesystem::path& projectRoot) {
    Catalog result;
    result.projectName = "DynSysLab";
    result.projectRoot = projectRoot.generic_u8string();
    result.viewLabels = {{"data_overview", "Data overview"}, {"archive_arrays", "Arrays and metrics"},
        {"document", "Document"}, {"parameter", "By orbit parameter"},
        {"koopman_spectrum", "Spectrum"}, {"spectrum", "Spectrum: pairs, lattices, regions"}, {"mode_weights", "Mode weights"}, {"spectral_measures", "Spectral measures"}, {"time", "Time series"},
        {"krom_dashboard", "KROM dashboard"}, {"phase", "Phase space"},
        {"system_graphics", "System graphics"}, {"field", "Space-time field"}, {"three_d", "Three-state view"},
        {"fourier", "Frequency spectra"},
        {"control_fourier", "Control frequency spectra"},
        {"estimator", "Estimator measurement"},
        {"spectrogram", "Spectrogram"},
        {"control_spectrogram", "Control spectrogram"},
        {"time_frequency", "Time-frequency (moving window)"},
        {"ensemble_time", "Ensemble time series"},
        {"ensemble_phase", "Ensemble phase space"},
        {"ensemble_control", "Ensemble controls"},
        {"campaign_summary", "Campaign response"},
        {"campaign_bifurcation", "Bifurcation response"},
        {"sweep_composite", "All sweeps of this problem"},
        {"sweep_bifurcation", "This sweep"},
        {"sweep_bifurcation_mono", "Sweep bifurcation diagram, one colour"},
        {"sweep_union", "All known orbits (same settings)"},
        {"lattice", "Lattice states"}, {"control", "Control"},
        {"observable_time", "Observable time series"},
        {"observable_heatmap", "Observable phase maps"},
        {"domain_field", "Function on its domain"},
        {"observable_phase", "Observable on the phase plane"},
        {"animation", "Animation"},
        {"control_map_error", "Control-map error"},
        {"observability", "Observability"},
        {"hankel_spectrum", "Hankel singular values"},
        {"gramian_spectrum", "Gramians"},
        {"frequency_response", "Frequency response"},
        {"pole_zero", "Poles and zeros"},
        {"bode", "Bode plot"},
        {"nyquist", "Nyquist plot"},
        {"loop_bode", "Loop Bode plot"},
        {"sensitivity", "Sensitivity"},
        {"loop_margins", "Margins along the target"},
        {"loop_poles", "Poles along the target"},
        {"nyquist_surface", "Nyquist surface"},
        {"loop_bode_surface", "Loop Bode surface"},
        {"sensitivity_surface", "Sensitivity surface"},
        {"gang_of_four", "Gang of four"},
        {"root_locus", "Root locus"},
        {"step_response", "Step responses"},
        {"koopman_validation", "KROM validation"},
        {"eigenvalue_optimization", "Eigenvalue optimization"},
        {"krom_control_campaign", "KROM control campaign"},
        {"sindy_dynamics", "SINDy dynamics"}, {"sindy_dynamics_transient", "SINDy dynamics (transient)"},
        {"bifurcation", "Bifurcation diagram"}, {"comparison_grid", "Comparison grid"}, {"observable_spectrum_comparison", "Observable spectra"},
        {"observable_workspace", "Observable workspace"}};
    return result;
}

bool operational(const std::filesystem::path& path, const std::filesystem::path& archiveRoot) {
    const auto relative = path.lexically_relative(archiveRoot);
    if (relative.empty()) return false;
    const auto folder = *relative.begin();
    return folder == L"job_manager" || folder == L"sweeps"
        || (folder == L"solutions" && path.extension() == L".npz"
            && path.filename().wstring().rfind(L"sweep-point-trajectory__", 0) == 0);
}

std::string hashed(const std::string& key) {  // FNV-1a
    std::uint64_t hash = 1469598103934665603ull;
    for (const unsigned char value : key) { hash ^= value; hash *= 1099511628211ull; }
    std::ostringstream result;
    result << std::hex << std::setw(16) << std::setfill('0') << hash;
    return result.str();
}

// Names, sizes and times of the manifests the hierarchy is read from: the archive index generation
// does not change when one is edited, so a stored catalog also records this.
std::string manifestFingerprint(const std::filesystem::path& archiveRoot) {
    std::set<std::string> entries;
    for (const auto* folder : {L"hierarchies", L"campaigns"}) {
        std::error_code error;
        for (std::filesystem::recursive_directory_iterator entry(archiveRoot / folder,
                 std::filesystem::directory_options::skip_permission_denied, error), end; !error && entry != end; entry.increment(error)) {
            std::error_code ignored;
            if (!entry->is_regular_file(ignored) || entry->path().extension() != L".json") continue;
            entries.insert(entry->path().generic_u8string() + '|' + std::to_string(entry->file_size(ignored)) + '|'
                + std::to_string(entry->last_write_time(ignored).time_since_epoch().count()));
        }
    }
    std::string key;
    for (const auto& entry : entries) key += entry + '\n';
    return hashed(key);
}

std::string stableIdentifier(const std::filesystem::path& root,
                             const std::filesystem::path& path) {
    const auto absoluteRoot = std::filesystem::absolute(root).lexically_normal();
    const auto absolutePath = std::filesystem::absolute(path).lexically_normal();
    const auto relative = absolutePath.lexically_relative(absoluteRoot);
    const std::string key = lower(relative.empty() || *relative.begin() == L".."
        ? absolutePath.generic_u8string() : relative.generic_u8string());
    return hashed(key);
}

std::string systemFromPath(const std::filesystem::path& path) {
    const std::string value = lower(path.generic_u8string());
    const std::pair<const char*, const char*> systems[] = {
        {"reddy", "Reddy-Szeri"}, {"marmottant", "Marmottant"},
        {"duffing", "Duffing"}, {"rpe", "Rayleigh-Plesset"},
        {"rayleigh", "Rayleigh-Plesset"}, {"lorenz", "Lorenz"},
        {"rossler", "Rossler"}, {"van_der_pol", "Van der Pol"}};
    for (const auto& entry : systems)
        if (value.find(entry.first) != std::string::npos) return entry.second;
    return {};
}

CatalogItem scannedItem(const std::filesystem::path& root,
                        const std::filesystem::path& path,
                        bool readFileMetadata = true) {
    CatalogItem item;
    item.id = stableIdentifier(root, path); item.source = path.generic_u8string();
    item.label = path.stem().u8string(); item.system = systemFromPath(path);
    if (readFileMetadata) {
        std::error_code error;
        item.bytes = static_cast<double>(std::filesystem::file_size(path, error));
        if (error) item.bytes = 0.0;
        error.clear(); const auto modified = std::filesystem::last_write_time(path, error);
        item.modified = error ? 0.0 : static_cast<double>(
            modified.time_since_epoch().count());
    }
    const auto extension = lower(path.extension().u8string());
    const auto key = lower(item.label);
    item.kind = "trajectory"; item.category = "Training data";
    item.subtitle = "Native archive"; item.views = {"data_overview"};
    // Legacy archives declare no kind: guess it from the name. A declared kind replaces the guess
    // (enrichArchiveCatalogItem).
    if (key.find("observability") != std::string::npos) {
        item.kind = "observability"; item.category = "Estimation";
        item.views = {"observability"};
    } else if (key.find("pca") != std::string::npos ||
               key.find("pod") != std::string::npos ||
               key.find("svd") != std::string::npos) {
        item.kind = "decomposition"; item.category = "Post-processing";
        item.subtitle = "Native matrix decomposition";
    } else if (key.find("krom") != std::string::npos ||
               key.find("sindy") != std::string::npos ||
               key.find("hdmd") != std::string::npos ||
               key.find("koopman") != std::string::npos) {
        item.kind = "krom"; item.category = "KROMs";
        item.views = {"koopman_spectrum", "data_overview"};
        if (key.find("control-regression") != std::string::npos)
            item.views.push_back("control_map_error");
    } else if (key.find("control") != std::string::npos) {
        item.kind = "control_data"; item.category = "Control data";
    }
    if (!extension.empty()) item.tags.push_back(extension.substr(1));
    if (!item.system.empty()) item.tags.push_back(item.system);
    item.properties.emplace("format", extension.empty() ? "file" : extension.substr(1));
    item.properties.emplace("native catalog", "filesystem metadata");
    item.lineageId = item.id;
    return item;
}

// Batches, systems and clusters all of whose trajectories were left out.
void dropEmptyGroups(Catalog& catalog) {
    const auto group = [](const CatalogItem& item) {
        return item.kind == "cluster" || item.kind == "system_run" || item.kind == "batch";
    };
    for (std::size_t before = 0; before != catalog.items.size();) {
        before = catalog.items.size();
        std::set<std::string> parents;
        for (const auto& item : catalog.items) parents.insert(item.parentId);
        catalog.items.erase(std::remove_if(catalog.items.begin(), catalog.items.end(),
            [&](const CatalogItem& item) { return group(item) && !parents.count(item.id); }), catalog.items.end());
    }
}

void finish(Catalog& catalog, const std::filesystem::path& projectRoot) {
    resolveArchiveCatalogRelations(catalog, projectRoot);
    std::sort(catalog.items.begin(), catalog.items.end(),
        [](const CatalogItem& left, const CatalogItem& right) {
            return left.modified != right.modified
                ? left.modified > right.modified : left.label < right.label;
        });
    canonicalize(catalog);
}

}  // namespace

Catalog Catalog::scan(const std::filesystem::path& projectRoot,
                      const std::filesystem::path& archiveRoot) {
    auto result = baseCatalog(projectRoot);
    std::set<std::string> hierarchySources;
    appendHierarchyCatalog(result, projectRoot, archiveRoot, hierarchySources);
    auto scan = [&](const std::filesystem::path& base, bool recursive) {
        if (!std::filesystem::is_directory(base)) return;
        auto accept = [&](const std::filesystem::directory_entry& entry) {
            if (!entry.is_regular_file() || lower(entry.path().extension().u8string()) != ".npz" ||
                (base == archiveRoot && operational(entry.path(), archiveRoot)) ||
                hierarchySources.count(normalizedSource(entry.path()))) return;
            result.items.push_back(scannedItem(projectRoot, entry.path()));
        };
        if (recursive)
            for (const auto& entry : std::filesystem::recursive_directory_iterator(
                base, std::filesystem::directory_options::skip_permission_denied)) accept(entry);
        else for (const auto& entry : std::filesystem::directory_iterator(base)) accept(entry);
    };
    scan(archiveRoot, true); scan(projectRoot / L"viewer_outputs", false);
    for (auto& item : result.items) {
        auto source = std::filesystem::u8path(item.source);
        if (source.is_relative()) source = projectRoot / source;
        if (source.extension() == L".npz" && std::filesystem::is_regular_file(source))
            enrichArchiveCatalogItem(item, source);
    }
    finish(result, projectRoot);
    return result;
}

Catalog Catalog::indexed(const std::filesystem::path& projectRoot,
                         const std::filesystem::path& archiveRoot, bool localOnly) {
    constexpr std::uint32_t snapshotVersion = 17;  // 17: Select point cache hidden; 16: hidden sweep intermediates; 15: spectrograms
    const auto links = localOnly ? dynsyslab::core::ArchiveLinks::of(archiveRoot) : dynsyslab::core::ArchiveLinks{};
    const std::string consumer = links.empty() ? "dynsyslab.viewer.native" : "dynsyslab.viewer.native.local";
    if (!std::filesystem::is_regular_file(
            dynsyslab::core::archiveIndexPath(archiveRoot)))
        (void)dynsyslab::core::reconcileArchiveIndex(archiveRoot);
    const auto fingerprint = manifestFingerprint(archiveRoot);
    if (const auto snapshot = dynsyslab::core::loadArchiveCatalogSnapshot(
            archiveRoot, consumer, snapshotVersion)) {
        try {
            auto cached = Catalog::fromJson(*snapshot);
            if (cached.sourceFingerprint == fingerprint &&
                std::filesystem::absolute(std::filesystem::u8path(cached.projectRoot))
                    .lexically_normal() ==
                std::filesystem::absolute(projectRoot).lexically_normal()) return cached;
        } catch (...) {}
    }
    const auto generation = dynsyslab::core::archiveIndexGeneration(archiveRoot);
    const auto entries = dynsyslab::core::loadArchiveIndex(archiveRoot, links.empty() ? nullptr : &links);
    if (entries.empty() && links.empty()) return {};
    auto result = baseCatalog(projectRoot);
    result.sourceFingerprint = fingerprint;
    std::set<std::string> hierarchySources;
    appendHierarchyCatalog(result, projectRoot, archiveRoot, hierarchySources, &entries, links.empty() ? nullptr : &links);
    for (const auto& entry : entries) {
        if (hierarchySources.count(normalizedSource(entry.path)) || operational(entry.path, archiveRoot)) continue;
        auto item = scannedItem(projectRoot, entry.path, false);
        item.bytes = static_cast<double>(entry.sizeBytes);
        item.modified = static_cast<double>(entry.modifiedTicks);
        enrichArchiveCatalogItem(item, {entry.arrays, entry.summaryJson});
        result.items.push_back(std::move(item));
    }
    if (!links.empty()) dropEmptyGroups(result);
    finish(result, projectRoot);
    try {
        (void)dynsyslab::core::storeArchiveCatalogSnapshot(
            archiveRoot, consumer, snapshotVersion, generation, result.toJson());
    } catch (...) {}
    return result;
}

}  // namespace dsl
