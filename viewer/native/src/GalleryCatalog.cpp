// The "Teaching gallery" branch of the Viewer's tree: the documents listed by
// <archive root>/teaching-gallery/index.json (written by tools/gallery/build_gallery.py).
#include "CatalogPresentation.hpp"

#include <algorithm>
#include <tuple>

namespace dsl {

void appendTeachingGallery(Catalog& catalog, const std::filesystem::path& archiveRoot) {
    namespace json = dynsyslab::core::json;
    const auto folder = archiveRoot / L"teaching-gallery";
    std::error_code ignored;
    if (!std::filesystem::is_regular_file(folder / L"index.json", ignored)) return;
    std::vector<std::tuple<double, double, std::string, std::string, std::string, std::filesystem::path>> entries;
    try {
        const auto index = json::load((folder / L"index.json").wstring());
        for (const auto& entry : index.at("entries").array()) {
            const auto file = folder / std::filesystem::u8path(entry.at("file").string());
            if (!std::filesystem::is_regular_file(file, ignored)) continue;
            entries.emplace_back(entry.at("group_order").number(0), entry.at("order").number(0),
                                 entry.at("group").string("General"), entry.at("title").string(),
                                 entry.at("key").string(), file);
        }
    } catch (const std::exception&) { return; }
    std::sort(entries.begin(), entries.end());
    for (const auto& [groupOrder, order, group, title, key, file] : entries) {
        CatalogItem item;
        item.id = "gallery-" + key; item.lineageId = item.id;
        item.kind = "document"; item.category = "Teaching gallery";
        item.system = group; item.label = title;
        item.subtitle = "Teaching figure with explanation";
        item.source = file.u8string();
        item.views = {"document"};
        catalog.items.push_back(std::move(item));
    }
}

}  // namespace dsl
