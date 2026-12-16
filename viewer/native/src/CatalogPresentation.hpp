#pragma once

#include <dynsyslab_viewer/Model.hpp>

namespace dsl {

// Builds a compact, derived navigation hierarchy. Archive identities, sources,
// relationships, and original labels remain available on the catalog items.
void applyCatalogPresentation(Catalog& catalog);

// Adds the teaching gallery's documents under their own top branch (GalleryCatalog.cpp).
void appendTeachingGallery(Catalog& catalog, const std::filesystem::path& archiveRoot);

}  // namespace dsl
