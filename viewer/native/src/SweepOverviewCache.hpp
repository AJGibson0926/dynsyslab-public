#pragma once
#include "SweepLod.hpp"

namespace dsl {
std::shared_ptr<const SweepRaster> readSweepOverview(const std::string& key, SweepView& bounds,
    bool previewOnly = false) noexcept;
void writeSweepOverview(const std::string& key, const SweepView& bounds, const SweepRaster&) noexcept;
} // namespace dsl
