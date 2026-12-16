#pragma once

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <functional>

namespace dynsyslab::core {

// Read pending and running sweep memberships from a single scheduler snapshot.
// Automatic passes are limited to archives with large or long-running work.
[[nodiscard]] json::Value auditSweepQueue(const std::filesystem::path& database, bool automatic,
                                          const std::function<bool()>& stop = {});

}  // namespace dynsyslab::core
