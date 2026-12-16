#pragma once

#include <string>

namespace dsl::compute {

// Writes the job's campaign into each of its systems (a solve or a solve_set). Everything else is the system's own: its time, its
// numerical method and tolerances, its controller's clock.
[[nodiscard]] std::string applyCampaign(const std::string& jobJson, const std::string& campaignJson);

}  // namespace dsl::compute
