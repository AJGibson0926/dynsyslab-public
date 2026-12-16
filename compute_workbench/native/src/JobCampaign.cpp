#include "dynsyslab_compute/JobCampaign.hpp"

#include <dynsyslab/core/Json.hpp>

#include <stdexcept>

namespace dsl::compute {

std::string applyCampaign(const std::string& jobJson, const std::string& campaignJson) {
    namespace json = dynsyslab::core::json;
    auto root = json::parse(jobJson);
    const auto campaign = json::parse(campaignJson);
    auto apply = [&](json::Value& solve) {
        const auto legacyPartition = solve.at("solver").at("parallel");
        if (solve.at("system").at("pde_partitioning").isNull()
            && !legacyPartition.isNull())
            solve.at("system").at("pde_partitioning") = legacyPartition;
        if (!legacyPartition.isNull()) solve.at("solver").object().erase("parallel");
        solve.at("campaign") = campaign;
    };
    const std::string kind = root.at("kind").string();
    if (kind == "solve") apply(root);
    else if (kind == "solve_set")
        for (auto& batch : root.at("batches").array())
            for (auto& solve : batch.at("systems").array()) apply(solve);
    else throw std::invalid_argument(
        "A campaign requires a solve or solve_set job");
    return json::dump(root);
}

}  // namespace dsl::compute
