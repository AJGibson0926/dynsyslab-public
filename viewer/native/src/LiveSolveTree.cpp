#include "LiveSolvePayload.hpp"

#include <algorithm>
#include <set>

namespace dsl {
namespace {

// Where a node keeps its place, also shown among its properties; counted from one.
constexpr const char *kBatch = "batch", *kSystem = "system number", *kCluster = "cluster", *kTrajectory = "trajectory";

std::size_t numberOf(const CatalogItem& item, const char* key) {
    const auto found = item.properties.find(key);
    return found == item.properties.end() ? LiveSolveNode::all : std::stoull(found->second) - 1;
}

std::string counted(std::size_t n, const std::string& one, const std::string& many) {
    return std::to_string(n) + " " + (n == 1 ? one : many);
}

}  // namespace

bool isLiveSolve(const CatalogItem& item) {
    return std::find(item.tags.begin(), item.tags.end(), "live-solve") != item.tags.end();
}

LiveSolveNode liveSolveNode(const CatalogItem& item) {
    LiveSolveNode node;
    const auto batch = item.properties.find(kBatch);
    if (batch != item.properties.end()) node.batch = batch->second;
    node.run = numberOf(item, kSystem);
    node.cluster = numberOf(item, kCluster);
    node.trajectory = numberOf(item, kTrajectory);
    return node;
}

void addLiveSolveTree(Catalog& catalog, const CatalogItem& job, const json::Value& document) {
    const auto& runs = document.at("runs").array();
    const bool ended = document.at("finished").boolean();
    std::set<std::string> batches;
    for (const auto& run : runs) batches.insert(run.at("batch").string());
    const auto add = [&](const std::string& id, const std::string& parent, std::string label, std::string subtitle) -> CatalogItem& {
        CatalogItem item = job;       // the same file and views, and the tag that keeps it live
        item.id = item.lineageId = job.id + "#" + id;
        item.parentId = parent;
        item.label = std::move(label);
        item.subtitle = std::move(subtitle);
        item.primary = false;
        item.properties.clear();
        catalog.items.push_back(std::move(item));
        return catalog.items.back();
    };
    std::set<std::string> added;
    for (std::size_t r = 0; r < runs.size(); ++r) {
        const auto& run = runs[r];
        const auto batch = run.at("batch").string(), systemId = "s" + std::to_string(r);
        std::set<std::size_t> previews;
        for (const auto& k : run.at("previews").array()) previews.insert(static_cast<std::size_t>(k.number()));
        const auto total = static_cast<std::size_t>(std::max(1.0, run.at("trajectories").number(1)));
        const bool complete = static_cast<std::size_t>(run.at("finished").number()) >= total;
        if (ended && previews.empty()) continue;          // never started
        std::string parent = job.id;
        if (batches.size() > 1) {
            parent = job.id + "#b" + batch;
            if (added.insert(batch).second) add("b" + batch, job.id, batch, "Batch").properties = {{kBatch, batch}};
        }
        const std::map<std::string, std::string> place{{kBatch, batch}, {kSystem, std::to_string(r + 1)}};
        std::vector<std::size_t> sizes;
        for (const auto& size : run.at("clusters").array()) sizes.push_back(static_cast<std::size_t>(size.number()));
        if (sizes.empty()) sizes = {total};
        add(systemId, parent, run.at("label").string("System") + "  ·  " + counted(sizes.size(), "cluster", "clusters") + "  ·  "
            + counted(total, "trajectory", "trajectories"), "System").properties = place;
        const std::size_t stride = total > 256 ? (total + 255) / 256 : 1;   // as many as keep a preview
        for (std::size_t c = 0, first = 0; c < sizes.size(); first += sizes[c++]) {
            const auto clusterId = systemId + "c" + std::to_string(c);
            auto own = place;
            own[kCluster] = std::to_string(c + 1);
            add(clusterId, job.id + "#" + systemId, "Cluster " + std::to_string(c + 1) + "  ·  "
                + counted(sizes[c], "trajectory", "trajectories"), "Cluster").properties = own;
            for (std::size_t k = first; k < first + sizes[c]; ++k) {
                if (k % stride || (ended && !complete && !previews.count(k))) continue;
                auto one = own;
                one[kTrajectory] = std::to_string(k + 1);
                add(clusterId + "t" + std::to_string(k), job.id + "#" + clusterId, "Trajectory " + std::to_string(k + 1), "Trajectory")
                    .properties = std::move(one);
            }
        }
    }
}

}  // namespace dsl
