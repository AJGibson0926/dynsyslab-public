#include "dynsyslab_compute/SolveJobModel.hpp"

#include "dynsyslab_viewer/Json.hpp"
#include <dynsyslab/workflow/CurveCluster.hpp>

#include <algorithm>
#include <limits>
#include <numeric>

namespace dsl::compute {

std::size_t assignedCluster(std::size_t trajectory, std::size_t trajectories,
                            std::size_t clusters) {
    if (!trajectories || !clusters) return 0;
    return std::min(clusters - 1, trajectory * clusters / trajectories);
}

std::size_t firstClusterTrajectory(const SolveSystemDraft& system, std::size_t cluster) {
    if (!system.sizes.empty()) return std::accumulate(system.sizes.begin(), system.sizes.begin() + std::ptrdiff_t(std::min(cluster, system.sizes.size())), std::size_t(0));
    const auto clusters = system.clusters;
    const auto total = system.trajectories;
    const auto fraction = total % clusters;
    const auto base = (total / clusters) * cluster;
    if (fraction == 0 || cluster == 0) return base;
    if (cluster <= std::numeric_limits<std::size_t>::max() / fraction) {
        const auto product = fraction * cluster;
        return base + product / clusters + (product % clusters != 0);
    }
    // Long division keeps the offset exact even when the intermediate product
    // does not fit in size_t. This only runs for very large imported drafts.
    std::size_t quotient = 0, remainder = 0;
    const auto add = [&](std::size_t value) {
        if (remainder >= clusters - value) {
            remainder -= clusters - value;
            ++quotient;
        } else remainder += value;
    };
    for (auto bit = std::numeric_limits<std::size_t>::digits; bit-- > 0;) {
        quotient *= 2;
        add(remainder);
        if ((cluster >> bit) & 1) add(fraction);
    }
    return base + quotient + (remainder != 0);
}

std::size_t clusterOfTrajectory(const SolveSystemDraft& system, std::size_t trajectory) {
    return system.sizes.empty() ? assignedCluster(trajectory, system.trajectories, system.clusters)
        : dynsyslab::workflow::clusterOf(system.sizes, trajectory);
}

namespace {
// Clusters with sizes of their own are edited in the job, where their states are (workflow/CurveCluster.hpp).
template <class Edit> bool editClusters(SolveSystemDraft& draft, Edit edit) {
    auto job = dsl::json::parse(draft.jobJson);
    auto& initial = job.at("initial_conditions");
    if (!edit(initial)) return false;
    draft.trajectories = std::size_t(initial.at("count").number());
    draft.sizes = dynsyslab::workflow::clusterSizes(initial, draft.trajectories);
    draft.clusters = draft.sizes.size();
    draft.jobJson = dsl::json::dump(job);
    return true;
}
// A trajectory removed from a draft with no clusters of its own: its explicit starting state goes too, or the page that loads the
// draft again would still show (and run) it.
void dropExplicitRow(SolveSystemDraft& draft, std::size_t trajectory) {
    if (draft.jobJson.empty()) return;
    auto job = dsl::json::parse(draft.jobJson);
    auto& initial = job.at("initial_conditions");
    if (initial.at("mode").string() != "explicit") return;
    auto& rows = initial.at("values").array();
    if (rows.size() != draft.trajectories || trajectory >= rows.size() || rows.front().array().empty()) return;
    rows.erase(rows.begin() + std::ptrdiff_t(trajectory));
    initial.at("count") = static_cast<double>(rows.size());
    draft.jobJson = dsl::json::dump(job);
}
}  // namespace

SolveJobModel::SolveJobModel() { batches_.push_back({"Batch 1", {}}); }

void SolveJobModel::reset(std::string systemLabel, std::string jobJson) {
    batches_.clear();
    SolveBatchDraft batch{"Batch 1", {}};
    batch.systems.push_back({std::move(systemLabel), std::move(jobJson), 1, 1});
    batches_.push_back(std::move(batch));
}

std::string SolveJobModel::nextBatchLabel() const {
    for (auto number = batches_.size() + 1;; ++number) {
        const auto label = "Batch " + std::to_string(number);
        if (std::none_of(batches_.begin(), batches_.end(), [&](const auto& batch) { return batch.label == label; })) return label;
    }
}

std::size_t SolveJobModel::addBatch() {
    batches_.push_back({nextBatchLabel(), {}});
    return batches_.size() - 1;
}

SolveSystemAddress SolveJobModel::addSystem(std::size_t batch, std::string systemLabel) {
    if (batch >= batches_.size()) batch = batches_.empty() ? addBatch() : batches_.size() - 1;
    auto& systems = batches_[batch].systems;
    systems.push_back({std::move(systemLabel), {}, 1, 1});
    return {batch, systems.size() - 1};
}

SolveSystemDraft* SolveJobModel::system(const SolveSystemAddress& address) {
    if (address.batch >= batches_.size()
        || address.system >= batches_[address.batch].systems.size()) return nullptr;
    return &batches_[address.batch].systems[address.system];
}

const SolveSystemDraft* SolveJobModel::system(const SolveSystemAddress& address) const {
    if (address.batch >= batches_.size()
        || address.system >= batches_[address.batch].systems.size()) return nullptr;
    return &batches_[address.batch].systems[address.system];
}

const SolveBatchDraft* SolveJobModel::batch(std::size_t index) const {
    return index < batches_.size() ? &batches_[index] : nullptr;
}

bool SolveJobModel::addCluster(const SolveSystemAddress& address) {
    auto* draft = system(address);
    if (!draft) return false;
    if (!draft->sizes.empty())
        return editClusters(*draft, [&](auto& initial) { dynsyslab::workflow::addClusterTrajectory(initial, draft->clusters); return true; });
    ++draft->clusters;
    draft->trajectories = std::max(draft->trajectories, draft->clusters);
    return true;
}

bool SolveJobModel::addTrajectory(const SolveSystemAddress& address, std::size_t cluster) {
    auto* draft = system(address);
    if (!draft) return false;
    if (!draft->sizes.empty())
        return editClusters(*draft, [&](auto& initial) { dynsyslab::workflow::addClusterTrajectory(initial, std::min(cluster, draft->clusters - 1)); return true; });
    ++draft->trajectories;
    return true;
}

std::optional<SolveSystemAddress> SolveJobModel::owningSystem(
    const SolveNodeAddress& node) const {
    if (node.kind == SolveNodeKind::batch) return std::nullopt;
    const SolveSystemAddress result{node.batch, node.system};
    return system(result) ? std::optional<SolveSystemAddress>(result) : std::nullopt;
}

std::optional<SolveSystemAddress> SolveJobModel::firstSystem() const {
    for (std::size_t batch = 0; batch < batches_.size(); ++batch)
        if (!batches_[batch].systems.empty()) return SolveSystemAddress{batch, 0};
    return std::nullopt;
}

bool SolveJobModel::remove(const SolveNodeAddress& node) {
    if (node.batch >= batches_.size()) return false;
    if (node.kind == SolveNodeKind::batch) {
        if (batches_.size() == 1) return false;
        batches_.erase(batches_.begin() + static_cast<std::ptrdiff_t>(node.batch));
        return true;
    }
    const SolveSystemAddress address{node.batch, node.system};
    auto* draft = system(address);
    if (!draft) return false;
    if (node.kind == SolveNodeKind::system) {
        auto& systems = batches_[node.batch].systems;
        systems.erase(systems.begin() + static_cast<std::ptrdiff_t>(node.system));
        return true;
    }
    if (!draft->sizes.empty())
        return editClusters(*draft, [&node](auto& initial) {
            return node.kind == SolveNodeKind::cluster ? dynsyslab::workflow::removeCluster(initial, node.cluster)
                : dynsyslab::workflow::removeTrajectory(initial, node.trajectory);
        });
    if (node.kind == SolveNodeKind::cluster) {
        if (draft->clusters == 1) return false;
        --draft->clusters;
        return true;
    }
    if (draft->trajectories == 1) return false;
    dropExplicitRow(*draft, node.trajectory);
    --draft->trajectories;
    draft->clusters = std::min(draft->clusters, draft->trajectories);
    return true;
}

}  // namespace dsl::compute
