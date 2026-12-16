#include "dynsyslab_compute/SolveJobModel.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/workflow/CurveCluster.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
}

int main() {
    try {
        dsl::compute::SolveJobModel model;
        model.reset("Duffing oscillator", "{\"kind\":\"solve\"}");
        auto first = model.firstSystem();
        require(first.has_value(), "default system missing");
        require(model.addCluster(*first), "cluster addition failed");
        require(model.system(*first)->clusters == 2
            && model.system(*first)->trajectories == 2,
            "cluster addition did not preserve a valid hierarchy");
        require(model.addTrajectory(*first, 0)
            && model.system(*first)->trajectories == 3,
            "trajectory addition failed");
        // Clusters with sizes of their own: edits reach the one named, and its states in the job.
        {
            using dsl::compute::SolveNodeKind;
            auto job = dsl::json::parse(R"({"kind":"solve","initial_conditions":{"mode":"explicit","count":2,"clusters":2,"values":[[1,1],[2,2]],"cluster_specs":[]}})");
            auto& initial = job.at("initial_conditions");
            dynsyslab::workflow::CurveCluster cluster;
            cluster.center = {0, 0};
            cluster.curve.law = dynsyslab::core::CurveLaw::gaussian;
            dynsyslab::workflow::addCurveCluster(initial, {{1, 1}, {2, 2}}, cluster, 5);
            dsl::compute::SolveJobModel drawn;
            drawn.reset("Duffing oscillator", dsl::json::dump(job));
            auto& draft = *drawn.system({0, 0});
            draft.trajectories = 7; draft.clusters = 3; draft.sizes = {1, 1, 5};
            const auto rows = [&] { return dsl::json::parse(draft.jobJson).at("initial_conditions").at("values").array(); };
            const auto consistent = [&] {
                const auto block = dsl::json::parse(draft.jobJson).at("initial_conditions");
                return dynsyslab::workflow::clusterSizes(block, draft.trajectories) == draft.sizes && draft.sizes.size() == draft.clusters
                    && block.at("values").array().size() == draft.trajectories && (block.at("cluster_specs").array().empty() || block.at("cluster_specs").array().size() == draft.clusters);
            };
            require(firstClusterTrajectory(draft, 2) == 2 && firstClusterTrajectory(draft, 3) == 7 && clusterOfTrajectory(draft, 6) == 2, "where a cluster starts");
            require(drawn.addTrajectory({0, 0}, 2) && draft.sizes.back() == 6 && consistent(), "one more trajectory in a drawn cluster");
            const auto more = dynsyslab::workflow::curveClusterValues(cluster, 6);
            require(std::abs(rows().back().array().at(0).number() - more.at(10)) < 1e-15, "the new one is the next draw from its law");
            require(drawn.addTrajectory({0, 0}, 0) && draft.sizes.front() == 2 && rows().at(1).array().at(0).number() == 1 && consistent(), "and in the first");
            require(drawn.remove({SolveNodeKind::trajectory, 0, 0, 2, 4}) && draft.sizes.back() == 5 && consistent(), "a trajectory of the drawn cluster goes");
            require(drawn.remove({SolveNodeKind::trajectory, 0, 0, 1, 2}) && draft.clusters == 2 && consistent(), "a cluster goes with its last trajectory");
            require(drawn.addCluster({0, 0}) && draft.sizes == std::vector<std::size_t>({2, 5, 1}) && consistent(), "a plain cluster beside them");
            require(drawn.remove({SolveNodeKind::cluster, 0, 0, 0, 0}) && draft.sizes == std::vector<std::size_t>({5, 1}) && consistent(), "the first cluster goes");
            require(drawn.remove({SolveNodeKind::cluster, 0, 0, 0, 0}) && !drawn.remove({SolveNodeKind::cluster, 0, 0, 0, 0}), "the only cluster stays");
        }
        // Without clusters of its own, a removed trajectory takes its explicit starting state with it (the board's dot goes too).
        {
            using dsl::compute::SolveNodeKind;
            dsl::compute::SolveJobModel plain;
            plain.reset("Pendulum", R"({"kind":"solve","initial_conditions":{"mode":"explicit","count":3,"clusters":1,"values":[[1,0],[2,0],[3,0]]}})");
            auto& draft = *plain.system({0, 0});
            draft.trajectories = 3;
            require(plain.remove({SolveNodeKind::trajectory, 0, 0, 0, 1}) && draft.trajectories == 2, "plain trajectory removal");
            const auto block = dsl::json::parse(draft.jobJson).at("initial_conditions");
            const auto& left = block.at("values").array();
            require(left.size() == 2 && left[0].array()[0].number() == 1 && left[1].array()[0].number() == 3
                && block.at("count").number() == 2, "the removed trajectory's state is gone from the job");
        }
        const auto batch = model.addBatch();
        const auto second = model.addSystem(batch, "RPE");
        require(model.batches().size() == 2 && model.system(second),
                "batch/system addition failed");
        require(model.remove({dsl::compute::SolveNodeKind::system,
            second.batch, second.system, 0, 0}), "system removal failed");
        require(model.remove({dsl::compute::SolveNodeKind::batch,
            0, 0, 0, 0}) && model.batches().size() == 1,
            "batch removal produced an invalid model");
        std::cout << "dynsyslab_solve_job_model_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_solve_job_model_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
