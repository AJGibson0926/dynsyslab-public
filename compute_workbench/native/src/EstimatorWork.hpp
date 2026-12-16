#pragma once
// The Estimator page's work off the window's thread, all through the pipeline: the KLQE design of a K-ROM and the
// estimator block (workflow::bindKlqe, the same call a solve makes), and one run of the job (Backend) for its plots.
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <atomic>
#include <memory>
#include <string>
#include <vector>

namespace dsl::compute {

struct EstimatorDesign {
    std::string key, source, error;           // error: the K-ROM cannot be read; the design's own failure is in `groups`
    std::vector<std::string> readouts, maps;  // the K-ROM's named readouts and fitted input maps
    dsl::json::Value defaults;                // core::estimatorDefaults for this K-ROM
    std::vector<InlineSettingGroup> groups;   // the K-ROM and the design, as facts
};

struct EstimatorRun {
    std::string key;
    std::shared_ptr<dsl::Payload> payload;
    std::wstring message;                     // why there is no plot
};

// `estimator`: the job's estimator block (its K-ROM, readouts, covariances).
[[nodiscard]] std::shared_ptr<EstimatorDesign> designEstimator(std::string key, const dsl::json::Value& estimator);
// The job's first trajectory with its estimator, archived in a folder of its own that is removed afterwards.
[[nodiscard]] std::shared_ptr<EstimatorRun> runEstimator(std::string key, const std::string& job,
                                                         std::shared_ptr<std::atomic_bool> stop);

}  // namespace dsl::compute
